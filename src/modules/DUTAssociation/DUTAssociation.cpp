/**
 * @file
 * @brief Implementation of module DUTAssociation
 *
 * @copyright Copyright (c) 2018-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "DUTAssociation.h"

#include <optional>

#include <TDirectory.h>

#include "tools/cuts.h"

using namespace corryvreckan;
using namespace std;

DUTAssociation::DUTAssociation(Configuration& config, std::shared_ptr<Detector> detector)
    : Module(config, detector), m_detector(detector) {

    // Backwards compatibility: also allow timing_cut to be used for time_cut_abs and spatial_cut for spatial_cut_abs
    config_.setAlias("time_cut_abs", "timing_cut", true);
    config_.setAlias("spatial_cut_abs", "spatial_cut", true);

    config_.setDefault<bool>("use_cluster_centre", false);

    if(config_.count({"time_cut_rel", "time_cut_abs"}) == 0) {
        config_.setDefault("time_cut_rel", 3.0);
    }
    if(config_.count({"spatial_cut_rel", "spatial_cut_abs"}) == 0) {
        config_.setDefault("spatial_cut_rel", 3.0);
    }

    config_.setDefault<double>("charge_cut", 0.0);
    config_.setDefault<double>("time_cut_mean", 0.0);

    // timing cut, relative (x * time_resolution) or absolute, as a half width around time_cut_mean
    // (time_cut_mean = expected t_track - t_cluster, e.g. a DUT time offset; 0 = the original symmetric cut):
    time_cut_ = corryvreckan::calculate_cut<double>("time_cut", config_, m_detector);
    time_cut_mean_ = config_.get<double>("time_cut_mean");

    // spatial cut, relative (x * spatial_resolution) or absolute:
    spatial_cut_ = corryvreckan::calculate_cut<XYVector>("spatial_cut", config_, m_detector);
    use_cluster_centre_ = config_.get<bool>("use_cluster_centre");
    elliptic_cut_ = config_.get<bool>("elliptic_cut", true);

    // Bit noisy associated mode: optional, only active if present in the config
    bitnoise_matrix_ = config_.getMatrix<double>("bitnoise_matrix", {});

    charge_cut_ = config_.get<double>("charge_cut");

    LOG(DEBUG) << "time_cut = " << Units::display(time_cut_, {"ms", "us", "ns"});
    LOG(DEBUG) << "time_cut_mean = " << Units::display(time_cut_mean_, {"ms", "us", "ns"});
    LOG(DEBUG) << "spatial_cut = " << Units::display(spatial_cut_, {"um", "mm"});
    LOG(DEBUG) << "charge_cut = " << charge_cut_;
    LOG(DEBUG) << "use_cluster_centre = " << use_cluster_centre_;
}

void DUTAssociation::initialize() {
    // Cut flow histogram
    std::string title = m_detector->getName() + ": number of tracks discarded by different cuts;cut type;clusters";
    hCutHisto = new TH1F("hCutHisto", title.c_str(), 3, 1, 4);
    hCutHisto->GetXaxis()->SetBinLabel(1, "Spatial");
    hCutHisto->GetXaxis()->SetBinLabel(2, "Timing");
    hCutHisto->GetXaxis()->SetBinLabel(3, "Charge");

    hDistX = new TH1D("hDistXClusterClosestPx",
                      "Distance cluster center to pixel closest to track; x_{cluster} - x_{closest pixel} [um]; # events",
                      2000,
                      -1000,
                      1000);
    hDistY = new TH1D("hDistYClusterClosestPx",
                      "Distance cluster center to pixel closest to track; y_{cluster} - y_{closest pixel} [um]; # events",
                      2000,
                      -1000,
                      1000);
    hDistX_1px =
        new TH1D("hDistXClusterClosestPx_1px",
                 "Distance 1px-cluster center to pixel closest to track; x_{cluster} - x_{closest pixel} [um]; # events",
                 2000,
                 -1000,
                 1000);
    hDistY_1px =
        new TH1D("hDistYClusterClosestPx_1px",
                 "Distance 1px-cluster center to pixel closest to track; y_{cluster} - y_{closest pixel} [um]; # events",
                 2000,
                 -1000,
                 1000);
    hDistX_2px =
        new TH1D("hDistXClusterClosestPx_2px",
                 "Distance 2px-cluster center to pixel closest to track; x_{cluster} - x_{closest pixel} [um]; # events",
                 2000,
                 -1000,
                 1000);
    hDistY_2px =
        new TH1D("hDistYClusterClosestPx_2px",
                 "Distance 2px-cluster center to pixel closest to track; y_{cluster} - y_{closest pixel} [um]; # events",
                 2000,
                 -1000,
                 1000);
    hDistX_3px =
        new TH1D("hDistXClusterClosestPx_3px",
                 "Distance 3px-cluster center to pixel closest to track; x_{cluster} - x_{closest pixel} [um]; # events",
                 2000,
                 -1000,
                 1000);
    hDistY_3px =
        new TH1D("hDistYClusterClosestPx_3px",
                 "Distance 3px-cluster center to pixel closest to track; y_{cluster} - y_{closest pixel} [um]; # events",
                 2000,
                 -1000,
                 1000);

    hDist2D = new TH2D("hDist_trackCluster_2D",
                       "2D distance between cluster center and track; dx [mm]; dy [mm] ",
                       500,
                       -m_detector->getSize().X(),
                       m_detector->getSize().X(),
                       500,
                       -m_detector->getSize().X(),
                       m_detector->getSize().X());

    // Zoomed-in version of hDist2D around the actual cut region, since the sensor-wide binning above (typically tens of
    // um/bin) is too coarse to judge whether the distribution flattens out (accidental background) or keeps a real tail
    // near the configured spatial cut.
    const double fine_range_factor = 5.0;
    const int fine_nbins = 200;
    hDist2D_fine = new TH2D("hDist_trackCluster_2D_fine",
                            "2D distance between cluster center and track (zoomed around cut); dx [mm]; dy [mm] ",
                            fine_nbins,
                            -fine_range_factor * spatial_cut_.x(),
                            fine_range_factor * spatial_cut_.x(),
                            fine_nbins,
                            -fine_range_factor * spatial_cut_.y(),
                            fine_range_factor * spatial_cut_.y());

    // Same as hDist2D_fine, but only filled for events where the DUT has 2 or more clusters, to check whether the
    // satellite structure is correlated with high-occupancy (multi-cluster) events.
    hDist2D_fine_multiCluster = new TH2D("hDist_trackCluster_2D_fine_multiCluster",
                                         "2D distance between cluster center and track, DUT clusters>=2 in event "
                                         "(zoomed around cut); dx [mm]; dy [mm] ",
                                         fine_nbins,
                                         -fine_range_factor * spatial_cut_.x(),
                                         fine_range_factor * spatial_cut_.x(),
                                         fine_nbins,
                                         -fine_range_factor * spatial_cut_.y(),
                                         fine_range_factor * spatial_cut_.y());
    hDist2D_fine_singleCluster = new TH2D("hDist_trackCluster_2D_fine_singleCluster",
                                         "2D distance between cluster center and track, DUT clusters=1 in event "
                                         "(zoomed around cut); dx [mm]; dy [mm] ",
                                         fine_nbins,
                                         -fine_range_factor * spatial_cut_.x(),
                                         fine_range_factor * spatial_cut_.x(),
                                         fine_nbins,
                                         -fine_range_factor * spatial_cut_.y(),
                                         fine_range_factor * spatial_cut_.y());

    // Same sensor-wide range as hDist2D, but binned at the same bin width as hDist2D_fine so the "closest cluster
    // only" distribution can be compared bin-for-bin against the all-combinations view.
    // Bin width shrinks as spatial_cut tightens, so for a small spatial_cut_abs (e.g. tens of um) covering the
    // full sensor at that bin width would need hundreds of millions of cells -- clamp to keep the histogram's
    // memory bounded regardless of the configured cut.
    const int max_closest_nbins = 2000;
    const int closest_nbins_x = std::min(
        max_closest_nbins,
        static_cast<int>(std::round(m_detector->getSize().X() * fine_nbins / (fine_range_factor * spatial_cut_.x()))));
    const int closest_nbins_y = std::min(
        max_closest_nbins,
        static_cast<int>(std::round(m_detector->getSize().Y() * fine_nbins / (fine_range_factor * spatial_cut_.y()))));
    hDist2D_closest = new TH2D("hDist_trackCluster_2D_closest",
                               "2D distance between closest associated cluster and track, one entry per track; dx [mm]; "
                               "dy [mm] ",
                               closest_nbins_x,
                               -m_detector->getSize().X(),
                               m_detector->getSize().X(),
                               closest_nbins_y,
                               -m_detector->getSize().Y(),
                               m_detector->getSize().Y());

    // Hit maps of clusters and pixels associated to a track
    hClusterHitMap = new TH2D("hClusterHitMap",
                              (m_detector->getName() + ": hit map of associated clusters;column;row").c_str(),
                              m_detector->nPixels().X(),
                              -0.5,
                              m_detector->nPixels().X() - 0.5,
                              m_detector->nPixels().Y(),
                              -0.5,
                              m_detector->nPixels().Y() - 0.5);
    hPixelHitMap = new TH2D("hPixelHitMap",
                            (m_detector->getName() + ": hit map of pixels in associated clusters;column;row").c_str(),
                            m_detector->nPixels().X(),
                            -0.5,
                            m_detector->nPixels().X() - 0.5,
                            m_detector->nPixels().Y(),
                            -0.5,
                            m_detector->nPixels().Y() - 0.5);

    // Nr of associated clusters per track
    title = m_detector->getName() + ": number of associated clusters per track;associated clusters;events";
    hNoAssocCls = new TH1F("no_assoc_cls", title.c_str(), 10, -0.5, 9.5);
    LOG(DEBUG) << "DUT association time cut = " << Units::display(time_cut_, {"ms", "ns"});

    // TEMPORARY: investigation-only histograms per satellite-structure region (see DUTAssociation.h)
    {
        TDirectory* directory = getROOTDirectory();
        TDirectory* debug_dir = directory->mkdir("debug_satellite_structure");
        debug_dir->cd();
        auto n_regions = static_cast<size_t>(DebugRegion::N_REGIONS);
        for(size_t i = 0; i < n_regions; i++) {
            std::string suffix = kDebugRegionNames[i];
            hDebugClusterSize_byRegion.push_back(new TH1D(("hDebugClusterSize_" + suffix).c_str(),
                                                          ("cluster size, region " + suffix + ";cluster size;entries").c_str(),
                                                          20,
                                                          -0.5,
                                                          19.5));
            hDebugHitMap_byRegion.push_back(new TH2D(("hDebugHitMap_" + suffix).c_str(),
                                                     ("cluster hitmap, region " + suffix + ";col;row").c_str(),
                                                     m_detector->nPixels().X(),
                                                     -0.5,
                                                     m_detector->nPixels().X() - 0.5,
                                                     m_detector->nPixels().Y(),
                                                     -0.5,
                                                     m_detector->nPixels().Y() - 0.5));
            hDebugTiming_byRegion.push_back(new TH1D(("hDebugTiming_" + suffix).c_str(),
                                                     ("track-cluster time diff, region " + suffix + ";time_{track}-time_{hit} [ns];entries")
                                                         .c_str(),
                                                     400,
                                                     -200,
                                                     200));
            hDebugFineTime_byRegion.push_back(new TH1D(("hDebugFineTime_" + suffix).c_str(),
                                                       ("fine time within 25ns bcid window, region " + suffix +
                                                        ";winid*3.125+phase*0.39 [ns];entries")
                                                           .c_str(),
                                                       250,
                                                       0,
                                                       25));
        }

        // TEMPORARY: hit maps of the OTHER detectors' clusters (see DUTAssociation.h) are booked lazily in
        // run(), the first time each other detector name is seen -- per-detector modules like this one don't
        // get the full detector list, so we can't enumerate them here. Just keep a handle to this directory.
        debug_dir_ = debug_dir;

        directory->cd();
    }

    // TEMPORARY: investigation-only ghost-hit search (see DUTAssociation.h). For events with >=2 raw pixels
    // fired on this DUT (before clustering), fill Delta col/row for every unique pair of pixels in the event.
    {
        TDirectory* directory = getROOTDirectory();
        TDirectory* pair_dir = directory->mkdir("debug_pixel_pair_distance");
        pair_dir->cd();

        const int pair_nbins = 101;
        const double pair_range = 50.5; // +-50 pixels, centred so integer differences fall in bin centres

        std::string pair_title = m_detector->getName() + " pixel pair #Deltacol vs #Deltarow (raw pixels, "
                                  "clusters>=2 pixels/event);#Deltacol [px];#Deltarow [px];pairs";
        hPixelPairDeltaColRow = new TH2D(
            "hPixelPairDeltaColRow", pair_title.c_str(), pair_nbins, -pair_range, pair_range, pair_nbins, -pair_range, pair_range);

        pair_title = m_detector->getName() + " pixel pair #Deltacol (raw pixels);#Deltacol [px];pairs";
        hPixelPairDeltaCol = new TH1D("hPixelPairDeltaCol", pair_title.c_str(), pair_nbins, -pair_range, pair_range);

        pair_title = m_detector->getName() + " pixel pair #Deltarow (raw pixels);#Deltarow [px];pairs";
        hPixelPairDeltaRow = new TH1D("hPixelPairDeltaRow", pair_title.c_str(), pair_nbins, -pair_range, pair_range);

        // TEMPORARY: residual-based delta col/row, for track-cluster candidates where both |dbg_dx| and |dbg_dy|
        // (see debug_satellite_structure block below) exceed 0.08mm. Same binning as the pixel-pair histograms
        // above so the two views can be compared directly.
        pair_title =
            m_detector->getName() + " residual #Deltacol, |dx|>0.08mm & |dy|>0.08mm;#Deltacol [px];pairs";
        hResidualDeltaCol = new TH1D("hResidualDeltaCol", pair_title.c_str(), pair_nbins, -pair_range, pair_range);

        pair_title =
            m_detector->getName() + " residual #Deltarow, |dx|>0.08mm & |dy|>0.08mm;#Deltarow [px];pairs";
        hResidualDeltaRow = new TH1D("hResidualDeltaRow", pair_title.c_str(), pair_nbins, -pair_range, pair_range);

        directory->cd();
    }

    // Add additional histograms for polar detectors
    if(m_detector->is<PolarDetector>()) {
        hDistR =
            new TH1D("hDistRClusterClosest",
                     "Distance cluster center to pixel closest to track; r_{cluster} - r_{closest pixel} [mm]; # events",
                     500,
                     -50,
                     50);

        hDistPhi = new TH1D("hDistPhiClusterClosest",
                            "Distance cluster center to pixel closest to track; #varphi_{cluster} - #varphi_{closest pixel} "
                            "[mrad]; # events",
                            500,
                            -150,
                            150);

        hAssocDistR = new TH1D("hAssocDistR",
                               "Distance to associated cluster; r_{cluster} - r_{pixel} [mm]; # events",
                               500,
                               -spatial_cut_.y(),
                               spatial_cut_.y());

        hAssocDistPhi = new TH1D("hAssocDistPhi",
                                 "Distance to associated cluster; #varphi_{cluster} - #varphi_{pixel} [#murad]; # events",
                                 500,
                                 -static_cast<double>(Units::convert(spatial_cut_.x(), "urad")),
                                 static_cast<double>(Units::convert(spatial_cut_.x(), "urad")));
    }
}

StatusCode DUTAssociation::run(const std::shared_ptr<Clipboard>& clipboard) {

    // Get the tracks from the clipboard
    auto tracks = clipboard->getData<Track>();
    // Get the DUT clusters from the clipboard
    auto clusters = clipboard->getData<Cluster>(m_detector->getName());

    // TEMPORARY: investigation-only ghost-hit search (see DUTAssociation.h). Uses the raw, pre-clustering
    // Pixel objects for this DUT -- independent of tracks, clusters and all cuts above.
    auto pixels = clipboard->getData<Pixel>(m_detector->getName());
    if(pixels.size() >= 2) {
        for(size_t i = 0; i < pixels.size(); i++) {
            for(size_t j = i + 1; j < pixels.size(); j++) {
                double deltaCol = pixels[i]->column() - pixels[j]->column();
                double deltaRow = pixels[i]->row() - pixels[j]->row();
                hPixelPairDeltaColRow->Fill(deltaCol, deltaRow);
                hPixelPairDeltaCol->Fill(deltaCol);
                hPixelPairDeltaRow->Fill(deltaRow);
            }
        }
    }

    // Loop over all tracks
    for(auto& track : tracks) {
        total_tracks_++;
        LOG(TRACE) << "Processing track with model " << track->getType() << ", chi2 of " << track->getChi2();
        int assoc_cls_per_track = 0;
        auto min_distance = std::numeric_limits<double>::max();
        bool has_closest_cluster = false;
        double closest_dx = 0.0;
        double closest_dy = 0.0;

        if(clusters.empty()) {
            hNoAssocCls->Fill(0);
            LOG(DEBUG) << "No DUT clusters on the clipboard";
            continue;
        } else {
            LOG(TRACE) << "DUT clusters found on clipboard";
        }

        // Check distance between track and cluster
        auto interceptLocal = m_detector->getLocalIntercept(track.get());
        LOG(TRACE) << "Starting loop over all clusters";
        // Loop over all DUT clusters
        for(auto& cluster : clusters) {

            // distance of track to cluster centre
            double xdistance_centre = std::abs(interceptLocal.X() - cluster->local().x());
            double ydistance_centre = std::abs(interceptLocal.Y() - cluster->local().y());

            // distance of track to nearest pixel: initialise to maximal possible value
            auto xdistance_nearest = std::numeric_limits<double>::max();
            auto ydistance_nearest = std::numeric_limits<double>::max();
            LOG(TRACE) << "Cluster distance to track intercept " << xdistance_centre << "," << ydistance_centre;

            for(auto& pixel : cluster->pixels()) {
                // convert pixel address to local coordinates:
                auto pixelPositionLocal =
                    m_detector->getLocalPosition(static_cast<double>(pixel->column()), static_cast<double>(pixel->row()));

                xdistance_nearest = std::min(xdistance_nearest, std::abs(interceptLocal.X() - pixelPositionLocal.x()));
                ydistance_nearest = std::min(ydistance_nearest, std::abs(interceptLocal.Y() - pixelPositionLocal.y()));

                // Recalculate distances for polar detectors
                if(m_detector->is<PolarDetector>()) {
                    auto polar_det = std::dynamic_pointer_cast<PolarDetector>(m_detector);

                    // Get polar coordinates of cluster, intercept and strip
                    auto cluster_polar = polar_det->getPolarPosition(cluster->local());
                    auto intercept_polar = polar_det->getPolarPosition(interceptLocal);
                    auto strip_polar = polar_det->getPolarPosition(pixelPositionLocal);

                    // Recalculate distance to cluster centre
                    xdistance_centre = intercept_polar.phi() - cluster_polar.phi();
                    ydistance_centre = intercept_polar.r() - cluster_polar.r();

                    // Recalculate distance to nearest strip
                    xdistance_nearest = std::numeric_limits<double>::max();
                    ydistance_nearest = std::numeric_limits<double>::max();
                    xdistance_nearest = std::min(xdistance_nearest, std::abs(intercept_polar.phi() - strip_polar.phi()));
                    ydistance_nearest = std::min(ydistance_nearest, std::abs(intercept_polar.r() - strip_polar.r()));
                }
            }

            hDistX->Fill(static_cast<double>(Units::convert(xdistance_centre - xdistance_nearest, "um")));
            hDistY->Fill(static_cast<double>(Units::convert(ydistance_centre - ydistance_nearest, "um")));
            hDist2D->Fill(interceptLocal.X() - cluster->local().x(), interceptLocal.y() - cluster->local().y());
            hDist2D_fine->Fill(interceptLocal.X() - cluster->local().x(), interceptLocal.y() - cluster->local().y());
            if(clusters.size() >= 2) {
                hDist2D_fine_multiCluster->Fill(interceptLocal.X() - cluster->local().x(),
                                                interceptLocal.y() - cluster->local().y());
            } else {
                hDist2D_fine_singleCluster->Fill(interceptLocal.X() - cluster->local().x(),
                                                 interceptLocal.y() - cluster->local().y());
            }

            // TEMPORARY: fill investigation-only histograms per satellite-structure region
            {
                double dbg_dx = interceptLocal.X() - cluster->local().x();
                double dbg_dy = interceptLocal.y() - cluster->local().y();
                auto within = [](double v, double lo, double hi) { return v >= lo && v <= hi; };
                std::optional<DebugRegion> region;
                if(within(dbg_dx, -0.03, 0.03) && within(dbg_dy, -0.03, 0.03)) {
                    region = DebugRegion::CENTRAL;
                } else if(within(dbg_dx, -0.03, 0.03) && within(dbg_dy, -0.32, -0.26)) {
                    region = DebugRegion::DY_NEG300;
                } else if(within(dbg_dx, 0.045, 0.085) && within(dbg_dy, -0.03, 0.03)) {
                    region = DebugRegion::DX_POS65;
                } else if(within(dbg_dx, -0.12, -0.09) && within(dbg_dy, -0.03, 0.03)) {
                    region = DebugRegion::DX_NEG105;
                } else if(within(dbg_dx, 0.100, 0.116) && within(dbg_dy, -0.03, 0.03)) {
                    region = DebugRegion::DX_POS113;
                } else if(within(dbg_dx, 0.25, 0.31) && within(dbg_dy, -0.03, 0.03)) {
                    region = DebugRegion::DX_POS280;
                } else if(within(dbg_dx, -0.31, -0.25) && within(dbg_dy, -0.03, 0.03)) {
                    region = DebugRegion::DX_NEG280;
                }
                if(region.has_value()) {
                    auto idx = static_cast<size_t>(region.value());
                    hDebugClusterSize_byRegion.at(idx)->Fill(static_cast<double>(cluster->size()));
                    hDebugHitMap_byRegion.at(idx)->Fill(cluster->column(), cluster->row());
                    hDebugTiming_byRegion.at(idx)->Fill(track->timestamp() - cluster->timestamp());
                    const Pixel* seed = cluster->getSeedPixel();
                    if(seed != nullptr) {
                        double fine_time = cluster->timestamp() - static_cast<double>(seed->raw()) * 25.0;
                        hDebugFineTime_byRegion.at(idx)->Fill(fine_time);
                    }

                    // TEMPORARY: hit maps of the OTHER detectors' clusters on this same track, for the same
                    // region (see DUTAssociation.h). track->getClusters() covers every detector the track has
                    // a cluster on -- unlike get_detectors(), which for a per-detector module like this one
                    // only ever returns this DUT. Histograms are booked lazily, the first time each other
                    // detector name is encountered.
                    for(auto* other_cluster : track->getClusters()) {
                        std::string other_name = other_cluster->getDetectorID();
                        if(other_name == m_detector->getName()) {
                            continue;
                        }
                        auto hist_it = hDebugHitMap_byRegion_otherDet.find(other_name);
                        if(hist_it == hDebugHitMap_byRegion_otherDet.end()) {
                            TDirectory* previous_dir = gDirectory;
                            debug_dir_->cd();
                            std::vector<TH2D*> hists;
                            auto n_regions = static_cast<size_t>(DebugRegion::N_REGIONS);
                            hists.reserve(n_regions);
                            for(size_t i = 0; i < n_regions; i++) {
                                std::string suffix = kDebugRegionNames[i];
                                hists.push_back(
                                    new TH2D(("hDebugHitMap_" + suffix + "_" + other_name).c_str(),
                                             ("cluster hitmap on " + other_name + " for tracks with " + m_detector->getName() +
                                              " cluster in region " + suffix + ";col;row")
                                                 .c_str(),
                                             m_detector->nPixels().X(),
                                             -0.5,
                                             m_detector->nPixels().X() - 0.5,
                                             m_detector->nPixels().Y(),
                                             -0.5,
                                             m_detector->nPixels().Y() - 0.5));
                            }
                            hist_it = hDebugHitMap_byRegion_otherDet.emplace(other_name, std::move(hists)).first;
                            if(previous_dir != nullptr) {
                                previous_dir->cd();
                            }
                        }
                        hist_it->second.at(idx)->Fill(other_cluster->column(), other_cluster->row());
                    }
                }

                // TEMPORARY: residual-based delta col/row (see debug_pixel_pair_distance directory), filled only
                // for candidates where both |dbg_dx| and |dbg_dy| exceed 0.08mm.
                if(std::abs(dbg_dx) > 0.08 && std::abs(dbg_dy) > 0.08) {
                    hResidualDeltaCol->Fill(dbg_dx / m_detector->getPitch().X());
                    hResidualDeltaRow->Fill(dbg_dy / m_detector->getPitch().Y());
                }
            }
            if(cluster->columnWidth() == 1) {
                hDistX_1px->Fill(static_cast<double>(Units::convert(xdistance_centre - xdistance_nearest, "um")));
            }
            if(cluster->rowWidth() == 1) {
                hDistY_1px->Fill(static_cast<double>(Units::convert(ydistance_centre - ydistance_nearest, "um")));
            }
            if(cluster->columnWidth() == 2) {
                hDistX_2px->Fill(static_cast<double>(Units::convert(xdistance_centre - xdistance_nearest, "um")));
            }
            if(cluster->rowWidth() == 2) {
                hDistY_2px->Fill(static_cast<double>(Units::convert(ydistance_centre - ydistance_nearest, "um")));
            }
            if(cluster->columnWidth() == 3) {
                hDistX_3px->Fill(static_cast<double>(Units::convert(xdistance_centre - xdistance_nearest, "um")));
            }
            if(cluster->rowWidth() == 3) {
                hDistY_3px->Fill(static_cast<double>(Units::convert(ydistance_centre - ydistance_nearest, "um")));
            }

            // Check if the cluster is close in space (either use cluster centre of closest pixel to track)
            auto xdistance = (use_cluster_centre_ ? xdistance_centre : xdistance_nearest);
            auto ydistance = (use_cluster_centre_ ? ydistance_centre : ydistance_nearest);
            auto distance = sqrt(xdistance * xdistance + ydistance * ydistance);

            // Signed local distances: needed for the bit-noise windows below, since those are direction-dependent
            // (unlike xdistance/ydistance above, which are magnitudes and therefore blind to the sign of the offset).
            double dx_signed = interceptLocal.X() - cluster->local().x();
            double dy_signed = interceptLocal.y() - cluster->local().y();

            // Evaluate distances based on requested type of cut (elliptic or rectangular)
            double norm;
            if(elliptic_cut_) {
                // Check if track-cluster distance lies within ellipse defined by spatial cuts, following this example:
                // https://www.geeksforgeeks.org/check-if-a-point-is-inside-outside-or-on-the-ellipse/
                //
                // ellipse defined by: x^2/a^2 + y^2/b^2 = 1: on ellipse,
                //                                       > 1: outside,
                //                                       < 1: inside
                // Discard track if outside of ellipse
                norm = (xdistance * xdistance) / (spatial_cut_.x() * spatial_cut_.x()) +
                       (ydistance * ydistance) / (spatial_cut_.y() * spatial_cut_.y());
            } else {
                // Use rectangular cut
                norm = std::max((xdistance * xdistance) / (spatial_cut_.x() * spatial_cut_.x()),
                                (ydistance * ydistance) / (spatial_cut_.y() * spatial_cut_.y()));
            }

            // Fill distance histograms for polar detectors
            if(m_detector->is<PolarDetector>()) {
                hDistPhi->Fill(static_cast<double>(Units::convert(xdistance, "mrad")));
                hDistR->Fill(static_cast<double>(Units::convert(ydistance, "mm")));
            }

            if(norm > 1) {
                LOG(DEBUG) << "Discarding DUT cluster with distance (" << Units::display(std::abs(xdistance), {"um", "mm"})
                           << "," << Units::display(std::abs(ydistance), {"um", "mm"}) << ")"
                           << " with local track intersection at " << Units::display(interceptLocal, {"um", "mm"});
                hCutHisto->Fill(1);

                // if bit-noisy associated mode is enabled, check cluster against the re-centred windows in the
                // bit noise matrix. Each row is a signed (dx, dy) offset, so the check must use the signed
                // dx_signed/dy_signed rather than the xdistance/ydistance magnitudes used for the main cut above.
                // A match here is treated exactly like a normal spatial-cut pass: it still has to clear the
                // time/charge cuts below, and can become the track's closest cluster and count towards efficiency.
                bool bitnoise_matched = false;
                for(auto& bit_central : bitnoise_matrix_) {
                    double bit_dx = dx_signed - bit_central[0];
                    double bit_dy = dy_signed - bit_central[1];
                    double bit_norm;
                    if(elliptic_cut_) {
                        bit_norm = (bit_dx * bit_dx) / (spatial_cut_.x() * spatial_cut_.x()) +
                                   (bit_dy * bit_dy) / (spatial_cut_.y() * spatial_cut_.y());
                    } else {
                        bit_norm = std::max((bit_dx * bit_dx) / (spatial_cut_.x() * spatial_cut_.x()),
                                            (bit_dy * bit_dy) / (spatial_cut_.y() * spatial_cut_.y()));
                    }
                    if(bit_norm <= 1) {
                        LOG(DEBUG) << "Bit-noisy associated mode: accepting DUT cluster with distance (" << Units::display(dx_signed, {"um", "mm"}) << ","
                                   << Units::display(dy_signed, {"um", "mm"}) << ")"
                                   << " with local track intersection at " << Units::display(interceptLocal, {"um", "mm"}) << " due to bit-noisy associated mode with bit-noisy window centred at (" << Units::display(bit_central[0], {"um", "mm"}) << ","
                                   << Units::display(bit_central[1], {"um", "mm"}) << ")";
                        bitnoise_matched = true;
                        break;
                    }
                }

                if(!bitnoise_matched) {
                    num_cluster++;
                    continue;
                }
            }

            // Check if the cluster is close in time: |(t_track - t_cluster) - time_cut_mean| <= time_cut
            if(std::abs((track->timestamp() - cluster->timestamp()) - time_cut_mean_) > time_cut_) {
                LOG(DEBUG) << "Discarding DUT cluster with time difference t_track - t_cluster = "
                           << Units::display(track->timestamp() - cluster->timestamp(), {"ms", "ns"})
                           << " (window centre " << Units::display(time_cut_mean_, {"ms", "ns"}) << ")";
                hCutHisto->Fill(2);
                num_cluster++;
                continue;
            }

            // Check if the cluster charge is below cut value
            if(cluster->charge() < charge_cut_) {
                LOG(DEBUG) << "Discarding DUT cluster with charge " << cluster->charge();
                hCutHisto->Fill(3);
                num_cluster++;
                continue;
            }

            LOG(DEBUG) << "Found associated cluster with distance (" << Units::display(abs(xdistance), {"um", "mm"}) << ","
                       << Units::display(abs(ydistance), {"um", "mm"}) << ")";
            track->addAssociatedCluster(cluster.get());
            assoc_cls_per_track++;
            assoc_cluster_counter++;
            num_cluster++;

            // Fill hit maps for the associated cluster and its constituent pixels
            hClusterHitMap->Fill(cluster->column(), cluster->row());
            for(auto& pixel : cluster->pixels()) {
                hPixelHitMap->Fill(pixel->column(), pixel->row());
            }

            // Fill distance to assoc. cluster for polar detectors
            if(m_detector->is<PolarDetector>()) {
                hAssocDistPhi->Fill(static_cast<double>(Units::convert(xdistance, "urad")));
                hAssocDistR->Fill(static_cast<double>(Units::convert(ydistance, "mm")));
            }

            // check if cluster is closest to track
            if(distance < min_distance) {
                min_distance = distance;
                track->setClosestCluster(cluster.get());
                closest_dx = interceptLocal.X() - cluster->local().x();
                closest_dy = interceptLocal.y() - cluster->local().y();
                has_closest_cluster = true;
            }
        }
        if(has_closest_cluster) {
            hDist2D_closest->Fill(closest_dx, closest_dy);
        }
        hNoAssocCls->Fill(assoc_cls_per_track);
        if(assoc_cls_per_track > 0) {
            track_w_assoc_cls++;
        }
    }

    // Return value telling analysis to keep running
    return StatusCode::Success;
}

void DUTAssociation::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    hCutHisto->Scale(1 / double(num_cluster));
    LOG(STATUS) << "In total, " << assoc_cluster_counter << " clusters are associated to " << track_w_assoc_cls
                << " tracks.";
    LOG(INFO) << "Number of tracks with at least one associated cluster: " << track_w_assoc_cls
              << " vs total number of tracks: " << total_tracks_;
    LOG(STATUS) << "DEBUG: hDebugHitMap_byRegion_otherDet has " << hDebugHitMap_byRegion_otherDet.size()
                << " distinct other-detector keys:";
    for(auto& kv : hDebugHitMap_byRegion_otherDet) {
        LOG(STATUS) << "DEBUG:   \"" << kv.first << "\"";
    }
    return;
}
