/**
 * @file
 * @brief Implementation of module AnalysisClusterSizeQuadrant
 *
 * @copyright Copyright (c) 2018-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "AnalysisClusterSizeQuadrant.h"

#include "objects/Cluster.hpp"
#include "objects/Track.hpp"

#include <TAxis.h>
#include <TDirectory.h>

#include <array>
#include <cmath>
#include <set>
#include <vector>

using namespace corryvreckan;

AnalysisClusterSizeQuadrant::AnalysisClusterSizeQuadrant(Configuration& config, std::shared_ptr<Detector> detector)
    : Module(config, detector), m_detector(detector) {

    config_.setDefault<double>("chi2ndof_cut", 3.);
    config_.setDefault<bool>("disable_chi2_cut", false);
    config_.setDefault<double>("spatial_cut_sensoredge", 0.5);
    config_.setDefault<bool>("ignore_neighbors_masked", true);
    config_.setDefault<bool>("use_closest_cluster", true);
    config_.setDefault<double>("time_cut_frameedge", Units::get<double>(20, "ns"));
    config_.setDefault<int>("inpixel_clustersize_bins", 22);
    config_.setDefault<bool>("store_cluster_shape", true);

    chi2_ndof_cut_ = config_.get<double>("chi2ndof_cut");
    disable_chi2_cut_ = config_.get<bool>("disable_chi2_cut");
    spatial_cut_sensoredge_ = config_.get<double>("spatial_cut_sensoredge");
    ignore_neighbors_masked_ = config_.get<bool>("ignore_neighbors_masked");
    use_closest_cluster_ = config_.get<bool>("use_closest_cluster");
    time_cut_frameedge_ = config_.get<double>("time_cut_frameedge");
    inpixel_clustersize_bins_ = config_.get<int>("inpixel_clustersize_bins");
    store_cluster_shape_ = config_.get<bool>("store_cluster_shape");
}

void AnalysisClusterSizeQuadrant::initialize() {
    TDirectory* directory = getROOTDirectory();
    directory->cd();

    auto pitch_x_um = static_cast<double>(Units::convert(m_detector->getPitch().X(), "um"));
    auto pitch_y_um = static_cast<double>(Units::convert(m_detector->getPitch().Y(), "um"));

    std::string mod_axes = "in-pixel x_{track} [#mum];in-pixel y_{track} [#mum];";
    std::string title = "Cluster size distribution vs in-pixel position;" + mod_axes + "cluster size";
    clusterSizeDistvsxmym_ = new TH3F("clusterSizeDistvsxmym",
                                      title.c_str(),
                                      inpixel_clustersize_bins_,
                                      -pitch_x_um / 2.,
                                      pitch_x_um / 2.,
                                      inpixel_clustersize_bins_,
                                      -pitch_y_um / 2.,
                                      pitch_y_um / 2.,
                                      30,
                                      -0.5,
                                      29.5);

    title = "Cluster size distribution vs in-pixel position (quadrant-folded);" + mod_axes + "cluster size";
    clusterSizeDistvsxmymFolded_ = new TH3F("clusterSizeDistvsxmymFolded",
                                            title.c_str(),
                                            inpixel_clustersize_bins_,
                                            -pitch_x_um / 2.,
                                            pitch_x_um / 2.,
                                            inpixel_clustersize_bins_,
                                            -pitch_y_um / 2.,
                                            pitch_y_um / 2.,
                                            30,
                                            -0.5,
                                            29.5);

    if(store_cluster_shape_) {
        // Same in-pixel binning as clusterSizeDistvsxmym_, and the same [-0.5, 29.5] range (30 bins)
        // for columnWidth/rowWidth as is used for cluster size, for consistency.
        const int nbins[4] = {inpixel_clustersize_bins_, inpixel_clustersize_bins_, 30, 30};
        const double xmin[4] = {-pitch_x_um / 2., -pitch_y_um / 2., -0.5, -0.5};
        const double xmax[4] = {pitch_x_um / 2., pitch_y_um / 2., 29.5, 29.5};

        clusterShapeDistvsxmym_ =
            new THnSparseF("clusterShapeDistvsxmym", "Cluster shape distribution vs in-pixel position", 4, nbins, xmin, xmax);
        clusterShapeDistvsxmym_->GetAxis(0)->SetTitle("in-pixel x_{track} [#mum]");
        clusterShapeDistvsxmym_->GetAxis(1)->SetTitle("in-pixel y_{track} [#mum]");
        clusterShapeDistvsxmym_->GetAxis(2)->SetTitle("cluster column width");
        clusterShapeDistvsxmym_->GetAxis(3)->SetTitle("cluster row width");

        clusterShapeDistvsxmymFolded_ = new THnSparseF("clusterShapeDistvsxmymFolded",
                                                        "Cluster shape distribution vs in-pixel position (quadrant-folded)",
                                                        4,
                                                        nbins,
                                                        xmin,
                                                        xmax);
        clusterShapeDistvsxmymFolded_->GetAxis(0)->SetTitle("in-pixel x_{track} [#mum]");
        clusterShapeDistvsxmymFolded_->GetAxis(1)->SetTitle("in-pixel y_{track} [#mum]");
        clusterShapeDistvsxmymFolded_->GetAxis(2)->SetTitle("cluster column width");
        clusterShapeDistvsxmymFolded_->GetAxis(3)->SetTitle("cluster row width");

        // Unlike TH1-derived histograms (TH3F above), THnSparse does not inherit from TH1 and so does
        // not auto-register itself with the current directory on construction -- without this, these
        // two objects would silently be dropped from the output file when the module's directory is
        // written out (TDirectory::Write() only writes objects in its own list).
        directory->Append(clusterShapeDistvsxmym_);
        directory->Append(clusterShapeDistvsxmymFolded_);
    } else {
        clusterShapeDistvsxmym_ = nullptr;
        clusterShapeDistvsxmymFolded_ = nullptr;
    }
}

bool AnalysisClusterSizeQuadrant::acceptTrackDUT(const std::shared_ptr<Track>& track) {
    if(!m_detector->hasIntercept(track.get(), spatial_cut_sensoredge_)) {
        return false;
    }
    if(!m_detector->isWithinROI(track.get())) {
        return false;
    }
    if(m_detector->hitMasked(track.get(), (ignore_neighbors_masked_ ? 1.0 : 0.0))) {
        return false;
    }
    return true;
}

StatusCode AnalysisClusterSizeQuadrant::run(const std::shared_ptr<Clipboard>& clipboard) {

    auto tracks = clipboard->getData<Track>();
    auto event = clipboard->getEvent();

    for(auto& track : tracks) {
        if(!disable_chi2_cut_ && !(track->getChi2ndof() < chi2_ndof_cut_)) {
            continue;
        }

        if(!acceptTrackDUT(track)) {
            continue;
        }

        // Discard tracks close to the readout frame edges, same as AnalysisDUT: the associated
        // cluster's timing there is unreliable for triggerless/frame-based timing reconstruction.
        if(fabs(track->timestamp() - event->end()) < time_cut_frameedge_ ||
           fabs(track->timestamp() - event->start()) < time_cut_frameedge_) {
            continue;
        }

        auto globalIntercept = m_detector->getIntercept(track.get());
        auto localIntercept = m_detector->globalToLocal(globalIntercept);
        auto inpixel = m_detector->inPixel(localIntercept);
        auto xmod_um = static_cast<double>(Units::convert(inpixel.X(), "um"));
        auto ymod_um = static_cast<double>(Units::convert(inpixel.Y(), "um"));

        for(auto assoc_cluster : track->getAssociatedClusters(m_detector->getName())) {
            if(use_closest_cluster_ && track->getClosestCluster(m_detector->getName()) != assoc_cluster) {
                continue;
            }

            clusterSizeDistvsxmym_->Fill(xmod_um, ymod_um, static_cast<double>(assoc_cluster->size()));

            if(store_cluster_shape_) {
                const double coord[4] = {xmod_um,
                                          ymod_um,
                                          static_cast<double>(assoc_cluster->columnWidth()),
                                          static_cast<double>(assoc_cluster->rowWidth())};
                clusterShapeDistvsxmym_->Fill(coord);
            }
        }
    }

    return StatusCode::Success;
}

bool AnalysisClusterSizeQuadrant::checkSquarePixel(const char* histogramName) const {
    auto pitch_x_mm = m_detector->getPitch().X();
    auto pitch_y_mm = m_detector->getPitch().Y();
    if(pitch_x_mm <= 0. || pitch_y_mm <= 0.) {
        return false;
    }

    // A 90-degree rotation only maps a pixel onto itself if it is square -- for a rectangular pixel
    // it would swap the pitch in x and y, mapping the sensor onto a differently-shaped one.
    double rel_diff = std::fabs(pitch_x_mm - pitch_y_mm) / std::max(pitch_x_mm, pitch_y_mm);
    if(rel_diff > 0.001) {
        LOG(WARNING) << "Skipping in-pixel " << histogramName << " quadrant folding for " << m_detector->getName()
                     << ": pixel pitch is not square (pitch_x=" << Units::display(pitch_x_mm, "um")
                     << ", pitch_y=" << Units::display(pitch_y_mm, "um")
                     << ") -- the 4-fold rotational symmetry only applies to square pixels.";
        return false;
    }
    return true;
}

void AnalysisClusterSizeQuadrant::foldClusterSizeDistByQuadrant() {
    if(!checkSquarePixel("cluster-size")) {
        return;
    }

    const int nbins_x = clusterSizeDistvsxmym_->GetNbinsX();
    const int nbins_y = clusterSizeDistvsxmym_->GetNbinsY();
    const int nbins_z = clusterSizeDistvsxmym_->GetNbinsZ();
    auto* xaxis = clusterSizeDistvsxmym_->GetXaxis();
    auto* yaxis = clusterSizeDistvsxmym_->GetYaxis();

    // Flat (ix,iy) -> linear index helper.
    auto binIndex = [nbins_x](int ix, int iy) { return (iy - 1) * nbins_x + (ix - 1); };
    // FindBin(x) lands in the overflow bin whenever x sits exactly on the axis's outer edge (which
    // happens right at the pixel edge for some of the 4 rotated images below) -- clamp back into the
    // valid range instead.
    auto clampBin = [](int bin, int n) { return std::min(std::max(bin, 1), n); };

    // Cache every bin's cluster-size distribution up front so orbits can be summed by simple vector
    // lookups instead of repeated 3D GetBinContent() index arithmetic.
    std::vector<std::vector<double>> content(static_cast<size_t>(nbins_x) * static_cast<size_t>(nbins_y));
    for(int ix = 1; ix <= nbins_x; ++ix) {
        for(int iy = 1; iy <= nbins_y; ++iy) {
            std::vector<double> z(static_cast<size_t>(nbins_z), 0.0);
            for(int iz = 1; iz <= nbins_z; ++iz) {
                z[static_cast<size_t>(iz - 1)] = clusterSizeDistvsxmym_->GetBinContent(ix, iy, iz);
            }
            content[static_cast<size_t>(binIndex(ix, iy))] = std::move(z);
        }
    }

    std::vector<bool> written(static_cast<size_t>(nbins_x) * static_cast<size_t>(nbins_y), false);

    for(int ix = 1; ix <= nbins_x; ++ix) {
        for(int iy = 1; iy <= nbins_y; ++iy) {
            if(written[static_cast<size_t>(binIndex(ix, iy))]) {
                continue; // already written as part of a previously processed orbit
            }

            double x = xaxis->GetBinCenter(ix);
            double y = yaxis->GetBinCenter(iy);

            // The 4 elements of the pure rotation subgroup C4 of the square's symmetry group,
            // applied to this bin's centre: identity and the 3 non-trivial 90-degree rotations.
            // Unlike AnalysisDUT's D4 orbit, the 4 diagonal reflections {(-x,y),(x,-y),(y,x),(-y,-x)}
            // are deliberately not included here. Degenerate images (e.g. the centre bin, which maps
            // to itself under every rotation) collapse the orbit from 4 down to fewer.
            const std::vector<std::pair<double, double>> images = {{x, y}, {-y, x}, {-x, -y}, {y, -x}};

            std::set<int> orbit;
            for(const auto& p : images) {
                int bx = clampBin(xaxis->FindBin(p.first), nbins_x);
                int by = clampBin(yaxis->FindBin(p.second), nbins_y);
                orbit.insert(binIndex(bx, by));
            }

            std::vector<double> summed(static_cast<size_t>(nbins_z), 0.0);
            for(int idx : orbit) {
                const auto& z = content[static_cast<size_t>(idx)];
                for(int iz = 0; iz < nbins_z; ++iz) {
                    summed[static_cast<size_t>(iz)] += z[static_cast<size_t>(iz)];
                }
            }

            for(int idx : orbit) {
                int jx = idx % nbins_x + 1;
                int jy = idx / nbins_x + 1;
                for(int iz = 1; iz <= nbins_z; ++iz) {
                    clusterSizeDistvsxmymFolded_->SetBinContent(jx, jy, iz, summed[static_cast<size_t>(iz - 1)]);
                }
                written[static_cast<size_t>(idx)] = true;
            }
        }
    }

    // SetBinContent() does not touch fEntries (only Fill() does), so the stats box would otherwise
    // show a meaningless entry count -- set it explicitly to match the (unfolded) input statistics,
    // since folding redistributes entries but does not create or destroy any.
    clusterSizeDistvsxmymFolded_->SetEntries(clusterSizeDistvsxmym_->GetEntries());
}

void AnalysisClusterSizeQuadrant::foldClusterShapeDistByQuadrant() {
    if(!store_cluster_shape_) {
        return;
    }
    if(!checkSquarePixel("cluster-shape")) {
        return;
    }

    auto* xaxis = clusterShapeDistvsxmym_->GetAxis(0);
    auto* yaxis = clusterShapeDistvsxmym_->GetAxis(1);
    auto* cwaxis = clusterShapeDistvsxmym_->GetAxis(2);
    auto* rwaxis = clusterShapeDistvsxmym_->GetAxis(3);

    const int nbins_x = xaxis->GetNbins();
    const int nbins_y = yaxis->GetNbins();
    const int nbins_cw = cwaxis->GetNbins();
    const int nbins_rw = rwaxis->GetNbins();

    // FindBin(x) lands in the overflow bin whenever x sits exactly on the axis's outer edge (as in
    // foldClusterSizeDistByQuadrant()) -- clamp back into the valid range.
    auto clampBin = [](int bin, int n) { return std::min(std::max(bin, 1), n); };

    // Flat (ix,iy,icw,irw) -> linear index, and its inverse, for the "already folded" bookkeeping
    // below (ix varies fastest, irw slowest -- the two must agree with each other).
    auto binIndex4 = [nbins_x, nbins_y, nbins_cw](int ix, int iy, int icw, int irw) -> long long {
        return static_cast<long long>(ix - 1) +
               static_cast<long long>(nbins_x) *
                   ((iy - 1) + static_cast<long long>(nbins_y) * ((icw - 1) + static_cast<long long>(nbins_cw) * (irw - 1)));
    };
    auto decodeIndex4 = [nbins_x, nbins_y, nbins_cw](long long idx) -> std::array<int, 4> {
        int jx = static_cast<int>(idx % nbins_x) + 1;
        idx /= nbins_x;
        int jy = static_cast<int>(idx % nbins_y) + 1;
        idx /= nbins_y;
        int jcw = static_cast<int>(idx % nbins_cw) + 1;
        idx /= nbins_cw;
        int jrw = static_cast<int>(idx) + 1;
        return {jx, jy, jcw, jrw};
    };

    std::vector<bool> written(static_cast<size_t>(nbins_x) * static_cast<size_t>(nbins_y) * static_cast<size_t>(nbins_cw) *
                                   static_cast<size_t>(nbins_rw),
                               false);

    for(int ix = 1; ix <= nbins_x; ++ix) {
        for(int iy = 1; iy <= nbins_y; ++iy) {
            for(int icw = 1; icw <= nbins_cw; ++icw) {
                for(int irw = 1; irw <= nbins_rw; ++irw) {
                    long long idx = binIndex4(ix, iy, icw, irw);
                    if(written[static_cast<size_t>(idx)]) {
                        continue; // already written as part of a previously processed orbit
                    }

                    double x = xaxis->GetBinCenter(ix);
                    double y = yaxis->GetBinCenter(iy);
                    double cw = cwaxis->GetBinCenter(icw);
                    double rw = rwaxis->GetBinCenter(irw);

                    // The same C4 rotation subgroup as foldClusterSizeDistByQuadrant(), but here
                    // columnWidth/rowWidth are swapped for the two odd (90-/270-degree) rotation
                    // images, since turning the sensor 90 degrees turns "3 columns wide" into "3 rows
                    // wide". The identity and 180-degree images keep columnWidth/rowWidth as-is.
                    const std::array<std::array<double, 4>, 4> images = {
                        {{x, y, cw, rw}, {-y, x, rw, cw}, {-x, -y, cw, rw}, {y, -x, rw, cw}}};

                    std::set<long long> orbit;
                    for(const auto& im : images) {
                        int bx = clampBin(xaxis->FindBin(im[0]), nbins_x);
                        int by = clampBin(yaxis->FindBin(im[1]), nbins_y);
                        int bcw = clampBin(cwaxis->FindBin(im[2]), nbins_cw);
                        int brw = clampBin(rwaxis->FindBin(im[3]), nbins_rw);
                        orbit.insert(binIndex4(bx, by, bcw, brw));
                    }

                    double summed = 0.0;
                    for(long long member : orbit) {
                        auto coord = decodeIndex4(member);
                        const Int_t coordArr[4] = {coord[0], coord[1], coord[2], coord[3]};
                        summed += clusterShapeDistvsxmym_->GetBinContent(coordArr);
                    }

                    // Only write non-zero orbits: SetBinContent() on a THnSparse allocates the bin,
                    // so writing every empty orbit here (the vast majority, since most (x, y,
                    // columnWidth, rowWidth) combinations never occur) would defeat the point of using
                    // a sparse histogram in the first place.
                    if(summed != 0.0) {
                        for(long long member : orbit) {
                            auto coord = decodeIndex4(member);
                            const Int_t coordArr[4] = {coord[0], coord[1], coord[2], coord[3]};
                            clusterShapeDistvsxmymFolded_->SetBinContent(coordArr, summed);
                        }
                    }
                    for(long long member : orbit) {
                        written[static_cast<size_t>(member)] = true;
                    }
                }
            }
        }
    }

    clusterShapeDistvsxmymFolded_->SetEntries(clusterShapeDistvsxmym_->GetEntries());
}

void AnalysisClusterSizeQuadrant::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    foldClusterSizeDistByQuadrant();
    foldClusterShapeDistByQuadrant();
}
