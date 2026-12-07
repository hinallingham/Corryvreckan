/**
 * @file
 * @brief Implementation of module Tracking4D
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "Tracking4D.h"
#include <TBox.h>
#include <TCanvas.h>
#include <TDirectory.h>
#include <TF1.h>
#include <TLine.h>

#include "tools/cuts.h"
#include "tools/kdtree.h"

using namespace corryvreckan;
using namespace std;

Tracking4D::Tracking4D(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors)
    : Module(config, std::move(detectors)) {

    // Backwards compatibility: also allow timing_cut to be used for time_cut_abs and spatial_cut for spatial_cut_abs
    config_.setAlias("time_cut_abs", "timing_cut", true);
    config_.setAlias("spatial_cut_abs", "spatial_cut", true);

    config_.setDefault<size_t>("min_hits_on_track", 6);
    config_.setDefault<bool>("exclude_dut", true);
    config_.setDefault<std::string>("track_model", "straightline");
    config_.setDefault<double>("momentum", Units::get<double>(5, "GeV"));
    config_.setDefault<double>("lorentz_beta", 1);
    config_.setDefault<int>("particle_charge", 1);
    config_.setDefault<double>("max_plot_chi2", 50.0);
    config_.setDefault<double>("angle_plot_range", 0.01);
    // Rebin factor for trackAngleX_rebinned/trackAngleY_rebinned (see finalize()): number of
    // adjacent fine bins merged into one. Default 80 -> 0.01rad*2/2000*80 = 0.8mrad/bin, wider than
    // the pixel_pitch/baseline quantization period typical of a 2-3 plane telescope (~0.7mrad for
    // 36.4um pixels over a 50.8mm baseline), so that comb structure averages out.
    config_.setDefault<int>("angle_rebin_factor", 80);
    config_.setDefault<double>("volume_radiation_length", Units::get<double>(304.2, "m"));
    config_.setDefault<bool>("volume_scattering", false);
    config_.setDefault<bool>("reject_by_roi", false);
    config_.setDefault<bool>("unique_cluster_usage", false);
    config_.setDefault<bool>("exclude_auxiliary", true);
    config_.setDefault<double>("correlation_time_binning", Units::get<double>(0.2, "ns"));

    if(config_.count({"time_cut_rel", "time_cut_abs"}) == 0) {
        config_.setDefault("time_cut_rel", 3.0);
    }
    if(config_.count({"spatial_cut_rel", "spatial_cut_abs"}) == 0) {
        config_.setDefault("spatial_cut_rel", 3.0);
    }

    // timing cut, relative (x * time_resolution) or absolute:
    time_cuts_ = corryvreckan::calculate_cut<double>("time_cut", config_, get_regular_detectors(true));
    // spatial cut, relative (x * spatial_resolution) or absolute:
    spatial_cuts_ = corryvreckan::calculate_cut<XYVector>("spatial_cut", config_, get_regular_detectors(true));

    // Optional spatial window cut on the reference-pair seed itself, only active if explicitly configured. See the
    // member documentation in the header for why this is needed for exactly-two-reference-plane setups.
    use_seed_spatial_cut_ = config_.has("seed_spatial_cut_abs");
    if(use_seed_spatial_cut_) {
        seed_spatial_cut_ = config_.get<XYVector>("seed_spatial_cut_abs");
        config_.setDefault<XYVector>("seed_spatial_offset", XYVector());
        seed_spatial_offset_ = config_.get<XYVector>("seed_spatial_offset");
    }

    config_.setDefault<int>("max_tracks", -1);
    min_hits_on_track_ = config_.get<size_t>("min_hits_on_track");
    max_tracks_ = config_.get<int>("max_tracks");
    exclude_DUT_ = config_.get<bool>("exclude_dut");
    //exclude_DUT_ = true;

    require_detectors_ = config_.getArray<std::string>("require_detectors", {});
    exclude_from_seed_ = config_.getArray<std::string>("exclude_from_seed", {});
    timestamp_from_ = config_.get<std::string>("timestamp_from", {});
    if(!timestamp_from_.empty() &&
       std::find(require_detectors_.begin(), require_detectors_.end(), timestamp_from_) == require_detectors_.end()) {
        LOG(WARNING) << "Adding detector " << timestamp_from_
                     << " to list of required detectors as it provides the timestamp";
        require_detectors_.push_back(timestamp_from_);
    }

    track_model_ = config_.get<std::string>("track_model");
    momentum_ = config_.get<double>("momentum");
    beta_ = config_.get<double>("lorentz_beta");
    charge_ = config_.get<int>("particle_charge");
    max_plot_chi2_ = config_.get<double>("max_plot_chi2");
    angle_plot_range_ = config_.get<double>("angle_plot_range");
    angle_rebin_factor_ = config_.get<int>("angle_rebin_factor");
    correlation_time_binning_ = config_.get<double>("correlation_time_binning");
    volume_radiation_length_ = config_.get<double>("volume_radiation_length");
    use_volume_scatterer_ = config_.get<bool>("volume_scattering");
    reject_by_ROI_ = config_.get<bool>("reject_by_roi");
    unique_cluster_usage_ = config_.get<bool>("unique_cluster_usage");
    exclude_auxiliary_ = config_.get<bool>("exclude_auxiliary");

    use_timersignal_timestamp_ = !timestamp_from_.empty() && get_detector(timestamp_from_)->isAuxiliary();
    if(use_timersignal_timestamp_ && exclude_auxiliary_) {
        throw InvalidValueError(config_,
                                "timestamp_from",
                                "Auxiliary devices are excluded in tracking via 'exclude_auxiliary' but an auxiliary device "
                                "is required via 'timestamp_from'");
    }

    // print a warning if volumeScatterer are used as this causes fit failures
    // that are still not understood
    if(use_volume_scatterer_) {
        LOG_ONCE(WARNING) << "Taking volume scattering effects into account is still WIP and causes the GBL to fail - these "
                             "tracks are rejected";
    }

    // print a warning if beam energy < 1 GeV
    if(momentum_ < Units::get<double>(1, "GeV")) {
        LOG(WARNING) << "Beam energy is less than 1 GeV";
    }

    // warning if wrong beta
    if(beta_ <= 0 || beta_ > 1) {
        throw InvalidValueError(config_, "lorentz_beta", "Lorentz beta must be larger than 0 and smaller than 1!");
    }
}

void Tracking4D::initialize() {

    // Set up histograms
    std::string title = "Track #chi^{2};#chi^{2};events";
    trackChi2 = new TH1F("trackChi2", title.c_str(), 300, 0, 3 * max_plot_chi2_);
    title = "Track #chi^{2}/ndof;#chi^{2}/ndof;events";
    trackChi2ndof = new TH1F("trackChi2ndof", title.c_str(), 500, 0, max_plot_chi2_);
    title = "Clusters per track;clusters;tracks";
    clustersPerTrack = new TH1F("clustersPerTrack", title.c_str(), 10, -0.5, 9.5);
    title = "Track multiplicity;tracks;events";
    tracksPerEvent = new TH1F("tracksPerEvent", title.c_str(), 100, -0.5, 99.5);
    title = "Track angle X;angle_{x} [rad];events";
    trackAngleX = new TH1F("trackAngleX", title.c_str(), 2000, -0.01, 0.01);
    title = "Track angle Y;angle_{y} [rad];events";
    trackAngleY = new TH1F("trackAngleY", title.c_str(), 2000, -0.01, 0.01);
    title = "Track time within event;track time - event start;events";
    trackTime = new TH1F("trackTime", title.c_str(), 1000, 0, 460.8);
    title = "Track time with respect to first trigger;track time - trigger;events";
    trackTimeTrigger = new TH1F("trackTimeTrigger", title.c_str(), 1000, -230.4, 230.4);
    title = "Track time with respect to timersignals;track time - timer signal time;events";
    trackTime_v_timer_signal = new TH1F("trackTime_v_timer_signal", title.c_str(), 1000, -230.4, 230.4);
    title = "Track time with respect to first trigger vs. track chi2;track time - trigger;track #chi^{2};events";
    trackTimeTriggerChi2 = new TH2F("trackTimeTriggerChi2", title.c_str(), 1000, -230.4, 230.4, 15, 0, 15);
    tracksVsTime = new TH1F("tracksVsTime", "Number of tracks vs. time; time [s]; # entries", 3e6, 0, 3e3);
    title = "Track angle 2D map;angle_{x} [rad];angle_{y} [rad]";
    trackAngle2D_ = new TH2F("trackAngle2D", title.c_str(), 200, -0.01, 0.01, 200, -0.01, 0.01);

    // reference-role detector (geometry role="reference"), used to book/fill correlationX_ref etc. below
    reference_detector_ = get_reference();

    // min and max value
    double min_z = 999.9;
    double max_z = -999.9;
    double min_x = 999.9;
    double max_x = -999.9;
    double min_y = 999.9;
    double max_y = -999.9;
    
    // Loop over all planes
    for(auto& detector : get_regular_detectors(true)) {
        auto detectorID = detector->getName();

        TDirectory* directory = getROOTDirectory();
        TDirectory* local_directory = directory->mkdir(detectorID.c_str());

        if(local_directory == nullptr) {
            throw RuntimeError("Cannot create or access local ROOT directory for module " + this->getUniqueName());
        }
        local_directory->cd();

        title = detectorID + " kink X;kink_{x} [rad];events";
        kinkX[detectorID] = new TH1F("kinkX", title.c_str(), 500, -0.001, 0.001);
        title = detectorID + " kink Y;kink_{y} [rad];events";
        kinkY[detectorID] = new TH1F("kinkY", title.c_str(), 500, -0.001, 0.001);
        title = detectorID + " kink 2D map (GBL);kink_{x} [rad];kink_{y} [rad];events";
        kinkMap_[detectorID] = new TH2F("kinkMap", title.c_str(), 100, -0.001, 0.001, 100, -0.001, 0.001);

        local_intersects_[detectorID] = new TH2F("local_intersect",
                                                 "local intersect, col, row",
                                                 detector->nPixels().X(),
                                                 0,
                                                 detector->nPixels().X(),
                                                 detector->nPixels().Y(),
                                                 0,
                                                 detector->nPixels().Y());
        global_intersects_[detectorID] = new TH2F("global_intersect",
                                                  "global intersect, global intercept x [mm];global intercept y [mm]",
                                                  600,
                                                  -30,
                                                  30,
                                                  600,
                                                  -30,
                                                  30);

        if(use_seed_spatial_cut_) {
            // B2: distance between clusters on this plane, split by whether the event ended up accepted or dropped
            // as ambiguous. A pixel-scale excess in the rejected distribution would indicate cluster splitting rather
            // than genuine two-particle events.
            title = detectorID + " same-plane cluster distance, accepted events;distance [mm];pairs";
            seedClusterDistanceAccepted_[detectorID] = new TH1F("seedClusterDistance_accepted", title.c_str(), 1000, 0, 5.0);
            title = detectorID + " same-plane cluster distance, ambiguous-dropped events;distance [mm];pairs";
            seedClusterDistanceRejected_[detectorID] = new TH1F("seedClusterDistance_rejected", title.c_str(), 1000, 0, 5.0);

            if(detector->isDUT()) {
                // B3: DUT extrapolation map for candidate pairs belonging to ambiguous-dropped events, to compare
                // against the existing global_intersects_ map (accepted tracks) for a position-dependence check.
                seedRejectedIntersects_[detectorID] = new TH2F(
                    "seedRejectedIntersects",
                    "global intersect of ambiguous-dropped candidate pairs;global intercept x [mm];global intercept y [mm]",
                    600,
                    -30,
                    30,
                    600,
                    -30,
                    30);
            }
        }

        title = detectorID + "local track resolution x; resolution x [mm] ;events";
        local_resolution_x_[detectorID] =
            new TH1F("LocalTRackResolutionX", title.c_str(), 500, 0, detector->getPitch().X() / 5.);

        title = detectorID + "local track resolution y; resolution x [mm]; events";
        local_resolution_y_[detectorID] =
            new TH1F("LocalTRackResolutionY", title.c_str(), 500, 0, detector->getPitch().Y() / 5.);

        // Do not create plots for detectors not participating in the tracking:
        if(exclude_DUT_ && detector->isDUT()) {
            continue;
        }

        title = detectorID + " cluster column width vs. track angle X;angle_{x} [rad];cluster column width";
        clusterSizeVsAngleX_[detectorID] =
            new TH2F("clusterSizeVsAngleX", title.c_str(), 200, -angle_plot_range_, angle_plot_range_, 10, 0.5, 10.5);
        title = detectorID + " cluster row width vs. track angle Y;angle_{y} [rad];cluster row width";
        clusterSizeVsAngleY_[detectorID] =
            new TH2F("clusterSizeVsAngleY", title.c_str(), 200, -angle_plot_range_, angle_plot_range_, 10, 0.5, 10.5);
        title = detectorID + " mean cluster size vs. track angle;angle_{x} [rad];angle_{y} [rad];mean cluster size [pixels]";
        clusterSizeVsAngle2D_[detectorID] =
            new TProfile2D("clusterSizeVsAngle2D", title.c_str(), 100, -angle_plot_range_, angle_plot_range_, 100, -angle_plot_range_, angle_plot_range_);

        // local
        TDirectory* local_res = local_directory->mkdir("local_residuals");
        local_res->cd();
        title = detectorID + "Local Residual X;x-x_{track} [mm];events";
        residualsX_local[detectorID] =
            new TH1F("LocalResidualsX", title.c_str(), 500, -3 * detector->getPitch().X(), 3 * detector->getPitch().X());
        title = detectorID + "Local  Residual X, cluster column width 1;x-x_{track} [mm];events";
        residualsXwidth1_local[detectorID] = new TH1F(
            "LocalResidualsXwidth1", title.c_str(), 500, -3 * detector->getPitch().X(), 3 * detector->getPitch().X());
        title = detectorID + "Local  Residual X, cluster column width  2;x-x_{track} [mm];events";
        residualsXwidth2_local[detectorID] = new TH1F(
            "LocalResidualsXwidth2", title.c_str(), 500, -3 * detector->getPitch().X(), 3 * detector->getPitch().X());
        title = detectorID + "Local  Residual X, cluster column width  3;x-x_{track} [mm];events";
        residualsXwidth3_local[detectorID] = new TH1F(
            "LocalResidualsXwidth3", title.c_str(), 500, -3 * detector->getPitch().X(), 3 * detector->getPitch().X());
        title = detectorID + "Local  Residual Y;y-y_{track} [mm];events";
        residualsY_local[detectorID] =
            new TH1F("LocalResidualsY", title.c_str(), 500, -3 * detector->getPitch().Y(), 3 * detector->getPitch().Y());
        title = detectorID + "Local  Residual Y, cluster row width 1;y-y_{track} [mm];events";
        residualsYwidth1_local[detectorID] = new TH1F(
            "LocalResidualsYwidth1", title.c_str(), 500, -3 * detector->getPitch().Y(), 3 * detector->getPitch().Y());
        title = detectorID + "Local  Residual Y, cluster row width 2;y-y_{track} [mm];events";
        residualsYwidth2_local[detectorID] = new TH1F(
            "LocalResidualsYwidth2", title.c_str(), 500, -3 * detector->getPitch().Y(), 3 * detector->getPitch().Y());
        title = detectorID + "Local  Residual Y, cluster row width 3;y-y_{track} [mm];events";
        residualsYwidth3_local[detectorID] = new TH1F(
            "LocalResidualsYwidth3", title.c_str(), 500, -3 * detector->getPitch().Y(), 3 * detector->getPitch().Y());

        title = detectorID + " Pull X;x-x_{track}/resolution;events";
        pullX_local[detectorID] = new TH1F("LocalpullX", title.c_str(), 500, -5, 5);

        title = detectorID + " Pull Y;y-y_{track}/resolution;events";
        pullY_local[detectorID] = new TH1F("Localpully", title.c_str(), 500, -5, 5);
        // global
        TDirectory* global_res = local_directory->mkdir("global_residuals");
        global_res->cd();
        title = detectorID + "global Residual X;x-x_{track} [mm];events";
        residualsX_global[detectorID] =
            new TH1F("GlobalResidualsX", title.c_str(), 500, -3 * detector->getPitch().X(), 3 * detector->getPitch().X());

        title = detectorID + " global  Residual X vs. global position X;x-x_{track} [mm];x [mm]";
        residualsX_vs_positionX_global[detectorID] =
            new TH2F("GlobalResidualsX_vs_GlobalPositionX",
                     title.c_str(),
                     500,
                     -3 * detector->getPitch().X(),
                     3 * detector->getPitch().X(),
                     400,
                     detector->displacement().X() - detector->getGlobalExtent().X() / 1.5,
                     detector->displacement().X() + detector->getGlobalExtent().X() / 1.5);
        title = detectorID + " global  Residual X vs. global position Y;x-x_{track} [mm];y [mm]";
        residualsX_vs_positionY_global[detectorID] =
            new TH2F("GlobalResidualsX_vs_GlobalPositionY",
                     title.c_str(),
                     500,
                     -3 * detector->getPitch().X(),
                     3 * detector->getPitch().X(),
                     400,
                     detector->displacement().Y() - detector->getGlobalExtent().Y() / 1.5,
                     detector->displacement().X() + detector->getGlobalExtent().Y() / 1.5);

        title = detectorID + "global  Residual X, cluster column width 1;x-x_{track} [mm];events";
        residualsXwidth1_global[detectorID] = new TH1F(
            "GlobalResidualsXwidth1", title.c_str(), 500, -3 * detector->getPitch().X(), 3 * detector->getPitch().X());
        title = detectorID + "global  Residual X, cluster column width 2;x-x_{track} [mm];events";
        residualsXwidth2_global[detectorID] = new TH1F(
            "GlobalResidualsXwidth2", title.c_str(), 500, -3 * detector->getPitch().X(), 3 * detector->getPitch().X());
        title = detectorID + "global  Residual X, cluster column width 3;x-x_{track} [mm];events";
        residualsXwidth3_global[detectorID] = new TH1F(
            "GlobalResidualsXwidth3", title.c_str(), 500, -3 * detector->getPitch().X(), 3 * detector->getPitch().X());
        title = detectorID + " Pull X;x-x_{track}/resolution;events";
        pullX_global[detectorID] = new TH1F("GlobalpullX", title.c_str(), 500, -5, 5);
        title = detectorID + "global  Residual Y;y-y_{track} [mm];events";
        residualsY_global[detectorID] =
            new TH1F("GlobalResidualsY", title.c_str(), 500, -3 * detector->getPitch().Y(), 3 * detector->getPitch().Y());

        title = detectorID + " global  Residual Y vs. global position Y;y-y_{track} [mm];y [mm]";
        residualsY_vs_positionY_global[detectorID] = new TH2F("GlobalResidualsY_vs_GlobalPositionY",
                                                              title.c_str(),
                                                              500,
                                                              -3 * detector->getPitch().Y(),
                                                              3 * detector->getPitch().Y(),
                                                              400,
                                                              -detector->getGlobalExtent().Y() / 1.5,
                                                              detector->getGlobalExtent().Y() / 1.5);
        title = detectorID + " global  Residual Y vs. global position X;y-y_{track} [mm];x [mm]";
        residualsY_vs_positionX_global[detectorID] = new TH2F("GlobalResidualsY_vs_GlobalPositionX",
                                                              title.c_str(),
                                                              500,
                                                              -3 * detector->getPitch().Y(),
                                                              3 * detector->getPitch().Y(),
                                                              400,
                                                              -detector->getGlobalExtent().X() / 1.5,
                                                              detector->getGlobalExtent().X() / 1.5);

        title = detectorID + "global  Residual Y, cluster row width 1;y-y_{track} [mm];events";
        residualsYwidth1_global[detectorID] = new TH1F(
            "GlobalResidualsYwidth1", title.c_str(), 500, -3 * detector->getPitch().Y(), 3 * detector->getPitch().Y());
        title = detectorID + "global  Residual Y, cluster row width 2;y-y_{track} [mm];events";
        residualsYwidth2_global[detectorID] = new TH1F(
            "GlobalResidualsYwidth2", title.c_str(), 500, -3 * detector->getPitch().Y(), 3 * detector->getPitch().Y());
        title = detectorID + "global  Residual Y, cluster row width 3;y-y_{track} [mm];events";
        residualsYwidth3_global[detectorID] = new TH1F(
            "GlobalResidualsYwidth3", title.c_str(), 500, -3 * detector->getPitch().Y(), 3 * detector->getPitch().Y());
        title = detectorID + " Pull Y;y-y_{track}/resolution;events";
        pullY_global[detectorID] = new TH1F("Globalpully", title.c_str(), 500, -5, 5);

        residualsZ_global[detectorID] = new TH1F("GlobalResidualsz", title.c_str(), 500, -0.1, 0.1);
        title = detectorID + "global  Residual Z, cluster row width 1;z_{track}-z [mm];events";

        // Correlation of this detector's cluster vs. the reference-role detector's cluster on the same track,
        // filled after all cuts. Not meaningful for the reference detector against itself, so skip it.
        if(reference_detector_ && detector != reference_detector_) {
            TDirectory* ref_corr = local_directory->mkdir("reference_correlation");
            ref_corr->cd();
            title = detectorID + " correlation X vs. reference (" + reference_detector_->getName() +
                    ");x_{ref}-x [mm];tracks";
            correlationX_ref[detectorID] = new TH1F("CorrelationX_ref", title.c_str(), 2000, -10.0, 10.0);
            title = detectorID + " correlation Y vs. reference (" + reference_detector_->getName() +
                    ");y_{ref}-y [mm];tracks";
            correlationY_ref[detectorID] = new TH1F("CorrelationY_ref", title.c_str(), 2000, -10.0, 10.0);
            title = detectorID + " correlation time vs. reference (" + reference_detector_->getName() +
                    ");t_{ref}-t [ns];tracks";
            int correlation_time_nbins = static_cast<int>(std::round(200.0 / correlation_time_binning_));
            correlationTime_ref[detectorID] =
                new TH1F("CorrelationTime_ref", title.c_str(), correlation_time_nbins, -100.0, 100.0);
        }

        // get detector geometry information
        double z = detector->displacement().z();
        ROOT::Math::XYZVector extent = detector->getGlobalExtent();
        if(z < min_z) min_z = z;
        if(z > max_z) max_z = z;
        if(extent.X() > max_x) max_x = extent.X();
        if(extent.X() < min_x) min_x = extent.X();
        if(extent.Y() > max_y) max_y = extent.Y();  
        if(extent.Y() < min_y) min_y = extent.Y();

    }

    // new histograms for beam tests
    double plot_margin_min = min_z - 10.0;
    double plot_margin_max = max_z + 10.0;
    double plot_margin_x_min = min_x - 10.0;
    double plot_margin_x_max = max_x + 10.0;
    double plot_margin_y_min = min_y - 10.0;
    double plot_margin_y_max = max_y + 10.0;

    title = "Track side view X;z [mm];x [mm]";
    trackSideViewX = new TH2F("trackSideViewX", title.c_str(), 600, plot_margin_min, plot_margin_max, 6000, -6.0, 6.0);
    title = "Track side view Y;z [mm];y [mm]";
    trackSideViewY = new TH2F("trackSideViewY", title.c_str(), 600, plot_margin_min, plot_margin_max, 6000, -6.0, 6.0);

    if(use_seed_spatial_cut_) {
        // Wide range to capture both the narrow true-pair peak (um scale) and the broad mis-pairing pedestal (beam
        // size, typically mm scale); fine binning to still resolve the peak within that range.
        seedDeltaX_ = new TH1F("seedDeltaX_allPairs", "reference pair #Deltax (all candidates);x_{1}-x_{2} [mm];pairs",
                               2000, -10.0, 10.0);
        seedDeltaY_ = new TH1F("seedDeltaY_allPairs", "reference pair #Deltay (all candidates);y_{1}-y_{2} [mm];pairs",
                               2000, -10.0, 10.0);
        seedDeltaXMult1_ = new TH1F("seedDeltaX_mult1",
                                    "reference pair #Deltax (multiplicity-1 events only);x_{1}-x_{2} [mm];pairs",
                                    2000,
                                    -10.0,
                                    10.0);
        seedDeltaYMult1_ = new TH1F("seedDeltaY_mult1",
                                    "reference pair #Deltay (multiplicity-1 events only);y_{1}-y_{2} [mm];pairs",
                                    2000,
                                    -10.0,
                                    10.0);
        seedDeltaXMultGE2_ = new TH1F(
            "seedDeltaX_multGE2",
            "reference pair #Deltax (events with multiplicity #geq2 on either reference plane);x_{1}-x_{2} [mm];pairs",
            2000,
            -10.0,
            10.0);
        seedDeltaYMultGE2_ = new TH1F(
            "seedDeltaY_multGE2",
            "reference pair #Deltay (events with multiplicity #geq2 on either reference plane);y_{1}-y_{2} [mm];pairs",
            2000,
            -10.0,
            10.0);
        seedDeltaXY_ = new TH2F("seedDeltaXY_allPairs",
                                "reference pair #Deltax vs #Deltay (all candidates);x_{1}-x_{2} [mm];y_{1}-y_{2} [mm]",
                                500,
                                -10.0,
                                10.0,
                                500,
                                -10.0,
                                10.0);

        // B1: event outcome vs event multiplicity (max cluster count of the two reference planes). Meant to be
        // stacked (e.g. via THStack) to show the breakdown of accepted/ambiguous/window-fail events per multiplicity.
        seedEventsAccepted_ =
            new TH1F("seedEvents_accepted", "Events with an accepted seed pair;max(N_{ref1}, N_{ref2});events", 50, -0.5, 49.5);
        seedEventsAmbiguous_ = new TH1F(
            "seedEvents_ambiguous", "Events dropped as ambiguous;max(N_{ref1}, N_{ref2});events", 50, -0.5, 49.5);
        seedEventsWindowFail_ = new TH1F(
            "seedEvents_windowFail", "Events with no pair passing the window;max(N_{ref1}, N_{ref2});events", 50, -0.5, 49.5);
    }
}

double Tracking4D::calculate_average_timestamp(const Track* track) {
    double sum_weighted_time = 0;
    double sum_weights = 0;
    for(auto& cluster : track->getClusters()) {
        double weight = 1 / (time_cuts_[get_detector(cluster->getDetectorID())]);
        double time_of_flight = static_cast<double>(Units::convert(cluster->global().z(), "mm") / (299.792458));
        sum_weights += weight;
        sum_weighted_time += (static_cast<double>(Units::convert(cluster->timestamp(), "ns")) - time_of_flight) * weight;
    }
    return (sum_weighted_time / sum_weights);
}

StatusCode Tracking4D::run(const std::shared_ptr<Clipboard>& clipboard) {

    LOG(DEBUG) << "Start of event";
    // Container for all clusters, and detectors in tracking
    map<std::shared_ptr<Detector>, KDTree<Cluster>> trees;

    std::shared_ptr<Detector> reference_first, reference_last;
    for(auto& detector : get_regular_detectors(!exclude_DUT_)) {
        // Get the clusters
        auto tempClusters = clipboard->getData<Cluster>(detector->getName());
        LOG(DEBUG) << "Detector " << detector->getName() << " has " << tempClusters.size() << " clusters on the clipboard";
        if(!tempClusters.empty()) {
            // Store them
            LOG(DEBUG) << "Picked up " << tempClusters.size() << " clusters from " << detector->getName();

            trees.emplace(std::piecewise_construct, std::make_tuple(detector), std::make_tuple());
            trees[detector].buildTrees(tempClusters);

            // Get first and last detectors with clusters on them:
            if(std::find(exclude_from_seed_.begin(), exclude_from_seed_.end(), detector->getName()) ==
               exclude_from_seed_.end()) {
                if(!reference_first) {
                    reference_first = detector;
                }
                reference_last = detector;
            } else {
                LOG(DEBUG) << "Not using " << detector->getName() << " as seed as chosen by config file.";
            }
        }
    }

    // If there are no detectors or less than the required minimal number of planes with clusters then stop trying to track
    if((reference_first == reference_last) || (trees.size() < min_hits_on_track_)) {
        // Fill histogram
        tracksPerEvent->Fill(0);

        LOG(DEBUG) << "Too few hit detectors for finding a track; end of event.";
        return StatusCode::Success;
    }

    // Output track container
    TrackVector tracks;

    // Time cut for combinations of reference clusters and for reference track with additional detector
    auto time_cut_ref = std::max(time_cuts_[reference_first], time_cuts_[reference_last]);
    auto time_cut_ref_track = std::min(time_cuts_[reference_first], time_cuts_[reference_last]);

    // Collect the reference cluster pairs to build tracks from. Without the seed spatial cut, every combination
    // passing the time cut is used, exactly as before. With it enabled, pairs must additionally fall within the
    // Delta x/y window around the configured seed_spatial_offset_; if more than one accepted pair shares a cluster,
    // there is no information available (with only two reference planes) to tell which pairing is correct, so the
    // whole event is dropped instead of guessing.
    std::vector<std::pair<std::shared_ptr<Cluster>, std::shared_ptr<Cluster>>> seed_pairs;
    for(auto& clusterFirst : trees[reference_first].getAllElements()) {
        for(auto& clusterLast : trees[reference_last].getAllElements()) {
            LOG(DEBUG) << "Looking at next reference cluster pair";

            if(std::fabs(clusterFirst->timestamp() - clusterLast->timestamp()) > time_cut_ref) {
                LOG(DEBUG) << "Reference clusters not within time cuts.";
                continue;
            }

            if(use_seed_spatial_cut_) {
                auto deltaX = clusterFirst->global().x() - clusterLast->global().x();
                auto deltaY = clusterFirst->global().y() - clusterLast->global().y();
                seedDeltaX_->Fill(deltaX);
                seedDeltaY_->Fill(deltaY);
                seedDeltaXY_->Fill(deltaX, deltaY);
                if(trees[reference_first].getAllElements().size() == 1 &&
                   trees[reference_last].getAllElements().size() == 1) {
                    seedDeltaXMult1_->Fill(deltaX);
                    seedDeltaYMult1_->Fill(deltaY);
                } else {
                    seedDeltaXMultGE2_->Fill(deltaX);
                    seedDeltaYMultGE2_->Fill(deltaY);
                }

                if(std::fabs(deltaX - seed_spatial_offset_.x()) > seed_spatial_cut_.x() ||
                   std::fabs(deltaY - seed_spatial_offset_.y()) > seed_spatial_cut_.y()) {
                    LOG(DEBUG) << "Reference clusters not within seed spatial window.";
                    continue;
                }
            }

            seed_pairs.emplace_back(clusterFirst, clusterLast);
        }
    }

    if(use_seed_spatial_cut_) {
        seedCandidateEvents_++;
        auto n_first = trees[reference_first].getAllElements().size();
        auto n_last = trees[reference_last].getAllElements().size();
        auto multiplicity = static_cast<double>(std::max(n_first, n_last));

        bool ambiguous = false;
        for(size_t i = 0; i < seed_pairs.size() && !ambiguous; ++i) {
            for(size_t j = i + 1; j < seed_pairs.size(); ++j) {
                if(seed_pairs[i].first == seed_pairs[j].first || seed_pairs[i].second == seed_pairs[j].second) {
                    ambiguous = true;
                    break;
                }
            }
        }

        // B2: distance between clusters on the same reference plane, split by this event's eventual outcome.
        auto fill_same_plane_distances = [](const std::vector<std::shared_ptr<Cluster>>& clusters, TH1F* hist) {
            for(size_t i = 0; i < clusters.size(); ++i) {
                for(size_t j = i + 1; j < clusters.size(); ++j) {
                    auto dx = clusters[i]->global().x() - clusters[j]->global().x();
                    auto dy = clusters[i]->global().y() - clusters[j]->global().y();
                    hist->Fill(std::sqrt(dx * dx + dy * dy));
                }
            }
        };

        if(seed_pairs.empty()) {
            // B1: no candidate pair passed the time+spatial window at all.
            seedEventsWindowFail_->Fill(multiplicity);
        } else if(ambiguous) {
            LOG(DEBUG) << "Multiple reference pairs share a cluster within the seed spatial window; dropping event.";
            seedAmbiguousEventsDropped_++;
            seedEventsAmbiguous_->Fill(multiplicity);

            if(n_first >= 2) {
                fill_same_plane_distances(trees[reference_first].getAllElements(),
                                          seedClusterDistanceRejected_[reference_first->getName()]);
            }
            if(n_last >= 2) {
                fill_same_plane_distances(trees[reference_last].getAllElements(),
                                          seedClusterDistanceRejected_[reference_last->getName()]);
            }

            // B3: extrapolate each dropped candidate pair to the DUT(s), to compare its position distribution
            // against the accepted-tracks map (global_intersects_) for a position-dependence check.
            for(auto& [clusterFirst, clusterLast] : seed_pairs) {
                StraightLineTrack rejectedTrack;
                rejectedTrack.addCluster(clusterFirst.get());
                rejectedTrack.addCluster(clusterLast.get());
                rejectedTrack.registerPlane(reference_first->getName(),
                                            reference_first->displacement().z(),
                                            reference_first->materialBudget(),
                                            reference_first->toLocal());
                rejectedTrack.registerPlane(reference_last->getName(),
                                            reference_last->displacement().z(),
                                            reference_last->materialBudget(),
                                            reference_last->toLocal());
                // The DUT(s) also need to be registered as planes on this track, since getIntercept() looks up the
                // requested detector's own name via getState() and throws if it was never registered.
                for(auto& dut : get_duts()) {
                    if(seedRejectedIntersects_.count(dut->getName()) == 0) {
                        continue;
                    }
                    rejectedTrack.registerPlane(
                        dut->getName(), dut->displacement().z(), dut->materialBudget(), dut->toLocal());
                }
                rejectedTrack.fit();
                for(auto& dut : get_duts()) {
                    auto intersect_hist = seedRejectedIntersects_.find(dut->getName());
                    if(intersect_hist == seedRejectedIntersects_.end()) {
                        continue;
                    }
                    auto intercept = dut->getIntercept(&rejectedTrack);
                    intersect_hist->second->Fill(intercept.X(), intercept.Y());
                }
            }

            seed_pairs.clear();
        } else {
            seedEventsAccepted_->Fill(multiplicity);
            if(n_first >= 2) {
                fill_same_plane_distances(trees[reference_first].getAllElements(),
                                          seedClusterDistanceAccepted_[reference_first->getName()]);
            }
            if(n_last >= 2) {
                fill_same_plane_distances(trees[reference_last].getAllElements(),
                                          seedClusterDistanceAccepted_[reference_last->getName()]);
            }
        }
    }

    for(auto& [clusterFirst, clusterLast] : seed_pairs) {
            // The track finding is based on a straight line. Therefore a refTrack to extrapolate to the next plane is used
            StraightLineTrack refTrack;
            refTrack.addCluster(clusterFirst.get());
            refTrack.addCluster(clusterLast.get());
            auto averageTimestamp = calculate_average_timestamp(&refTrack);
            refTrack.setTimestamp(averageTimestamp);
            refTrack.registerPlane(reference_first->getName(),
                                   reference_first->displacement().z(),
                                   reference_first->materialBudget(),
                                   reference_first->toLocal());
            refTrack.registerPlane(reference_last->getName(),
                                   reference_last->displacement().z(),
                                   reference_last->materialBudget(),
                                   reference_last->toLocal());

            // Make a new track
            auto track = Track::Factory(track_model_);
            track->addCluster(clusterFirst.get());
            track->addCluster(clusterLast.get());

            track->setTimestamp(averageTimestamp);
            if(use_volume_scatterer_) {
                track->setVolumeScatter(volume_radiation_length_);
            }
            track->setParticleMomentum(momentum_);
            track->setParticleCharge(charge_);
            track->setParticleBetaFactor(beta_);

            // Fit initial trajectory guess
            refTrack.fit();

            // Loop over each subsequent plane and look for a cluster within the timing cuts
            size_t detector_nr = 2;
            auto num_detectors = get_regular_detectors(!exclude_DUT_).size();
            // Get all detectors here to also include passive layers which might contribute to scattering
            for(auto& detector : get_detectors()) {
                if(detector->isAuxiliary() && exclude_auxiliary_) {
                    continue;
                }
                // moved auxiliary question from here to later.
                auto detectorID = detector->getName();
                LOG(TRACE) << "Registering detector " << detectorID << " at z = " << detector->displacement().z();

                // Add plane to track and trigger re-fit:
                refTrack.updatePlane(
                    detectorID, detector->displacement().z(), detector->materialBudget(), detector->toLocal());
                track->registerPlane(
                    detectorID, detector->displacement().z(), detector->materialBudget(), detector->toLocal());

                if(detector == reference_first || detector == reference_last) {
                    continue;
                }

                // Add timersignal to track this happens before the check for auxiliary as they can also provide timersignals
                // they are handled differently than clusters as they have no spatial information
                auto timer_signals = clipboard->getData<TimerSignal>(detector->getName());
                double timeCut = std::max(time_cut_ref_track, time_cuts_[detector]);
                LOG(DEBUG) << "Using timing cut of " << Units::display(timeCut, {"ns", "us", "s"});

                // Find smallest delta-t between timersignals and reference:
                auto it = std::min_element(timer_signals.begin(), timer_signals.end(), [&](const auto& a, const auto& b) {
                    return std::abs(a->timestamp() - refTrack.timestamp()) < std::abs(b->timestamp() - refTrack.timestamp());
                });

                // Check that found delta-t is below the cut:
                if(it != timer_signals.end() && std::abs((*it)->timestamp() - refTrack.timestamp()) <= timeCut) {
                    LOG(DEBUG) << "Adding timersignals from " << detector->getName() << " to track object";
                    refTrack.addTimerSignal(it->get());
                    track->addTimerSignal(it->get());
                } else {
                    LOG(DEBUG) << "No timersignals within time cut";
                }

                if(detector->isAuxiliary()) {
                    LOG(DEBUG) << "Skipping auxiliary plane for spatial tracking.";
                    continue;
                }
                if(exclude_DUT_ && detector->isDUT()) {
                    LOG(DEBUG) << "Skipping DUT plane.";
                    continue;
                }
                if(detector->isPassive()) {
                    LOG(DEBUG) << "Skipping passive plane.";
                    continue;
                }
                // processed detectors +1
                detector_nr++;

                // Determine whether a track can still be assembled given the number of current hits and the number of
                // detectors to come. Reduces computing time.
                if((refTrack.getNClusters() + (trees.size() - detector_nr + 1) + (num_detectors - min_hits_on_track_)) <
                   min_hits_on_track_) {
                    LOG(DEBUG) << "No chance to find a track - too few detectors left: " << refTrack.getNClusters() << " + "
                               << trees.size() << " - " << detector_nr << " < " << min_hits_on_track_;
                    continue;
                }
                if(trees.count(detector) == 0) {
                    LOG(TRACE) << "Skipping detector " << detector->getName() << " as it has 0 clusters.";
                    continue;
                }

                // Get all neighbors within the timing cut
                LOG(DEBUG) << "Searching for neighboring cluster on device " << detector->getName();
                LOG(DEBUG) << "- reference time is " << Units::display(refTrack.timestamp(), {"ns", "us", "s"});
                Cluster* closestCluster = nullptr;

                // Use spatial cut only as initial value (check if cluster is ellipse defined by cuts is done below):
                double closestClusterDistance = sqrt(spatial_cuts_[detector].x() * spatial_cuts_[detector].x() +
                                                     spatial_cuts_[detector].y() * spatial_cuts_[detector].y());

                auto neighbors = trees[detector].getAllElementsInTimeWindow(refTrack.timestamp(), timeCut);

                LOG(DEBUG) << "- found " << neighbors.size() << " neighbors within the correct time window on "
                           << detectorID;

                // Now look for the spatially closest cluster on the next plane
                PositionVector3D<Cartesian3D<double>> interceptPoint = detector->getLocalIntercept(&refTrack);
                double interceptX = interceptPoint.X();
                double interceptY = interceptPoint.Y();

                for(size_t ne = 0; ne < neighbors.size(); ne++) {
                    auto newCluster = neighbors[ne].get();

                    // Calculate the distance to the previous plane's cluster/intercept
                    double distanceX = interceptX - newCluster->local().x();
                    double distanceY = interceptY - newCluster->local().y();
                    double distance = sqrt(distanceX * distanceX + distanceY * distanceY);

                    // Check if newCluster lies within ellipse defined by spatial cuts around intercept,
                    // following this example:
                    // https://www.geeksforgeeks.org/check-if-a-point-is-inside-outside-or-on-the-ellipse/
                    //
                    // ellipse defined by: x^2/a^2 + y^2/b^2 = 1: on ellipse,
                    //                                       > 1: outside,
                    //                                       < 1: inside
                    // Continue if outside of ellipse:

                    double norm = (distanceX * distanceX) / (spatial_cuts_[detector].x() * spatial_cuts_[detector].x()) +
                                  (distanceY * distanceY) / (spatial_cuts_[detector].y() * spatial_cuts_[detector].y());

                    if(norm > 1) {
                        LOG(DEBUG) << detectorID << " Cluster outside the cuts. Normalized distance: " << norm;
                        continue;
                    }

                    // If this is the closest keep it for now
                    if(distance < closestClusterDistance) {
                        closestClusterDistance = distance;
                        closestCluster = newCluster;
                    }
                }

                if(closestCluster == nullptr) {
                    LOG(DEBUG) << "No cluster within spatial cut";
                    continue;
                }

                // Add the cluster to the track
                refTrack.addCluster(closestCluster);
                track->addCluster(closestCluster);
                averageTimestamp = calculate_average_timestamp(&refTrack);
                refTrack.setTimestamp(averageTimestamp);
                track->setTimestamp(averageTimestamp);

                LOG(DEBUG) << "- added cluster to track";
            }

            // check if track has required detector(s):
            auto foundRequiredDetector = [this](Track* t) {
                for(auto& requireDet : require_detectors_) {
                    if(!use_timersignal_timestamp_) {
                        if(!requireDet.empty() && !(t->hasDetector(requireDet))) {
                            LOG(DEBUG) << "No cluster from required detector " << requireDet << " on the track.";
                            return false;
                        }
                    } else {
                        if(!requireDet.empty() && !(t->hasDetectorTimerSignal((requireDet)))) {
                            LOG(DEBUG) << "No timersignals from required detector " << requireDet << " on the track.";
                            return false;
                        }
                    }
                }
                return true;
            };
            if(!foundRequiredDetector(track.get())) {
                continue;
            }

            // Now should have a track with one cluster from each plane
            if(track->getNClusters() < min_hits_on_track_) {
                LOG(DEBUG) << "Not enough clusters on the track, found " << track->getNClusters() << " but "
                           << min_hits_on_track_ << " required.";
                continue;
            }

            // Fit the track
            track->fit();

            if(reject_by_ROI_ && track->isFitted()) {
                // check if the track is within ROI for all detectors
                auto ds = get_regular_detectors(!exclude_DUT_);
                auto out_of_roi =
                    std::find_if(ds.begin(), ds.end(), [track](const auto& d) { return !d->isWithinROI(track.get()); });
                if(out_of_roi != ds.end()) {
                    LOG(DEBUG) << "Rejecting track outside of ROI of detector " << out_of_roi->get()->getName();
                    continue;
                }
            }
            // save the track
            if(track->isFitted()) {
                tracks.push_back(track);
            } else {
                LOG_N(WARNING, 100) << "Rejected a track due to failure in fitting";
                continue;
            }

            if(timestamp_from_.empty()) {
                // Improve the track timestamp by taking the average of all planes
                auto timestamp = calculate_average_timestamp(track.get());
                track->setTimestamp(timestamp);
                LOG(DEBUG) << "Using average cluster timestamp of " << Units::display(timestamp, "us")
                           << " as track timestamp.";
            } else {
                // use timestamp of required detector:
                double track_timestamp;
                if(get_detector(timestamp_from_)->isAuxiliary() || use_timersignal_timestamp_) {
                    track_timestamp = track->getTimerSignalFromDetector(timestamp_from_)->timestamp();
                } else {
                    track_timestamp = track->getClusterFromDetector(timestamp_from_)->timestamp();
                }
                LOG(DEBUG) << "Using timestamp of detector " << timestamp_from_
                           << " as track timestamp: " << Units::display(track_timestamp, "us");
                track->setTimestamp(track_timestamp);
            }
    }

    auto duplicated_hit = [this](const Track* a, const Track* b) {
        for(auto d : get_regular_detectors(!exclude_DUT_)) {
            if(a->getClusterFromDetector(d->getName()) == b->getClusterFromDetector(d->getName()) &&
               !(b->getClusterFromDetector(d->getName()) == nullptr)) {
                LOG(DEBUG) << "Duplicated hit on " << d->getName() << ": rejecting track";
                return true;
            }
        }
        return false;
    };
    // Save the tracks on the clipboard
    if(tracks.size() > 0) {

        // if requested ensure unique usage of clusters
        if(unique_cluster_usage_ && tracks.size() > 1) {
            // sort by chi2:
            LOG_ONCE(WARNING) << "Rejecting tracks with same hits";
            std::sort(tracks.begin(), tracks.end(), [](const shared_ptr<Track> a, const shared_ptr<Track> b) {
                return (a->getChi2() / static_cast<double>(a->getNdof())) <
                       (b->getChi2() / static_cast<double>(b->getNdof()));
            });
            // remove tracks with hit that is used twice
            auto track1 = tracks.begin();
            while(track1 != tracks.end()) {
                auto track2 = track1 + 1;
                while(track2 != tracks.end()) {
                    // if hit is used twice delete the track
                    if(duplicated_hit(track2->get(), track1->get())) {
                        track2 = tracks.erase(track2);
                    } else {
                        track2++;
                    }
                }
                track1++;
            }
        }
        clipboard->putData(tracks);
    }
    for(auto track : tracks) {
        // Fill track time within event (relative to event start)
        auto event = clipboard->getEvent();
        trackTime->Fill(static_cast<double>(Units::convert(track->timestamp() - event->start(), "us")));
        auto triggers = event->triggerList();
        if(!triggers.empty()) {
            trackTimeTrigger->Fill(static_cast<double>(Units::convert(track->timestamp() - triggers.begin()->second, "us")));
            trackTimeTriggerChi2->Fill(
                static_cast<double>(Units::convert(track->timestamp() - triggers.begin()->second, "us")),
                track->getChi2ndof());
        }
        for(auto const& ts : track->getTimerSignals()) {
            trackTime_v_timer_signal->Fill(static_cast<double>(Units::convert(track->timestamp() - ts->timestamp(), "us")));
        }
        trackChi2->Fill(track->getChi2());
        clustersPerTrack->Fill(static_cast<double>(track->getNClusters()));
        trackChi2ndof->Fill(track->getChi2ndof());
        tracksVsTime->Fill(track->timestamp() / 1.0e9);
        if(!(track_model_ == "gbl")) {
            double angleX = atan(track->getDirection(track->getClusters().front()->detectorID()).X());
            double angleY = atan(track->getDirection(track->getClusters().front()->detectorID()).Y());
            trackAngleX->Fill(angleX);
            trackAngleY->Fill(angleY);
            trackAngle2D_->Fill(angleX, angleY);
        }
        // Make residuals
        auto trackClusters = track->getClusters();
        for(auto& trackCluster : trackClusters) {
            string detectorID = trackCluster->detectorID();
            ROOT::Math::XYZPoint globalRes = track->getGlobalResidual(detectorID);
            ROOT::Math::XYPoint localRes = track->getLocalResidual(detectorID);

            if(!(track_model_ == "gbl") && clusterSizeVsAngleX_.count(detectorID)) {
                auto localDir = get_detector(detectorID)->toLocal() * track->getDirection(detectorID);
                double clAngleX = atan(localDir.X() / localDir.Z());
                double clAngleY = atan(localDir.Y() / localDir.Z());
                clusterSizeVsAngleX_[detectorID]->Fill(clAngleX, static_cast<double>(trackCluster->columnWidth()));
                clusterSizeVsAngleY_[detectorID]->Fill(clAngleY, static_cast<double>(trackCluster->rowWidth()));
                clusterSizeVsAngle2D_[detectorID]->Fill(clAngleX, clAngleY, static_cast<double>(trackCluster->size()));
            }

            residualsX_local[detectorID]->Fill(localRes.X());
            residualsX_global[detectorID]->Fill(globalRes.X());
            residualsX_vs_positionX_global[detectorID]->Fill(globalRes.X(), trackCluster->global().x());
            residualsX_vs_positionY_global[detectorID]->Fill(globalRes.X(), trackCluster->global().y());

            pullX_local[detectorID]->Fill(localRes.x() / track->getClusterFromDetector(detectorID)->errorX());
            pullX_global[detectorID]->Fill(globalRes.x() / track->getClusterFromDetector(detectorID)->errorX());

            pullY_local[detectorID]->Fill(localRes.Y() / track->getClusterFromDetector(detectorID)->errorY());
            pullY_global[detectorID]->Fill(globalRes.Y() / track->getClusterFromDetector(detectorID)->errorY());

            if(trackCluster->columnWidth() == 1) {
                residualsXwidth1_local[detectorID]->Fill(localRes.X());
                residualsXwidth1_global[detectorID]->Fill(globalRes.X());
            } else if(trackCluster->columnWidth() == 2) {
                residualsXwidth2_local[detectorID]->Fill(localRes.X());
                residualsXwidth2_global[detectorID]->Fill(globalRes.X());
            } else if(trackCluster->columnWidth() == 3) {
                residualsXwidth3_local[detectorID]->Fill(localRes.X());
                residualsXwidth3_global[detectorID]->Fill(globalRes.X());
            }

            residualsY_local[detectorID]->Fill(localRes.Y());
            residualsY_global[detectorID]->Fill(globalRes.Y());
            residualsY_vs_positionY_global[detectorID]->Fill(globalRes.Y(), trackCluster->global().y());
            residualsY_vs_positionX_global[detectorID]->Fill(globalRes.Y(), trackCluster->global().x());

            if(trackCluster->rowWidth() == 1) {
                residualsYwidth1_local[detectorID]->Fill(localRes.Y());
                residualsYwidth1_global[detectorID]->Fill(globalRes.Y());
            } else if(trackCluster->rowWidth() == 2) {
                residualsYwidth2_local[detectorID]->Fill(localRes.Y());
                residualsYwidth2_global[detectorID]->Fill(globalRes.Y());
            } else if(trackCluster->rowWidth() == 3) {
                residualsYwidth3_local[detectorID]->Fill(localRes.Y());
                residualsYwidth3_global[detectorID]->Fill(globalRes.Y());
            }
            residualsZ_global[detectorID]->Fill(globalRes.Z());
        }

        // Correlation of every other cluster on the track against the reference-role detector's cluster, computed
        // from the raw cluster positions/times rather than the track fit. This is filled here, after all upstream
        // module cuts and all of this module's own cuts (required detectors, min hits, ROI, fit success) have
        // already reduced `tracks` down to the accepted set, so it reflects the full chain rather than just the
        // pre-selection candidates seen by seedDeltaX_/Y_ above.
        if(reference_detector_) {
            auto refCluster = track->getClusterFromDetector(reference_detector_->getName());
            if(refCluster != nullptr) {
                for(auto& trackCluster : trackClusters) {
                    string detectorID = trackCluster->detectorID();
                    if(detectorID == reference_detector_->getName() || correlationX_ref.count(detectorID) == 0) {
                        continue;
                    }
                    correlationX_ref[detectorID]->Fill(refCluster->global().x() - trackCluster->global().x());
                    correlationY_ref[detectorID]->Fill(refCluster->global().y() - trackCluster->global().y());
                    correlationTime_ref[detectorID]->Fill(refCluster->timestamp() - trackCluster->timestamp());
                }
            }
        }

        for(auto& detector : get_regular_detectors(true)) {
            auto det = detector->getName();

            auto local = detector->getLocalIntercept(track.get());
            auto row = detector->getRow(local);
            auto col = detector->getColumn(local);
            LOG(TRACE) << "Local col/row intersect of track: " << col << "\t" << row;
            local_intersects_[det]->Fill(col, row);

            auto global = detector->getIntercept(track.get());
            global_intersects_[det]->Fill(global.X(), global.Y());

            // get detector hit point

            double z = detector->displacement().z();
            auto globalIntercept = detector->getIntercept(track.get());
            trackSideViewX->Fill(z, globalIntercept.X());
            trackSideViewY->Fill(z, globalIntercept.Y());

            if(!kinkX.count(det)) {
                LOG(WARNING) << "Skipping writing kinks due to missing init of histograms for  " << det;
                continue;
            }

            XYPoint kink = track->getKinkAt(det);
            auto error = track->getLocalStateUncertainty(det);
            kinkX.at(det)->Fill(kink.x());
            kinkY.at(det)->Fill(kink.y());
            if(track_model_ == "gbl") {
                kinkMap_.at(det)->Fill(kink.x(), kink.y());
            }
            local_resolution_x_[det]->Fill(error(0, 0));
            local_resolution_y_[det]->Fill(error(1, 1));
        }
    }
    tracksPerEvent->Fill(static_cast<double>(tracks.size()));

    if(max_tracks_ >= 0 && static_cast<int>(tracks.size()) > max_tracks_) {
        LOG(DEBUG) << "Too many tracks (" << tracks.size() << " > " << max_tracks_ << "), rejecting event";
        return StatusCode::DeadTime;
    }

    LOG(DEBUG) << "End of event";
    return StatusCode::Success;
}

void Tracking4D::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    // Coarser-binned copies of trackAngleX/Y, see the member declarations in the header for why.
    trackAngleX_rebinned = dynamic_cast<TH1F*>(trackAngleX->Clone("trackAngleX_rebinned"));
    trackAngleX_rebinned->Rebin(angle_rebin_factor_);
    trackAngleY_rebinned = dynamic_cast<TH1F*>(trackAngleY->Clone("trackAngleY_rebinned"));
    trackAngleY_rebinned->Rebin(angle_rebin_factor_);

    if(!use_seed_spatial_cut_) {
        return;
    }

    LOG(STATUS) << seedAmbiguousEventsDropped_ << " out of " << seedCandidateEvents_
                << " events dropped due to ambiguous reference pairs within the seed spatial window.";

    // Fit the multiplicity-1 (unambiguous, pure true-pair) template with a single Gaussian first, then use its
    // parameters to seed a Gaussian+constant fit on the full multiplicity>=2 candidate population (true-pair peak on
    // top of the mis-pairing pedestal).
    auto fit_components = [](TH1F* mult1, TH1F* multGE2) {
        if(mult1->GetEntries() == 0) {
            return;
        }
        mult1->Fit("gaus", "Q");
        auto* mult1_fit = mult1->GetFunction("gaus");
        if(multGE2->GetEntries() == 0 || mult1_fit == nullptr) {
            return;
        }
        TF1 combined("seedFit", "gaus(0)+pol0(3)", multGE2->GetXaxis()->GetXmin(), multGE2->GetXaxis()->GetXmax());
        combined.SetParameters(mult1_fit->GetParameter(0),
                               mult1_fit->GetParameter(1),
                               mult1_fit->GetParameter(2),
                               multGE2->Integral() / multGE2->GetNbinsX());
        multGE2->Fit(&combined, "Q");
    };
    fit_components(seedDeltaXMult1_, seedDeltaXMultGE2_);
    fit_components(seedDeltaYMult1_, seedDeltaYMultGE2_);

    // Overlay the actual configured cut window on the diagnostic histograms, so the fitted peak can be visually
    // compared against where the cut currently sits.
    auto add_window_lines = [](TH1F* hist, double center, double half_width) {
        auto* low = new TLine(center - half_width, 0, center - half_width, hist->GetMaximum());
        auto* high = new TLine(center + half_width, 0, center + half_width, hist->GetMaximum());
        low->SetLineColor(kRed);
        high->SetLineColor(kRed);
        low->SetLineStyle(2);
        high->SetLineStyle(2);
        hist->GetListOfFunctions()->Add(low);
        hist->GetListOfFunctions()->Add(high);
    };
    for(auto* hist : {seedDeltaX_, seedDeltaXMult1_, seedDeltaXMultGE2_}) {
        add_window_lines(hist, seed_spatial_offset_.x(), seed_spatial_cut_.x());
    }
    for(auto* hist : {seedDeltaY_, seedDeltaYMult1_, seedDeltaYMultGE2_}) {
        add_window_lines(hist, seed_spatial_offset_.y(), seed_spatial_cut_.y());
    }

    auto* window_box = new TBox(seed_spatial_offset_.x() - seed_spatial_cut_.x(),
                                seed_spatial_offset_.y() - seed_spatial_cut_.y(),
                                seed_spatial_offset_.x() + seed_spatial_cut_.x(),
                                seed_spatial_offset_.y() + seed_spatial_cut_.y());
    window_box->SetFillStyle(0);
    window_box->SetLineColor(kRed);
    window_box->SetLineWidth(2);
    seedDeltaXY_->GetListOfFunctions()->Add(window_box);
}
