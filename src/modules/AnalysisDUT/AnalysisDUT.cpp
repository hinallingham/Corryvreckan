/**
 * @file
 * @brief Implementation of module AnalysisDUT
 *
 * @copyright Copyright (c) 2018-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "AnalysisDUT.h"
#include <TH2D.h>
#include <iomanip>
#include <limits>
#include "CoreTailFit.hpp"
#include <TGraphErrors.h>

#include "objects/Cluster.hpp"
#include "objects/Pixel.hpp"
#include "objects/Track.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <utility>
#include <vector>

using namespace corryvreckan;

AnalysisDUT::AnalysisDUT(Configuration& config, std::shared_ptr<Detector> detector)
    : Module(config, detector), m_detector(detector) {

    config_.setDefault<double>("time_cut_frameedge", Units::get<double>(20, "ns"));
    config_.setDefault<double>("spatial_cut_sensoredge", 0.5);
    config_.setDefault<bool>("ignore_neighbors_masked", true);
    config_.setDefault<double>("chi2ndof_cut", 3.);
    config_.setDefault<bool>("use_closest_cluster", true);
    config_.setDefault<int>("n_time_bins", 20000);
    config_.setDefault<double>("time_binning", Units::get<double>(0.1, "ns"));
    config_.setDefault<bool>("correlations", false);
    config_.setDefault<int>("n_charge_bins", 1000);
    config_.setDefault<double>("charge_histo_range", 1000.0);
    config_.setDefault<int>("n_raw_bins", 1000);
    config_.setDefault<double>("raw_histo_range", 1000.0);
    config_.setDefault<ROOT::Math::XYPoint>("inpixel_bin_size", {Units::get(0.5, "um"), Units::get(0.5, "um")});
    config_.setDefault<bool>("disable_chi2_cut", false);
    config_.setDefault<int>("n_residual_bins", 4000);
    config_.setDefault<int>("inpixel_clustersize_bins", 22);
    config_.setDefault<bool>("boxfit", true);
    config_.setDefault<double>("boxfit_width", 0.);
    config_.setDefaultArray<int>("boxfit_regions", {8, 8});
    config_.setDefault<double>("boxfit_mean_window", Units::get<double>(100, "um"));
    config_.setDefault<int>("boxfit_min_region_entries", 100);
    config_.setDefault<double>("boxfit_range_min", Units::get<double>(60, "um"));
    config_.setDefault<double>("boxfit_range_max", Units::get<double>(150, "um"));
    config_.setDefault<double>("boxfit_nsigma", 4.);
    config_.setDefault<bool>("boxfit_coretail", false);
    config_.setDefault<bool>("boxfit_inpixel", false);
    config_.setDefault<int>("boxfit_inpixel_bins", 6);
    config_.setDefault<double>("boxfit_inpixel_range", Units::get<double>(150, "um"));
    config_.setDefault<double>("boxfit_coretail_range", Units::get<double>(150, "um"));
    config_.setDefaultArray<double>("boxfit_coretail_range_var", {Units::get<double>(80, "um")});
    config_.setDefaultArray<double>("boxfit_coretail_width_syst", {0.});
    config_.setDefaultArray<int>("boxfit_coretail_ntail", {0, 1});
    config_.setDefault<bool>("boxfit_coretail_free_width", true);

    time_cut_frameedge_ = config_.get<double>("time_cut_frameedge");
    spatial_cut_sensoredge_ = config_.get<double>("spatial_cut_sensoredge");
    ignore_neighbors_masked_ = config_.get<bool>("ignore_neighbors_masked");
    chi2_ndof_cut_ = config_.get<double>("chi2ndof_cut");
    use_closest_cluster_ = config_.get<bool>("use_closest_cluster");
    n_timebins_ = config_.get<int>("n_time_bins");
    time_binning_ = config_.get<double>("time_binning");
    correlations_ = config_.get<bool>("correlations");
    n_chargebins_ = config_.get<int>("n_charge_bins");
    charge_histo_range_ = config_.get<double>("charge_histo_range");
    disable_chi2_cut_ = config_.get<bool>("disable_chi2_cut");
    n_residual_bins_ = config_.get<int>("n_residual_bins");
    inpixel_clustersize_bins_ = config_.get<int>("inpixel_clustersize_bins");
    boxfit_ = config_.get<bool>("boxfit");
    {
        auto wv = config_.getArray<double>("boxfit_width");
        if(wv.empty() || wv.size() > 2) {
            throw InvalidValueError(config_, "boxfit_width", "needs one value (x and y) or two values (x, y)");
        }
        boxfit_width_ = static_cast<double>(Units::convert(wv[0], "um"));
        boxfit_width_y_ = static_cast<double>(Units::convert(wv.back(), "um"));
    }
    boxfit_coretail_ = config_.get<bool>("boxfit_coretail");
    boxfit_inpixel_ = config_.get<bool>("boxfit_inpixel");
    boxfit_inpixel_bins_ = config_.get<int>("boxfit_inpixel_bins");
    boxfit_inpixel_range_ = static_cast<double>(Units::convert(config_.get<double>("boxfit_inpixel_range"), "um"));
    boxfit_coretail_range_ = static_cast<double>(Units::convert(config_.get<double>("boxfit_coretail_range"), "um"));
    for(auto v : config_.getArray<double>("boxfit_coretail_range_var")) {
        boxfit_coretail_range_var_.push_back(static_cast<double>(Units::convert(v, "um")));
    }
    for(auto v : config_.getArray<double>("boxfit_coretail_width_syst")) {
        boxfit_coretail_width_syst_.push_back(static_cast<double>(Units::convert(v, "um")));
    }
    if(boxfit_coretail_width_syst_.empty() || boxfit_coretail_width_syst_.size() > 2) {
        throw InvalidValueError(config_, "boxfit_coretail_width_syst", "needs one value (x and y) or two values (x, y)");
    }
    boxfit_coretail_ntail_ = config_.getArray<int>("boxfit_coretail_ntail");
    for(auto n : boxfit_coretail_ntail_) {
        if(n < 0 || n > 2) {
            throw InvalidValueError(config_, "boxfit_coretail_ntail", "only 0, 1 and 2 tails are implemented");
        }
    }
    boxfit_coretail_free_width_ = config_.get<bool>("boxfit_coretail_free_width");
    for(auto v : config_.getArray<double>("boxfit_coretail_range_scan", std::vector<double>{})) {
        boxfit_coretail_range_scan_.push_back(static_cast<double>(Units::convert(v, "um")));
    }
    if(boxfit_coretail_ && (boxfit_width_ <= 0 || boxfit_width_y_ <= 0)) {
        throw InvalidValueError(config_, "boxfit_coretail", "needs a fixed box width (boxfit_width > 0 for x and y)");
    }
    boxfit_regions_ = config_.getArray<int>("boxfit_regions");
    if(boxfit_regions_.size() != 2 || boxfit_regions_[0] < 0 || boxfit_regions_[1] < 0) {
        throw InvalidValueError(config_, "boxfit_regions", "needs two non-negative numbers (columns, rows); 0 0 = no correction");
    }
    boxfit_mean_window_ = Units::convert(config_.get<double>("boxfit_mean_window"), "um");
    boxfit_min_region_entries_ = config_.get<int>("boxfit_min_region_entries");
    boxfit_range_min_ = Units::convert(config_.get<double>("boxfit_range_min"), "um");
    boxfit_range_max_ = Units::convert(config_.get<double>("boxfit_range_max"), "um");
    boxfit_nsigma_ = config_.get<double>("boxfit_nsigma");
    two_beam_ = config_.get<bool>("two_beam_dz", false);
    if(two_beam_) {
        auto l = config_.getArray<double>("two_beam_diagonal_line");
        if(l.size() != 2) {
            throw InvalidValueError(config_, "two_beam_diagonal_line", "needs two values: a [angle], b [angle/length]");
        }
        tb_diag_line_ = {l[0], l[1]};
        tb_diag_width_ = config_.get<double>("two_beam_diagonal_width", Units::get<double>(4, "mrad"));
        tb_use_mid_offset_ = config_.has("two_beam_mid_offset");
        tb_mid_offset_ = config_.get<double>("two_beam_mid_offset", 0.);
        for(const auto& b : config_.getMatrix<double>("two_beam_band_lines")) {
            if(b.size() != 3) {
                throw InvalidValueError(
                    config_, "two_beam_band_lines", "every band needs three values: A [angle], B [angle/length], H [angle]");
            }
            tb_bands_.push_back({b[0], b[1], b[2]});
        }
        tb_band_veto_ = config_.get<double>("two_beam_band_veto", Units::get<double>(4, "mrad"));
        tb_band_index_ = config_.get<size_t>("two_beam_band_index", 0);
        if(tb_band_index_ >= tb_bands_.size()) {
            throw InvalidValueError(config_, "two_beam_band_index", "larger than the number of two_beam_band_lines");
        }
        const double xref = m_detector->displacement().X();
        for(const auto& b : tb_bands_) {
            tb_band_side_.push_back((tb_diag_line_[0] + tb_diag_line_[1] * xref - (b[0] + b[1] * xref)) >= 0 ? 1.0 : -1.0);
        }
        tb_slice_ = config_.get<double>("two_beam_slice", Units::get<double>(0.5, "mm"));
        tb_x0_min_ = config_.get<double>("two_beam_x0_min", Units::get<double>(-6, "mm"));
        tb_min_tracks_ = config_.get<int>("two_beam_min_tracks", 150);
        tb_trunc_ = static_cast<double>(Units::convert(config_.get<double>("two_beam_truncation", Units::get<double>(40, "um")), "um"));
        tb_shifts_ = config_.getArray<double>("two_beam_shifts", std::vector<double>{0.});
    }
    if(config_.getArray<double>("inpixel_bin_size").size() == 2) {
        inpixelBinSize_ = config_.get<ROOT::Math::XYPoint>("inpixel_bin_size");
    } else {
        auto binsize = config_.get<double>("inpixel_bin_size");
        inpixelBinSize_ = ROOT::Math::XYPoint(binsize, binsize);
    }

    // if no separate raw histo bin settings are given, use the ones specified for the charge
    if(config_.has("n_charge_bins") && !config_.has("n_raw_bins")) {
        n_rawbins_ = n_chargebins_;
    } else {
        n_rawbins_ = config_.get<int>("n_raw_bins");
    }

    if(config_.has("charge_histo_range") && !config_.has("raw_histo_range")) {
        raw_histo_range_ = charge_histo_range_;
    } else {
        raw_histo_range_ = config_.get<double>("raw_histo_range");
    }

    if(config_.has("residual_x_range")) {
        auto arr = config_.getArray<double>("residual_x_range");
        if(arr.size() != 2 || arr[0] > arr[1]) {
            throw InvalidValueError(config_, "residual_x_range", "Must be [min, max] with min <= max");
        }
        residual_x_range_ = {arr[0], arr[1]};
    }
    if(config_.has("residual_y_range")) {
        auto arr = config_.getArray<double>("residual_y_range");
        if(arr.size() != 2 || arr[0] > arr[1]) {
            throw InvalidValueError(config_, "residual_y_range", "Must be [min, max] with min <= max");
        }
        residual_y_range_ = {arr[0], arr[1]};
    }
    residual_cut_enabled_ = residual_x_range_.has_value() || residual_y_range_.has_value();
}

void AnalysisDUT::initialize() {

    createGlobalResidualPlots();
    createLocalResidualPlots();
    if(correlations_) {
        trackCorrelationX_beforeCuts =
            new TH1F("trackCorrelationX_beforeCuts",
                     "Track residual X (tracks before cuts), all clusters;x_{track}-x_{hit} [#mum];# entries",
                     8000,
                     -1000.5,
                     999.5);
        trackCorrelationY_beforeCuts =
            new TH1F("trackCorrelationY_beforeCuts",
                     "Track residual Y (tracks before cuts), all clusters;y_{track}-y_{hit} [#mum];# entries",
                     8000,
                     -1000.5,
                     999.5);
        trackCorrelationTime_beforeCuts =
            new TH1F("trackCorrelationTime_beforeCuts",
                     "Track time residual (tracks before cuts), all clusters;time_{track}-time_{hit} [ns];# entries",
                     n_timebins_,
                     -(n_timebins_ + 1) / 2. * time_binning_,
                     (n_timebins_ - 1) / 2. * time_binning_);

        trackCorrelationX_afterCuts =
            new TH1F("trackCorrelationX_afterCuts",
                     "Track residual X (tracks after cuts), all clusters;x_{track}-x_{hit} [#mum];# entries",
                     8000,
                     -1000.5,
                     999.5);
        trackCorrelationY_afterCuts =
            new TH1F("trackCorrelationY_afterCuts",
                     "Track residual Y (tracks after cuts), all clusters;y_{track}-y_{hit} [#mum];# entries",
                     8000,
                     -1000.5,
                     999.5);
        trackCorrelationTime_afterCuts =
            new TH1F("trackCorrelationTime_afterCuts",
                     "Track time residual (tracks after cuts), all clusters;time_{track}-time_{hit} [ns];# entries",
                     n_timebins_,
                     -(n_timebins_ + 1) / 2. * time_binning_,
                     (n_timebins_ - 1) / 2. * time_binning_);
    }

    auto title = "local residual x of " + m_detector->getName() + " vs col; column; local residual x" +
                 m_detector->getName() + "[#mum]";
    resX_vs_col = new TH2F("residual_local_x_col",
                           title.c_str(),
                           m_detector->nPixels().X(),
                           -0.5,
                           m_detector->nPixels().X() - 0.5,
                           300,
                           -150,
                           150);
    title = "local residual y of " + m_detector->getName() + " vs col; column; local residual x" + m_detector->getName() +
            "[#mum]";
    resY_vs_col = new TH2F("residual_local_y_col",
                           title.c_str(),
                           m_detector->nPixels().X(),
                           -0.5,
                           m_detector->nPixels().X() - 0.5,
                           300,
                           -150,
                           150);

    title =
        "local residual x of " + m_detector->getName() + " vs row; row; local residual x" + m_detector->getName() + "[#mum]";
    resX_vs_row = new TH2F("resisdual_local_x_row",
                           title.c_str(),
                           m_detector->nPixels().Y(),
                           -0.5,
                           m_detector->nPixels().Y() - 0.5,
                           300,
                           -150,
                           150);
    title = "local residual y of " + m_detector->getName() + " vs row; row; local residual x " + m_detector->getName() +
            "[#mum]";
    resY_vs_row = new TH2F("residual_local_y_row",
                           title.c_str(),
                           m_detector->nPixels().Y(),
                           -0.5,
                           m_detector->nPixels().Y() - 0.5,
                           300,
                           -150,
                           150);

    hClusterMapAssoc = new TH2F("clusterMapAssoc",
                                "Map of associated clusters; cluster col; cluster row",
                                m_detector->nPixels().X(),
                                -0.5,
                                m_detector->nPixels().X() - 0.5,
                                m_detector->nPixels().Y(),
                                -0.5,
                                m_detector->nPixels().Y() - 0.5);
    hClusterSizeMapAssoc = new TProfile2D("clusterSizeMapAssoc",
                                          "Size map for associated clusters;cluster column;cluster row;# entries",
                                          m_detector->nPixels().X(),
                                          -0.5,
                                          m_detector->nPixels().X() - 0.5,
                                          m_detector->nPixels().Y(),
                                          -0.5,
                                          m_detector->nPixels().Y() - 0.5,
                                          0,
                                          100);
    hClusterSizeVsColAssoc = new TProfile("clusterSizeVsColAssoc",
                                          "cluster size vs. column for assoc clusters;cluster column;mean cluster size",
                                          m_detector->nPixels().X(),
                                          -0.5,
                                          m_detector->nPixels().X() - 0.5,
                                          0,
                                          100);
    hClusterSizeVsRowAssoc = new TProfile("clusterSizeVsRowAssoc",
                                          "cluster size vs. row for assoc clusters;cluster row;mean cluster size",
                                          m_detector->nPixels().Y(),
                                          -0.5,
                                          m_detector->nPixels().Y() - 0.5,
                                          0,
                                          100);
    hClusterWidthColVsRowAssoc =
        new TProfile("clusterWidthColVsRowAssoc",
                     "cluster column width vs. row for assoc clusters;cluster row;mean cluster column width",
                     m_detector->nPixels().Y(),
                     -0.5,
                     m_detector->nPixels().Y() - 0.5,
                     0,
                     100);
    hClusterWidthRowVsRowAssoc =
        new TProfile("clusterWidthRowVsRowAssoc",
                     "cluster row width vs. row for assoc clusters;cluster row;mean cluster row width",
                     m_detector->nPixels().Y(),
                     -0.5,
                     m_detector->nPixels().Y() - 0.5,
                     0,
                     100);
    hClusterChargeMapAssoc =
        new TProfile2D("clusterChargeMapAssoc",
                       "Charge map for associated clusters; cluster column; cluster row;cluster charge [a.u.]",
                       m_detector->nPixels().X(),
                       -0.5,
                       m_detector->nPixels().X() - 0.5,
                       m_detector->nPixels().Y(),
                       -0.5,
                       m_detector->nPixels().Y() - 0.5,
                       0.0,
                       charge_histo_range_);

    hClusterChargeVsColAssoc =
        new TProfile("clusterChargeVsColAssoc",
                     "cluster charge vs. column for assoc clusters;cluster column;mean cluster charge [a.u.]",
                     m_detector->nPixels().X(),
                     -0.5,
                     m_detector->nPixels().X() - 0.5,
                     0.0,
                     charge_histo_range_);
    hClusterChargeVsRowAssoc =
        new TProfile("clusterChargeVsRowAssoc",
                     "cluster charge vs. row for assoc clusters;cluster row;mean cluster charge [a.u.]",
                     m_detector->nPixels().Y(),
                     -0.5,
                     m_detector->nPixels().Y() - 0.5,
                     0.0,
                     charge_histo_range_);

    hSeedChargeVsColAssoc =
        new TProfile("seedChargeVsColAssoc",
                     "seed pixel charge vs. column for assoc clusters;cluster column;mean seed pixel charge [a.u.]",
                     m_detector->nPixels().X(),
                     -0.5,
                     m_detector->nPixels().X() - 0.5,
                     0.0,
                     charge_histo_range_);
    hSeedChargeVsRowAssoc =
        new TProfile("seedChargeVsRowAssoc",
                     "seed pixel charge vs. row for assoc clusters;cluster row;mean seed pixel charge [a.u.]",
                     m_detector->nPixels().Y(),
                     -0.5,
                     m_detector->nPixels().Y() - 0.5,
                     0.0,
                     charge_histo_range_);
    hClusterChargeVsRowAssoc_2D = new TH2F("hClusterChargeVsRowAssoc_2D",
                                           "cluster charge vs. cluster row; cluster row; cluster charge [a.u.]",
                                           m_detector->nPixels().Y(),
                                           -0.5,
                                           m_detector->nPixels().Y() - 0.5,
                                           n_chargebins_,
                                           0.0,
                                           charge_histo_range_);
    hSeedChargeVsRowAssoc_2D = new TH2F("hSeedChargeVsRowAssoc_2D",
                                        "seed charge vs. cluster row; cluster row; seed pixel charge [a.u.]",
                                        m_detector->nPixels().Y(),
                                        -0.5,
                                        m_detector->nPixels().Y() - 0.5,
                                        n_chargebins_,
                                        0.0,
                                        charge_histo_range_);

    hTrackZPosDUT = new TH1F("globalTrackZPosOnDUT",
                             "Global z-position of track on the DUT; global z of track intersection [mm]; # entries ",
                             400,
                             m_detector->displacement().z() - 10,
                             m_detector->displacement().z() + 10);
    // Per-pixel histograms
    hHitMapAssoc = new TH2F("hitMapAssoc",
                            "Hit map of pixels from associated clusters; hit column; hit row",
                            m_detector->nPixels().X(),
                            -0.5,
                            m_detector->nPixels().X() - 0.5,
                            m_detector->nPixels().Y(),
                            -0.5,
                            m_detector->nPixels().Y() - 0.5);
    if(residual_cut_enabled_) {
        hClusterMapAssoc_residualCut =
            new TH2F("clusterMapAssoc_residualCut",
                     "Map of associated clusters within residual cut; cluster col; cluster row",
                     m_detector->nPixels().X(),
                     -0.5,
                     m_detector->nPixels().X() - 0.5,
                     m_detector->nPixels().Y(),
                     -0.5,
                     m_detector->nPixels().Y() - 0.5);
        hHitMapAssoc_residualCut = new TH2F("hitMapAssoc_residualCut",
                                            "Hit map of pixels from associated clusters within residual cut; hit column; hit row",
                                            m_detector->nPixels().X(),
                                            -0.5,
                                            m_detector->nPixels().X() - 0.5,
                                            m_detector->nPixels().Y(),
                                            -0.5,
                                            m_detector->nPixels().Y() - 0.5);
    }

    hPixelRawValueAssoc = new TH1F("pixelRawValueAssoc",
                                   "Charge distribution of pixels from associated clusters;pixel raw value;# entries",
                                   n_chargebins_,
                                   0.0,
                                   raw_histo_range_);
    hPixelRawValueMapAssoc = new TProfile2D("pixelRawValueMapAssoc",
                                            "Charge map of pixels from associated clusters;pixel raw values;# entries",
                                            m_detector->nPixels().X(),
                                            -0.5,
                                            m_detector->nPixels().X() - 0.5,
                                            m_detector->nPixels().Y(),
                                            -0.5,
                                            m_detector->nPixels().Y() - 0.5,
                                            0.0,
                                            raw_histo_range_);

    associatedTracksVersusTime =
        new TH1F("associatedTracksVersusTime", "Associated tracks over time;time [s];# associated tracks", 300000, 0, 300);

    clusterChargeAssoc = new TH1F("clusterChargeAssociated",
                                  "Charge distribution of associated clusters;cluster charge [a.u.];# entries",
                                  n_chargebins_,
                                  0.0,
                                  charge_histo_range_);
    seedChargeAssoc =
        new TH1F("seedChargeAssociated",
                 "Charge distribution of seed pixels for associated clusters;seed pixel charge [a.u.];# entries",
                 n_chargebins_,
                 0.0,
                 charge_histo_range_);
    clusterSizeAssoc = new TH1F(
        "clusterSizeAssociated", "Size distribution of associated clusters;cluster size; # entries", 30, -0.5, 29.5);
    clusterSizeAssocNorm =
        new TH1F("clusterSizeAssociatedNormalized",
                 "Normalized size distribution of associated clusters;cluster size;# entries (normalized)",
                 30,
                 0,
                 30);
    clusterWidthRowAssoc = new TH1F("clusterWidthRowAssociated",
                                    "Height distribution of associated clusters (rows);cluster size row; # entries",
                                    30,
                                    -0.5,
                                    29.5);
    clusterWidthColAssoc = new TH1F("clusterWidthColAssociated",
                                    "Width distribution of associated clusters (columns);cluster size col; # entries",
                                    30,
                                    -0.5,
                                    29.5);

    // cut flow histogram
    title = m_detector->getName() + ": number of tracks discarded by different cuts;cut type;tracks";
    hCutHisto = new TH1F("hCutHisto", title.c_str(), ETrackSelection::kNSelection, 0, ETrackSelection::kNSelection);
    hCutHisto->GetXaxis()->SetBinLabel(ETrackSelection::kAllTrack + 1, "No cuts");
    hCutHisto->GetXaxis()->SetBinLabel(ETrackSelection::kHighChi2Ndf + 1, "High Chi2");
    hCutHisto->GetXaxis()->SetBinLabel(ETrackSelection::kOutsideDUT + 1, "Outside DUT area");
    hCutHisto->GetXaxis()->SetBinLabel(ETrackSelection::kOutsideROI + 1, "Outside ROI of DUT");
    hCutHisto->GetXaxis()->SetBinLabel(ETrackSelection::kCloseToMask + 1, "Close to masked pixel");
    hCutHisto->GetXaxis()->SetBinLabel(ETrackSelection::kTimeLimit + 1, "Close to frame begin/end");
    hCutHisto->GetXaxis()->SetBinLabel(ETrackSelection::kPass + 1, "Pass all cuts");
    hCutHisto->GetXaxis()->SetBinLabel(ETrackSelection::kAssociated + 1, "Associated cluster");

    // In-pixel studies:
    auto pitch_x = m_detector->getPitch().X() * 1000.; // convert mm -> um
    auto pitch_y = m_detector->getPitch().Y() * 1000.; // convert mm -> um
    auto nbins_x = static_cast<int>(std::ceil(m_detector->getPitch().X() / inpixelBinSize_.x()));
    auto nbins_y = static_cast<int>(std::ceil(m_detector->getPitch().Y() / inpixelBinSize_.y()));
    if(nbins_x > 1e4 || nbins_y > 1e4) {
        throw InvalidValueError(config_, "inpixel_bin_size", "Too many bins for in-pixel histograms.");
    }
    std::string mod_axes = "in-pixel x_{track} [#mum];in-pixel y_{track} [#mum];";

    title = "Resolution in X;" + mod_axes + "MAD(#Deltax) [#mum]";
    rmsxvsxmym = new TProfile2D(
        "rmsxvsxmym", title.c_str(), nbins_x, -pitch_x / 2., pitch_x / 2., nbins_y, -pitch_y / 2., pitch_y / 2.);

    title = "Resolution in Y;" + mod_axes + "MAD(#Deltay) [#mum]";
    rmsyvsxmym = new TProfile2D(
        "rmsyvsxmym", title.c_str(), nbins_x, -pitch_x / 2., pitch_x / 2., nbins_y, -pitch_y / 2., pitch_y / 2.);

    title = "Resolution;" + mod_axes + "MAD(#sqrt{#Deltax^{2}+#Deltay^{2}}) [#mum]";
    rmsxyvsxmym = new TProfile2D(
        "rmsxyvsxmym", title.c_str(), nbins_x, -pitch_x / 2., pitch_x / 2., nbins_y, -pitch_y / 2., pitch_y / 2.);

    title = "Mean cluster charge map;" + mod_axes + "<cluster charge> [a.u.]";
    qvsxmym = new TProfile2D("qvsxmym",
                             title.c_str(),
                             nbins_x,
                             -pitch_x / 2.,
                             pitch_x / 2.,
                             nbins_y,
                             -pitch_y / 2.,
                             pitch_y / 2.,
                             0.0,
                             charge_histo_range_);

    title = "Most probable cluster charge map, Moyal approx.;" + mod_axes + "cluster charge MPV [a.u.]";
    qMoyalvsxmym = new TProfile2D("qMoyalvsxmym",
                                  title.c_str(),
                                  nbins_x,
                                  -pitch_x / 2.,
                                  pitch_x / 2.,
                                  nbins_y,
                                  -pitch_y / 2.,
                                  pitch_y / 2.,
                                  0.0,
                                  charge_histo_range_);

    title = "Seed pixel charge map;" + mod_axes + "<seed pixel charge> [a.u.]";
    pxqvsxmym = new TProfile2D("pxqvsxmym",
                               title.c_str(),
                               nbins_x,
                               -pitch_x / 2.,
                               pitch_x / 2.,
                               nbins_y,
                               -pitch_y / 2.,
                               pitch_y / 2.,
                               0.0,
                               charge_histo_range_);

    title = "Mean cluster size map;" + mod_axes + "<pixels/cluster>";
    npxvsxmym = new TProfile2D(
        "npxvsxmym", title.c_str(), nbins_x, -pitch_x / 2., pitch_x / 2., nbins_y, -pitch_y / 2., pitch_y / 2., 0, 4.5);

    // Full cluster-size distribution per in-pixel bin. Resolution is independent from the other in-pixel
    // maps above (inpixel_clustersize_bins, default 22x22) so this stays a manageable size regardless of
    // how fine inpixel_bin_size is set. Z-axis binning matches clusterSizeAssoc (30 bins, -0.5 to 29.5) so
    // the two can be compared directly. Slice out a single bin's distribution with ProjectionZ(...).
    title = "Cluster size distribution vs in-pixel position;" + mod_axes + "cluster size";
    clusterSizeDistvsxmym = new TH3F("clusterSizeDistvsxmym",
                                     title.c_str(),
                                     inpixel_clustersize_bins_,
                                     -pitch_x / 2.,
                                     pitch_x / 2.,
                                     inpixel_clustersize_bins_,
                                     -pitch_y / 2.,
                                     pitch_y / 2.,
                                     30,
                                     -0.5,
                                     29.5);

    title = "1-pixel cluster map;" + mod_axes + "clusters";
    npx1vsxmym =
        new TH2F("npx1vsxmym", title.c_str(), nbins_x, -pitch_x / 2., pitch_x / 2., nbins_y, -pitch_y / 2., pitch_y / 2.);

    title = "2-pixel cluster map;" + mod_axes + "clusters";
    npx2vsxmym =
        new TH2F("npx2vsxmym", title.c_str(), nbins_x, -pitch_x / 2., pitch_x / 2., nbins_y, -pitch_y / 2., pitch_y / 2.);

    title = "3-pixel cluster map;" + mod_axes + "clusters";
    npx3vsxmym =
        new TH2F("npx3vsxmym", title.c_str(), nbins_x, -pitch_x / 2., pitch_x / 2., nbins_y, -pitch_y / 2., pitch_y / 2.);

    title = "4-pixel cluster map;" + mod_axes + "clusters";
    npx4vsxmym =
        new TH2F("npx4vsxmym", title.c_str(), nbins_x, -pitch_x / 2., pitch_x / 2., nbins_y, -pitch_y / 2., pitch_y / 2.);

    title = "Mean cluster charge map (1-pixel);" + mod_axes + "<cluster charge> [a.u.]";
    qvsxmym_1px = new TProfile2D("qvsxmym_1px",
                                 title.c_str(),
                                 nbins_x,
                                 -pitch_x / 2.,
                                 pitch_x / 2.,
                                 nbins_y,
                                 -pitch_y / 2.,
                                 pitch_y / 2.,
                                 0.0,
                                 charge_histo_range_);

    title = "Mean cluster charge map (2-pixel);" + mod_axes + "<cluster charge> [a.u.]";
    qvsxmym_2px = new TProfile2D("qvsxmym_2px",
                                 title.c_str(),
                                 nbins_x,
                                 -pitch_x / 2.,
                                 pitch_x / 2.,
                                 nbins_y,
                                 -pitch_y / 2.,
                                 pitch_y / 2.,
                                 0.0,
                                 charge_histo_range_);

    title = "Mean cluster charge map (3-pixel);" + mod_axes + "<cluster charge> [a.u.]";
    qvsxmym_3px = new TProfile2D("qvsxmym_3px",
                                 title.c_str(),
                                 nbins_x,
                                 -pitch_x / 2.,
                                 pitch_x / 2.,
                                 nbins_y,
                                 -pitch_y / 2.,
                                 pitch_y / 2.,
                                 0.0,
                                 charge_histo_range_);

    title = "Mean cluster charge map (4-pixel);" + mod_axes + "<cluster charge> [a.u.]";
    qvsxmym_4px = new TProfile2D("qvsxmym_4px",
                                 title.c_str(),
                                 nbins_x,
                                 -pitch_x / 2.,
                                 pitch_x / 2.,
                                 nbins_y,
                                 -pitch_y / 2.,
                                 pitch_y / 2.,
                                 0.0,
                                 charge_histo_range_);

    title = m_detector->getName() + " in-pixel cluster size map;" + mod_axes + "cluster size";
    hclusterSize_trackPos_TProfile = new TProfile2D("clusterSize_trackPos_TProfile",
                                                    title.c_str(),
                                                    nbins_x,
                                                    -pitch_x / 2.,
                                                    pitch_x / 2.,
                                                    nbins_y,
                                                    -pitch_y / 2.,
                                                    pitch_y / 2.,
                                                    -500,
                                                    500);

    title = m_detector->getName() + " in-pixel time resolution map;" + mod_axes + "#sigma time difference [ns]";
    htimeRes_trackPos_TProfile = new TH2D("timeRes_trackPos_TProfile",
                                          title.c_str(),
                                          nbins_x,
                                          -pitch_x / 2.,
                                          pitch_x / 2.,
                                          nbins_y,
                                          -pitch_y / 2.,
                                          pitch_y / 2.);

    title = m_detector->getName() + " in-pixel time difference map;" + mod_axes + "time difference: track - cluster [ns]";
    htimeDelay_trackPos_TProfile =
        new TProfile2D("timeDelay_trackPos_TProfile",
                       title.c_str(),
                       nbins_x,
                       -pitch_x / 2.,
                       pitch_x / 2.,
                       nbins_y,
                       -pitch_y / 2.,
                       pitch_y / 2.,
                       -500,
                       500,
                       "s"); // standard deviation as the error on a bin, convenient for time resolution

    // Time residual plots
    residualsTime = new TH1F("residualsTime",
                             "Time residual;time_{track}-time_{hit} [ns];# entries",
                             n_timebins_,
                             -(n_timebins_ + 1) / 2. * time_binning_,
                             (n_timebins_ - 1) / 2. * time_binning_);

    residualsTimeVsTime = new TH2F("residualsTimeVsTime",
                                   "Time residual vs. time;time [s];time_{track}-time_{hit} [ns];# entries",
                                   20000,
                                   0,
                                   200,
                                   n_timebins_,
                                   -(n_timebins_ + 1) / 2. * time_binning_,
                                   (n_timebins_ - 1) / 2. * time_binning_);
    residualsTimeVsTot =
        new TH2F("residualsTimeVsTot",
                 "Pixel charge vs. time residual;time_{track} - time_{hit} [ns];seed pixel raw value;# entries",
                 n_timebins_,
                 -(n_timebins_ + 1) / 2. * time_binning_,
                 (n_timebins_ - 1) / 2. * time_binning_,
                 n_rawbins_,
                 0.0,
                 raw_histo_range_);

    residualsTimeVsCol =
        new TH2F("residualsTimeVsCol",
                 "Seed pixel column vs. time residual;time_{track} - time_{hit} [ns];seed pixel column;# entries",
                 n_timebins_,
                 -(n_timebins_ + 1) / 2. * time_binning_,
                 (n_timebins_ - 1) / 2. * time_binning_,
                 m_detector->nPixels().X(),
                 -0.5,
                 m_detector->nPixels().X() - 0.5);

    residualsTimeVsRow = new TH2F("residualsTimeVsRow",
                                  "Seed pixel row vs. time residual;time_{track} - time_{hit} [ns];seed pixel row;# entries",
                                  n_timebins_,
                                  -(n_timebins_ + 1) / 2. * time_binning_,
                                  (n_timebins_ - 1) / 2. * time_binning_,
                                  m_detector->nPixels().Y(),
                                  -0.5,
                                  m_detector->nPixels().Y() - 0.5);

    residualsTimeVsSignal =
        new TH2F("residualsTimeVsSignal",
                 "Cluster charge vs. time residual;time_{track}-time_{hit} [ns];cluster charge [a.u.];# entries",
                 n_timebins_,
                 -(n_timebins_ + 1) / 2. * time_binning_,
                 (n_timebins_ - 1) / 2. * time_binning_,
                 n_chargebins_,
                 0.0,
                 charge_histo_range_);

    // (Un-)Associated track histograms
    hAssociatedTracksGlobalPosition =
        new TH2F("hAssociatedTracksGlobalPosition",
                 "Map of associated track positions (global);global intercept x [mm];global intercept y [mm]",
                 400,
                 -20,
                 20,
                 200,
                 -10,
                 10);
    hAssociatedTracksLocalPosition =
        new TH2F("hAssociatedTracksLocalPosition",
                 "Map of associated track positions (local);local intercept x [px];local intercept y [px]",
                 10 * m_detector->nPixels().X(),
                 -0.5,
                 m_detector->nPixels().X() - 0.5,
                 10 * m_detector->nPixels().Y(),
                 -0.5,
                 m_detector->nPixels().Y() - 0.5);
    hUnassociatedTracksLocalPosition =
        new TH2F("hUnassociatedTracksLocalPosition",
                 "Map of not associated track positions (local);local intercept x [px];local intercept y [px]",
                 10 * m_detector->nPixels().X(),
                 -0.5,
                 m_detector->nPixels().X() - 0.5,
                 10 * m_detector->nPixels().Y(),
                 -0.5,
                 m_detector->nPixels().Y() - 0.5);
    hUnassociatedTracksGlobalPosition =
        new TH2F("hUnassociatedTracksGlobalPosition",
                 "Map of not associated track positions (global); global intercept x [mm]; global intercept y [mm]",
                 200,
                 -10,
                 10,
                 200,
                 -10,
                 10);

    // Pixel time histograms
    pxTimeMinusSeedTime =
        new TH1F("pxTimeMinusSeedTime",
                 "pixel - seed pixel timestamp (all pixels w/o seed);ts_{pixel} - ts_{seed} [ns];# entries",
                 n_timebins_,
                 -(n_timebins_ + 1) / 2. * time_binning_,
                 (n_timebins_ - 1) / 2. * time_binning_);
    pxTimeMinusSeedTime_vs_pxCharge = new TH2F(
        "pxTimeMinusSeedTime_vs_pxCharge",
        "pixel - seed pixel timestamp (all pixels w/o seed);ts_{pixel} - ts_{seed} [ns]; pixel charge [a.u.];# entries",
        n_timebins_,
        -(n_timebins_ + 1) / 2. * time_binning_,
        (n_timebins_ - 1) / 2. * time_binning_,
        n_chargebins_,
        0.0,
        charge_histo_range_);
    pxTimeMinusSeedTime_vs_pxCharge_2px = new TH2F(
        "pxTimeMinusSeedTime_vs_pxCharge_2px",
        "pixel - seed pixel timestamp (all pixels w/o seed);ts_{pixel} - ts_{seed} [ns]; pixel charge [a.u.];# entries",
        n_timebins_,
        -(n_timebins_ + 1) / 2. * time_binning_,
        (n_timebins_ - 1) / 2. * time_binning_,
        n_chargebins_,
        0.0,
        charge_histo_range_);
    pxTimeMinusSeedTime_vs_pxCharge_3px = new TH2F(
        "pxTimeMinusSeedTime_vs_pxCharge_3px",
        "pixel - seed pixel timestamp (all pixels w/o seed);ts_{pixel} - ts_{seed} [ns]; pixel charge [a.u.];# entries",
        n_timebins_,
        -(n_timebins_ + 1) / 2. * time_binning_,
        (n_timebins_ - 1) / 2. * time_binning_,
        n_chargebins_,
        0.0,
        charge_histo_range_);
    pxTimeMinusSeedTime_vs_pxCharge_4px = new TH2F(
        "pxTimeMinusSeedTime_vs_pxCharge_4px",
        "pixel - seed pixel timestamp (all pixels w/o seed);ts_{pixel} - ts_{seed} [ns]; pixel charge [a.u.];# entries",
        n_timebins_,
        -(n_timebins_ + 1) / 2. * time_binning_,
        (n_timebins_ - 1) / 2. * time_binning_,
        n_chargebins_,
        0.0,
        charge_histo_range_);

    // Track to track distance
    track_trackDistance = new TH2F("track_to_track_distance",
                                   "Local track to track distance;#Delta_x [#mum]; #Delta_y [#mum]",
                                   800,
                                   -1000,
                                   1000,
                                   800,
                                   -1000,
                                   1000);
}

// Associated cluster histograms
void AnalysisDUT::fillClusterHistograms(const std::shared_ptr<Cluster>& assoc_cluster) {
    auto seed = assoc_cluster->getSeedPixel();

    auto cluster_charge = assoc_cluster->charge();
    clusterChargeAssoc->Fill(cluster_charge);
    seedChargeAssoc->Fill(seed->charge());
    hClusterChargeMapAssoc->Fill(assoc_cluster->column(), assoc_cluster->row(), cluster_charge);
    hClusterChargeVsColAssoc->Fill(assoc_cluster->column(), cluster_charge);
    hClusterChargeVsRowAssoc->Fill(assoc_cluster->row(), cluster_charge);
    hSeedChargeVsColAssoc->Fill(assoc_cluster->column(), seed->charge());
    hSeedChargeVsRowAssoc->Fill(assoc_cluster->row(), seed->charge());
    hClusterChargeVsRowAssoc_2D->Fill(assoc_cluster->row(), cluster_charge);
    hSeedChargeVsRowAssoc_2D->Fill(assoc_cluster->row(), seed->charge());

    // Fill per-pixel histograms
    for(auto& pixel : assoc_cluster->pixels()) {
        hHitMapAssoc->Fill(pixel->column(), pixel->row());
        hPixelRawValueAssoc->Fill(pixel->raw());
        hPixelRawValueMapAssoc->Fill(pixel->column(), pixel->row(), pixel->raw());
    }
}

// Geometric selection from DUT
bool AnalysisDUT::acceptTrackDUT(const std::shared_ptr<Track>& track) {
    // Check if it intercepts the DUT
    if(!m_detector->hasIntercept(track.get(), spatial_cut_sensoredge_)) {
        LOG(DEBUG) << " - track outside DUT area";
        hCutHisto->Fill(ETrackSelection::kOutsideDUT);
        num_tracks_++;
        return false;
    }

    // Check that track is within region of interest using winding number algorithm
    if(!m_detector->isWithinROI(track.get())) {
        hCutHisto->Fill(ETrackSelection::kOutsideROI);
        return false;
    }

    // Check that it doesn't go through/near a masked pixel
    if(m_detector->hitMasked(track.get(), (ignore_neighbors_masked_ ? 1.0 : 0.0))) {
        LOG(DEBUG) << " - track close to masked pixel";
        hCutHisto->Fill(ETrackSelection::kCloseToMask);
        num_tracks_++;
        return false;
    }
    return true;
}

StatusCode AnalysisDUT::run(const std::shared_ptr<Clipboard>& clipboard) {

    // Get the telescope tracks from the clipboard
    auto tracks = clipboard->getData<Track>();

    // Loop over all tracks
    for(auto& track : tracks) {
        hCutHisto->Fill(ETrackSelection::kAllTrack);

        auto globalIntercept = m_detector->getIntercept(track.get());
        auto localIntercept = m_detector->globalToLocal(globalIntercept);

        // Fill correlation plots BEFORE applying any cuts:
        if(correlations_) {
            auto clusters = clipboard->getData<Cluster>(m_detector->getName());
            for(auto& cls : clusters) {
                double xdistance_um = (globalIntercept.X() - cls->global().x()) * 1000.;
                double ydistance_um = (globalIntercept.Y() - cls->global().y()) * 1000.;
                trackCorrelationX_beforeCuts->Fill(xdistance_um);
                trackCorrelationY_beforeCuts->Fill(ydistance_um);
                trackCorrelationTime_beforeCuts->Fill(track->timestamp() - cls->timestamp());
            }
        }

        // Flags to select clusters and tracks
        bool has_associated_cluster = false;
        LOG(DEBUG) << "Looking at next track";

        // Cut on the chi2/ndof
        if(!disable_chi2_cut_ && !(track->getChi2ndof() < chi2_ndof_cut_)) {
            LOG(DEBUG) << " - track discarded due to Chi2/ndof";
            hCutHisto->Fill(ETrackSelection::kHighChi2Ndf);
            num_tracks_++;
            continue;
        }

        // Create track-to-track plot
        for(auto& track2 : tracks) {
            if((track == track2) || (!disable_chi2_cut_ && track2->getChi2ndof() > chi2_ndof_cut_)) {
                continue;
            }
            auto inter1 = m_detector->globalToLocal(m_detector->getIntercept(track.get()));
            auto inter2 = m_detector->globalToLocal(m_detector->getIntercept(track2.get()));
            track_trackDistance->Fill(1000. * (inter1.x() - inter2.x()), 1000. * (inter1.y() - inter2.y()));
        }

        // DUT geometry
        if(!acceptTrackDUT(track))
            continue;

        // Fill correlation plots after applying cuts:
        if(correlations_) {
            auto clusters = clipboard->getData<Cluster>(m_detector->getName());
            for(auto& cls : clusters) {
                double xdistance_um = (globalIntercept.X() - cls->global().x()) * 1000.;
                double ydistance_um = (globalIntercept.Y() - cls->global().y()) * 1000.;
                trackCorrelationX_afterCuts->Fill(xdistance_um);
                trackCorrelationY_afterCuts->Fill(ydistance_um);
                trackCorrelationTime_afterCuts->Fill(track->timestamp() - cls->timestamp());
            }
        }

        // Get the event:
        auto event = clipboard->getEvent();

        // Discard tracks which are very close to the frame edges
        if(fabs(track->timestamp() - event->end()) < time_cut_frameedge_) {
            // Late edge - eventEnd points to the end of the frame`
            LOG(DEBUG) << " - track close to end of readout frame: "
                       << Units::display(fabs(track->timestamp() - event->end()), {"us", "ns"}) << " at "
                       << Units::display(track->timestamp(), {"us"});
            hCutHisto->Fill(ETrackSelection::kTimeLimit);
            num_tracks_++;
            continue;
        } else if(fabs(track->timestamp() - event->start()) < time_cut_frameedge_) {
            // Early edge - eventStart points to the beginning of the frame
            LOG(DEBUG) << " - track close to start of readout frame: "
                       << Units::display(fabs(track->timestamp() - event->start()), {"us", "ns"}) << " at "
                       << Units::display(track->timestamp(), {"us"});
            hCutHisto->Fill(ETrackSelection::kTimeLimit);
            num_tracks_++;
            continue;
        }

        // Calculate in-pixel position of track in microns
        auto inpixel = m_detector->inPixel(localIntercept);
        auto xmod_um = inpixel.X() * 1000.; // convert mm -> um
        auto ymod_um = inpixel.Y() * 1000.; // convert mm -> um

        hCutHisto->Fill(ETrackSelection::kPass);
        // Loop over all associated DUT clusters:
        for(auto assoc_cluster : track->getAssociatedClusters(m_detector->getName())) {
            LOG(DEBUG) << " - Looking at next associated DUT cluster";

            // if closest cluster should be used continue if current associated cluster is not the closest one
            if(use_closest_cluster_ && track->getClosestCluster(m_detector->getName()) != assoc_cluster) {
                continue;
            }
            has_associated_cluster = true;
            hCutHisto->Fill(ETrackSelection::kAssociated);

            htimeDelay_trackPos_TProfile->Fill(xmod_um, ymod_um, (track->timestamp() - assoc_cluster->timestamp()));
            hclusterSize_trackPos_TProfile->Fill(xmod_um, ymod_um, static_cast<double>(assoc_cluster->size()));

            hTrackZPosDUT->Fill(track->getState(m_detector->getName()).z());

            // Cluster and Charge Plots
            fillClusterHistograms(std::make_shared<Cluster>(*assoc_cluster));
            auto cluster_charge = assoc_cluster->charge();

            clusterSizeAssoc->Fill(static_cast<double>(assoc_cluster->size()));
            clusterSizeAssocNorm->Fill(static_cast<double>(assoc_cluster->size()));
            clusterWidthRowAssoc->Fill(static_cast<double>(assoc_cluster->rowWidth()));
            clusterWidthColAssoc->Fill(static_cast<double>(assoc_cluster->columnWidth()));

            hClusterMapAssoc->Fill(assoc_cluster->column(), assoc_cluster->row());
            hClusterSizeMapAssoc->Fill(
                assoc_cluster->column(), assoc_cluster->row(), static_cast<double>(assoc_cluster->size()));
            hClusterSizeVsColAssoc->Fill(assoc_cluster->column(), static_cast<double>(assoc_cluster->size()));
            hClusterSizeVsRowAssoc->Fill(assoc_cluster->row(), static_cast<double>(assoc_cluster->size()));
            hClusterWidthColVsRowAssoc->Fill(assoc_cluster->row(), static_cast<double>(assoc_cluster->columnWidth()));
            hClusterWidthRowVsRowAssoc->Fill(assoc_cluster->row(), static_cast<double>(assoc_cluster->rowWidth()));

            associatedTracksVersusTime->Fill(track->timestamp() / 1e9); // convert ns -> s

            // Check distance between track and cluster in local coordinates
            auto intercept = m_detector->getLocalIntercept(track.get());
            double local_x_distance = intercept.X() - assoc_cluster->local().x();
            double local_y_distance = intercept.Y() - assoc_cluster->local().y();
            double local_x_distance_um = local_x_distance * 1000.;
            double local_y_distance_um = local_y_distance * 1000.;

            double local_x_absdistance = fabs(local_x_distance);
            double local_y_absdistance = fabs(local_y_distance);
            double time_distance = track->timestamp() - assoc_cluster->timestamp();
            double local_pos_diff =
                sqrt(local_x_absdistance * local_x_absdistance + local_y_absdistance * local_y_absdistance);
            double local_pos_diff_um = local_pos_diff * 1000.;

            if(residual_cut_enabled_) {
                bool in_residual_range = true;
                if(residual_x_range_) {
                    in_residual_range &= (local_x_distance >= residual_x_range_->first &&
                                          local_x_distance <= residual_x_range_->second);
                }
                if(residual_y_range_) {
                    in_residual_range &= (local_y_distance >= residual_y_range_->first &&
                                          local_y_distance <= residual_y_range_->second);
                }
                if(in_residual_range) {
                    hClusterMapAssoc_residualCut->Fill(assoc_cluster->column(), assoc_cluster->row());
                    for(auto& pixel : assoc_cluster->pixels()) {
                        hHitMapAssoc_residualCut->Fill(pixel->column(), pixel->row());
                    }
                }
            }

            resX_vs_col->Fill(assoc_cluster->column(), local_x_distance_um);
            resY_vs_col->Fill(assoc_cluster->column(), local_y_distance_um);
            resX_vs_row->Fill(assoc_cluster->row(), local_x_distance_um);
            resY_vs_row->Fill(assoc_cluster->row(), local_y_distance_um);

            profile_dY_X_local->Fill(assoc_cluster->column(), local_y_distance_um, 1);
            profile_dY_Y_local->Fill(assoc_cluster->row(), local_y_distance_um, 1);
            profile_dX_X_local->Fill(assoc_cluster->column(), local_x_distance_um, 1);
            profile_dX_Y_local->Fill(assoc_cluster->row(), local_x_distance_um, 1);

            // Cluster charge normalized to path length in sensor:
            double norm = 1; // FIXME fabs(cos( turn*wt )) * fabs(cos( tilt*wt ));
            // FIXME: what does this mean? To my understanding we have the correct charge here already...
            auto normalized_charge = cluster_charge * norm;

            // clusterChargeAssoc->Fill(normalized_charge);

            // Residuals
            residualsX_local->Fill(local_x_distance_um);
            residualsY_local->Fill(local_y_distance_um);
            residualsPos_local->Fill(local_pos_diff_um);
            residualsPosVsresidualsTime_local->Fill(time_distance, local_pos_diff_um);
            residualsRVsTime_local->Fill(
                track->timestamp(), std::sqrt(local_y_distance * local_y_distance + local_x_distance * local_x_distance));
            residualsXVsTime_local->Fill(track->timestamp(), local_x_distance);
            residualsYVsTime_local->Fill(track->timestamp(), local_y_distance);

            // fill resolution depending on cluster size (max 4, everything higher in last plot)
            (assoc_cluster->columnWidth() < residualsXclusterColLocal.size())
                ? residualsXclusterColLocal.at(assoc_cluster->columnWidth() - 1)->Fill(local_x_distance_um)
                : residualsXclusterColLocal.back()->Fill(local_x_distance_um);
            (assoc_cluster->rowWidth() < residualsYclusterRowLocal.size())
                ? residualsYclusterRowLocal.at(assoc_cluster->rowWidth() - 1)->Fill(local_y_distance_um)
                : residualsYclusterRowLocal.back()->Fill(local_y_distance_um);

            // Global residuals

            ROOT::Math::XYZPoint global_lintercept = m_detector->getIntercept(track.get());
            double global_x_distance = global_lintercept.X() - assoc_cluster->global().x();
            double global_y_distance = global_lintercept.Y() - assoc_cluster->global().y();
            double global_x_distance_um = global_x_distance * 1000.;
            double global_y_distance_um = global_y_distance * 1000.;
            double global_x_absdistance = fabs(global_x_distance);
            double global_y_absdistance = fabs(global_y_distance);
            double global_pos_diff =
                sqrt(global_x_absdistance * global_x_absdistance + global_y_absdistance * global_y_absdistance);
            double global_pos_diff_um = global_pos_diff * 1000.;

            residualsX_global->Fill(global_x_distance_um);
            residualsY_global->Fill(global_y_distance_um);

            if(boxfit_) {
                // earliest ("fastest") pixel of the cluster; getEarliestPixel() keeps the first one on a tie
                const Pixel* fast = assoc_cluster->getEarliestPixel();
                bool tie = false;
                for(const auto* px : assoc_cluster->pixels()) {
                    if(px != fast && px->timestamp() == fast->timestamp()) {
                        tie = true;
                        break;
                    }
                }
                auto fast_global = m_detector->localToGlobal(m_detector->getLocalPosition(fast->column(), fast->row()));
                BoxFitEntry be{};
                be.rx_fast = static_cast<float>((global_lintercept.X() - fast_global.X()) * 1000.);
                be.ry_fast = static_cast<float>((global_lintercept.Y() - fast_global.Y()) * 1000.);
                be.rx_centre = static_cast<float>(global_x_distance_um);
                be.ry_centre = static_cast<float>(global_y_distance_um);
                be.col = fast->column();
                be.row = fast->row();
                be.size = static_cast<int>(assoc_cluster->size());
                be.tie = tie;
                boxfit_entries_.push_back(be);
            }
            if(two_beam_) {
                const auto cg = assoc_cluster->global();
                const auto ti = track->getIntercept(cg.z());
                const auto td = track->getDirection(cg.z());
                const double thx = td.X() / td.Z();
                TwoBeamEntry te{};
                te.x0 = ti.X();
                te.th = thx * 1e3;
                te.r = (cg.x() - ti.X()) * 1e3;
                const double dD = thx - (tb_diag_line_[0] + tb_diag_line_[1] * te.x0);
                bool diag = std::fabs(dD) < tb_diag_width_;
                if(tb_use_mid_offset_) {
                    for(size_t q = 0; q < tb_bands_.size(); q++) {
                        diag &= (tb_band_side_[q] * (thx - (tb_bands_[q][0] + tb_bands_[q][1] * te.x0)) > tb_mid_offset_);
                    }
                }
                const auto& bb = tb_bands_[tb_band_index_];
                const bool band = std::fabs(dD) > tb_band_veto_ && std::fabs(thx - (bb[0] + bb[1] * te.x0)) < bb[2];
                te.comp = diag ? 1 : (band ? 2 : 0);
                twobeam_entries_.push_back(te);
            }
            if(boxfit_ && boxfit_inpixel_) {
                auto lint = m_detector->getLocalIntercept(track.get());
                auto ipx = m_detector->inPixel(lint);
                InPixelEntry ie{};
                ie.rx = static_cast<float>((lint.X() - assoc_cluster->local().x()) * 1000.);
                ie.ry = static_cast<float>((lint.Y() - assoc_cluster->local().y()) * 1000.);
                ie.u = static_cast<float>(ipx.X() * 1000.);
                ie.v = static_cast<float>(ipx.Y() * 1000.);
                ie.col = static_cast<int>(std::lround(assoc_cluster->column()));
                ie.row = static_cast<int>(std::lround(assoc_cluster->row()));
                ie.wcol = static_cast<int>(assoc_cluster->columnWidth());
                ie.wrow = static_cast<int>(assoc_cluster->rowWidth());
                inpixel_entries_.push_back(ie);
            }
            residualsPos_global->Fill(global_pos_diff_um);
            residualsPosVsresidualsTime_global->Fill(time_distance, global_pos_diff_um);

            (assoc_cluster->columnWidth() < residualsXclusterColGlobal.size())
                ? residualsXclusterColGlobal.at(assoc_cluster->columnWidth() - 1)->Fill(global_x_distance_um)
                : residualsXclusterColGlobal.back()->Fill(global_x_distance_um);
            (assoc_cluster->rowWidth() < residualsYclusterRowGlobal.size())
                ? residualsYclusterRowGlobal.at(assoc_cluster->rowWidth() - 1)->Fill(global_y_distance_um)
                : residualsYclusterRowGlobal.back()->Fill(global_y_distance_um);

            (assoc_cluster->columnWidth() < residualsYclusterColGlobal.size())
                ? residualsYclusterColGlobal.at(assoc_cluster->columnWidth() - 1)->Fill(global_y_distance_um)
                : residualsYclusterColGlobal.back()->Fill(global_y_distance_um);
            (assoc_cluster->rowWidth() < residualsXclusterRowGlobal.size())
                ? residualsXclusterRowGlobal.at(assoc_cluster->rowWidth() - 1)->Fill(global_x_distance_um)
                : residualsXclusterRowGlobal.back()->Fill(global_x_distance_um);

            // residual MAD x, y, combined (sqrt(x*x + y*y))- this we also need as global and local? tricky
            rmsxvsxmym->Fill(xmod_um, ymod_um, local_x_absdistance);
            rmsyvsxmym->Fill(xmod_um, ymod_um, local_y_absdistance);
            rmsxyvsxmym->Fill(
                xmod_um, ymod_um, fabs(sqrt(local_x_distance * local_x_distance + local_y_distance * local_y_distance)));

            // Time residuals
            residualsTime->Fill(time_distance);
            residualsTimeVsTime->Fill(track->timestamp() / 1e9, time_distance); // convert ns -> s
            residualsTimeVsTot->Fill(time_distance, assoc_cluster->getSeedPixel()->raw());
            residualsTimeVsCol->Fill(time_distance, assoc_cluster->getSeedPixel()->column());
            residualsTimeVsRow->Fill(time_distance, assoc_cluster->getSeedPixel()->row());
            residualsTimeVsSignal->Fill(time_distance, cluster_charge);

            // Fill in-pixel plots: (all as function of track position within pixel cell)
            qvsxmym->Fill(xmod_um, ymod_um, cluster_charge); // cluster charge profile

            // FIXME: Moyal distribution (https://reference.wolfram.com/language/ref/MoyalDistribution.html) of the cluster
            // charge
            qMoyalvsxmym->Fill(xmod_um, ymod_um, exp(-normalized_charge / 3.5)); // norm. cluster charge profile

            // mean charge of cluster seed
            pxqvsxmym->Fill(xmod_um, ymod_um, assoc_cluster->getSeedPixel()->charge());

            if(assoc_cluster->size() > 1) {
                for(auto& px : assoc_cluster->pixels()) {
                    if(px == assoc_cluster->getSeedPixel()) {
                        continue; // don't fill this histogram for seed pixel!
                    }
                    pxTimeMinusSeedTime->Fill(static_cast<double>(
                        Units::convert(px->timestamp() - assoc_cluster->getSeedPixel()->timestamp(), "ns")));
                    pxTimeMinusSeedTime_vs_pxCharge->Fill(
                        static_cast<double>(
                            Units::convert(px->timestamp() - assoc_cluster->getSeedPixel()->timestamp(), "ns")),
                        px->charge());

                    if(assoc_cluster->size() == 2) {
                        pxTimeMinusSeedTime_vs_pxCharge_2px->Fill(
                            static_cast<double>(
                                Units::convert(px->timestamp() - assoc_cluster->getSeedPixel()->timestamp(), "ns")),
                            px->charge());
                    } else if(assoc_cluster->size() == 3) {
                        pxTimeMinusSeedTime_vs_pxCharge_3px->Fill(
                            static_cast<double>(
                                Units::convert(px->timestamp() - assoc_cluster->getSeedPixel()->timestamp(), "ns")),
                            px->charge());
                    } else if(assoc_cluster->size() == 4) {
                        pxTimeMinusSeedTime_vs_pxCharge_4px->Fill(
                            static_cast<double>(
                                Units::convert(px->timestamp() - assoc_cluster->getSeedPixel()->timestamp(), "ns")),
                            px->charge());
                    }
                }
            }

            // mean cluster size
            npxvsxmym->Fill(xmod_um, ymod_um, static_cast<double>(assoc_cluster->size()));
            // full cluster-size distribution per in-pixel bin
            clusterSizeDistvsxmym->Fill(xmod_um, ymod_um, static_cast<double>(assoc_cluster->size()));
            if(assoc_cluster->size() == 1) {
                npx1vsxmym->Fill(xmod_um, ymod_um);
                qvsxmym_1px->Fill(xmod_um, ymod_um, cluster_charge);
            }
            if(assoc_cluster->size() == 2) {
                npx2vsxmym->Fill(xmod_um, ymod_um);
                qvsxmym_2px->Fill(xmod_um, ymod_um, cluster_charge);
            }
            if(assoc_cluster->size() == 3) {
                npx3vsxmym->Fill(xmod_um, ymod_um);
                qvsxmym_3px->Fill(xmod_um, ymod_um, cluster_charge);
            }
            if(assoc_cluster->size() == 4) {
                npx4vsxmym->Fill(xmod_um, ymod_um);
                qvsxmym_4px->Fill(xmod_um, ymod_um, cluster_charge);
            }

            hAssociatedTracksGlobalPosition->Fill(globalIntercept.X(), globalIntercept.Y());
            hAssociatedTracksLocalPosition->Fill(m_detector->getColumn(localIntercept), m_detector->getRow(localIntercept));
        }
        if(!has_associated_cluster) {
            hUnassociatedTracksLocalPosition->Fill(m_detector->getColumn(localIntercept),
                                                   m_detector->getRow(localIntercept));
            hUnassociatedTracksGlobalPosition->Fill(globalIntercept.X(), globalIntercept.Y());
        }
        num_tracks_++;
    }
    // Return value telling analysis to keep running
    return StatusCode::Success;
}

void AnalysisDUT::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    clusterSizeAssocNorm->Scale(1 / clusterSizeAssoc->Integral());
    // do the timing profile:
    for(auto x = 0; x < htimeDelay_trackPos_TProfile->GetNbinsX(); ++x) {
        for(auto y = 0; y < htimeDelay_trackPos_TProfile->GetNbinsY(); ++y) {
            htimeRes_trackPos_TProfile->SetBinContent(x, y, htimeDelay_trackPos_TProfile->GetBinError(x, y));
            // LOG(STATUS) << x <<'\t' << y << "\t" << htimeDelay_trackPos_TProfile->GetBinError(x,y);
        }
    }
    htimeDelay_trackPos_TProfile->Write();
    htimeRes_trackPos_TProfile->Write();

    foldClusterSizeDistBySymmetry();
    if(boxfit_) {
        boxFitFinalize();
    }
    if(two_beam_) {
        twoBeamFinalize();
    }
}

void AnalysisDUT::twoBeamFinalize() {
    TDirectory* directory = getROOTDirectory();
    TDirectory* d = directory->mkdir("two_beam");
    d->cd();
    // truncated mean: start at the median, iterate mean inside +- tb_trunc_ until it moves by < 1e-3 um (max 10 times)
    auto tmean = [&](std::vector<double> r, double& err) {
        err = 0;
        if(r.empty()) {
            return 0.;
        }
        std::sort(r.begin(), r.end());
        const size_t n = r.size();
        double m = (n % 2 == 1) ? r[n / 2] : 0.5 * (r[n / 2 - 1] + r[n / 2]);
        auto inside = [&](double c, double& mean, double& sd) {
            double s0 = 0, s1 = 0;
            for(auto x : r) {
                if(std::fabs(x - c) < tb_trunc_) {
                    s0 += 1;
                    s1 += x;
                }
            }
            mean = s0 > 0 ? s1 / s0 : c;
            double s2 = 0;
            for(auto x : r) {
                if(std::fabs(x - c) < tb_trunc_) {
                    s2 += (x - mean) * (x - mean);
                }
            }
            sd = s0 > 0 ? std::sqrt(s2 / s0) : 0.;
            return s0;
        };
        double mean = m, sd = 0;
        for(int it = 0; it < 10; it++) {
            inside(m, mean, sd);
            if(std::fabs(mean - m) < 1e-3) {
                break;
            }
            m = mean;
        }
        const double s0 = inside(m, mean, sd);
        err = s0 > 0 ? sd / std::sqrt(s0) : 0.;
        return mean;
    };
    double xmin = std::numeric_limits<double>::max(), xmax = -xmin;
    double nd = 0, nb = 0;
    for(const auto& e : twobeam_entries_) {
        xmin = std::min(xmin, e.x0);
        xmax = std::max(xmax, e.x0);
        nd += (e.comp == 1);
        nb += (e.comp == 2);
    }
    // per-track tree (cross-checks)
    auto* et = new TTree("entries", "associated tracks: x0 [mm], theta_x [mrad], x residual cluster - track at the cluster z "
                                    "[um], component (1 diagonal, 2 band, 0 neither)");
    double e_x0 = 0, e_th = 0, e_r = 0;
    int e_c = 0;
    et->Branch("x0", &e_x0);
    et->Branch("theta_x", &e_th);
    et->Branch("r", &e_r);
    et->Branch("comp", &e_c);
    auto* h2 = new TH2D("thx_vs_x0", "associated tracks;x0 at the DUT [mm];#theta_{x} [mrad]", 400, -10, 10, 400, -20, 20);
    for(const auto& e : twobeam_entries_) {
        e_x0 = e.x0;
        e_th = e.th;
        e_r = e.r;
        e_c = e.comp;
        et->Fill();
        h2->Fill(e.x0, e.th);
    }
    et->Write();
    h2->Write();
    if(twobeam_entries_.empty()) {
        directory->cd();
        return;
    }
    // slices: numpy.arange(floor(min), ceil(max) + slice, slice)
    const double lo0 = std::floor(xmin), hi0 = std::ceil(xmax) + tb_slice_;
    const auto ne = static_cast<size_t>(std::ceil((hi0 - lo0) / tb_slice_));
    std::vector<double> edges(ne);
    for(size_t k = 0; k < ne; k++) {
        edges[k] = lo0 + static_cast<double>(k) * tb_slice_;
    }
    auto* st = new TTree("slices", "per shift and x0 slice: tracks, truncated mean residual +- error and mean theta_x of the "
                                   "diagonal (d) and band (b) components, dz = (rd - rb) / (td - tb) [mm] +- error, used");
    auto* rt = new TTree("results", "per shift: DUT z assumed = z of the DUT cluster + shift [mm], dz = z_true - z_assumed "
                                    "(weighted mean of the slices with x0 >= two_beam_x0_min) [mm], chi2, ndf, dz without slicing");
    double s_shift = 0, s_x0 = 0, s_rd = 0, s_erd = 0, s_rb = 0, s_erb = 0, s_td = 0, s_tb = 0, s_dz = 0, s_edz = 0;
    int s_nd = 0, s_nb = 0, s_used = 0;
    st->Branch("shift", &s_shift);
    st->Branch("x0", &s_x0);
    st->Branch("nd", &s_nd);
    st->Branch("nb", &s_nb);
    st->Branch("rd", &s_rd);
    st->Branch("erd", &s_erd);
    st->Branch("rb", &s_rb);
    st->Branch("erb", &s_erb);
    st->Branch("td", &s_td);
    st->Branch("tb", &s_tb);
    st->Branch("dz", &s_dz);
    st->Branch("edz", &s_edz);
    st->Branch("used", &s_used);
    double q_shift = 0, q_dz = 0, q_edz = 0, q_chi2 = 0, q_glob = 0, q_dth = 0, q_nd = nd, q_nb = nb;
    int q_ndf = 0;
    rt->Branch("shift", &q_shift);
    rt->Branch("dz", &q_dz);
    rt->Branch("dz_err", &q_edz);
    rt->Branch("chi2", &q_chi2);
    rt->Branch("ndf", &q_ndf);
    rt->Branch("dz_no_slicing", &q_glob);
    rt->Branch("dtheta_mean", &q_dth);
    rt->Branch("n_diag", &q_nd);
    rt->Branch("n_band", &q_nb);
    auto* g = new TGraphErrors();
    g->SetName("dz_vs_x0");
    g->SetTitle("DUT z offset per x0 slice (first shift);x0 at the DUT [mm];dz = z_{true} - z_{used} [mm]");
    std::ostringstream lg;
    lg << "two-beam DUT z: " << nd << " diagonal, " << nb << " band tracks;";
    for(size_t is = 0; is < tb_shifts_.size(); is++) {
        const double sh = tb_shifts_[is];
        auto res = [&](const TwoBeamEntry& e) { return e.r - e.th * sh; }; // um: theta [mrad] * shift [mm]
        double sw = 0, swd = 0, nsl = 0, sdth = 0, nall = 0;
        std::vector<std::array<double, 2>> used;
        for(size_t k = 0; k + 1 < edges.size(); k++) {
            std::vector<double> rd, rb;
            double td = 0, tb = 0;
            for(const auto& e : twobeam_entries_) {
                if(e.x0 >= edges[k] && e.x0 < edges[k + 1]) {
                    if(e.comp == 1) {
                        rd.push_back(res(e));
                        td += e.th;
                    } else if(e.comp == 2) {
                        rb.push_back(res(e));
                        tb += e.th;
                    }
                }
            }
            if(static_cast<int>(rd.size()) < tb_min_tracks_ || static_cast<int>(rb.size()) < tb_min_tracks_) {
                continue;
            }
            td /= static_cast<double>(rd.size());
            tb /= static_cast<double>(rb.size());
            s_shift = sh;
            s_x0 = 0.5 * (edges[k] + edges[k + 1]);
            s_nd = static_cast<int>(rd.size());
            s_nb = static_cast<int>(rb.size());
            s_rd = tmean(rd, s_erd);
            s_rb = tmean(rb, s_erb);
            s_td = td;
            s_tb = tb;
            s_dz = (s_rd - s_rb) / (td - tb);
            s_edz = std::hypot(s_erd, s_erb) / std::fabs(td - tb);
            s_used = (s_x0 - tb_slice_ / 2 >= tb_x0_min_) ? 1 : 0;
            st->Fill();
            sdth += td - tb;
            nall += 1;
            if(s_used) {
                sw += 1. / (s_edz * s_edz);
                swd += s_dz / (s_edz * s_edz);
                used.push_back({s_dz, s_edz});
                nsl += 1;
            }
            if(is == 0) {
                const int ip = g->GetN();
                g->SetPoint(ip, s_x0, s_dz);
                g->SetPointError(ip, tb_slice_ / 2, s_edz);
            }
        }
        q_shift = sh;
        q_dz = sw > 0 ? swd / sw : 0.;
        q_edz = sw > 0 ? 1. / std::sqrt(sw) : 0.;
        q_chi2 = 0;
        for(const auto& u : used) {
            q_chi2 += (u[0] - q_dz) * (u[0] - q_dz) / (u[1] * u[1]);
        }
        q_ndf = static_cast<int>(nsl) - 1;
        q_dth = nall > 0 ? sdth / nall : 0.;
        std::vector<double> rd, rb;
        double td = 0, tb = 0;
        for(const auto& e : twobeam_entries_) {
            if(e.comp == 1) {
                rd.push_back(res(e));
                td += e.th;
            } else if(e.comp == 2) {
                rb.push_back(res(e));
                tb += e.th;
            }
        }
        double e1 = 0, e2 = 0;
        q_glob = (rd.empty() || rb.empty())
                     ? 0.
                     : (tmean(rd, e1) - tmean(rb, e2)) / (td / static_cast<double>(rd.size()) - tb / static_cast<double>(rb.size()));
        rt->Fill();
        lg << "  shift " << sh << " mm: dz = " << std::fixed << std::setprecision(3) << q_dz << " +- " << q_edz << " mm (chi2 "
           << std::setprecision(1) << q_chi2 << "/" << q_ndf << ", no slicing " << std::setprecision(3) << q_glob << ")";
    }
    st->Write();
    rt->Write();
    g->Write();
    LOG(STATUS) << lg.str();
    directory->cd();
}

void AnalysisDUT::foldClusterSizeDistBySymmetry() {
    auto pitch_x_mm = m_detector->getPitch().X();
    auto pitch_y_mm = m_detector->getPitch().Y();
    if(pitch_x_mm <= 0. || pitch_y_mm <= 0.) {
        return;
    }

    // The diagonal reflections of the D4 symmetry group only make physical sense for square
    // pixels -- for a rectangular pixel, "rotating 45 degrees" does not map the sensor onto
    // itself, so folding across the diagonals would merge physically different situations.
    double rel_diff = std::fabs(pitch_x_mm - pitch_y_mm) / std::max(pitch_x_mm, pitch_y_mm);
    if(rel_diff > 0.001) {
        LOG(WARNING) << "Skipping in-pixel cluster-size symmetry folding for " << m_detector->getName()
                     << ": pixel pitch is not square (pitch_x=" << Units::display(pitch_x_mm, "um")
                     << ", pitch_y=" << Units::display(pitch_y_mm, "um")
                     << ") -- the 8-fold diagonal symmetry only applies to square pixels.";
        return;
    }

    const int nbins_x = clusterSizeDistvsxmym->GetNbinsX();
    const int nbins_y = clusterSizeDistvsxmym->GetNbinsY();
    const int nbins_z = clusterSizeDistvsxmym->GetNbinsZ();
    auto* xaxis = clusterSizeDistvsxmym->GetXaxis();
    auto* yaxis = clusterSizeDistvsxmym->GetYaxis();
    auto* zaxis = clusterSizeDistvsxmym->GetZaxis();

    TDirectory* directory = getROOTDirectory();
    TDirectory* fold_dir = directory->mkdir("clusterSizeDistFolded");
    if(fold_dir == nullptr) {
        throw RuntimeError("Cannot create clusterSizeDistFolded directory for module " + this->getUniqueName());
    }
    fold_dir->cd();

    // Flat (ix,iy) -> linear index helper, and its inverse.
    auto binIndex = [nbins_x](int ix, int iy) { return (iy - 1) * nbins_x + (ix - 1); };
    // FindBin(x) lands in the overflow bin whenever x sits exactly on the axis's outer edge
    // (which happens right at the pixel edge/corner for some of the 8 symmetry images below) --
    // clamp back into the valid range instead.
    auto clampBin = [](int bin, int n) { return std::min(std::max(bin, 1), n); };

    // Cache every bin's cluster-size distribution up front so orbits can be summed by simple
    // vector lookups instead of repeated 3D GetBinContent() index arithmetic.
    std::vector<std::vector<double>> content(static_cast<size_t>(nbins_x) * static_cast<size_t>(nbins_y));
    for(int ix = 1; ix <= nbins_x; ++ix) {
        for(int iy = 1; iy <= nbins_y; ++iy) {
            std::vector<double> z(static_cast<size_t>(nbins_z), 0.0);
            for(int iz = 1; iz <= nbins_z; ++iz) {
                z[static_cast<size_t>(iz - 1)] = clusterSizeDistvsxmym->GetBinContent(ix, iy, iz);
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

            // The 8 elements of the square's symmetry group (D4), applied to this bin's center:
            // identity, the 3 non-trivial rotations, and the 4 reflections (across the two
            // midlines and the two diagonals). Degenerate images (e.g. a bin on a diagonal, where
            // swapping x and y returns the same point) collapse the orbit from 8 down to 4.
            const std::vector<std::pair<double, double>> images = {
                {x, y}, {-x, y}, {x, -y}, {-x, -y}, {y, x}, {-y, x}, {y, -x}, {-y, -x}};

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

            // SetBinContent() does not touch fEntries (that counter is only ever updated by
            // Fill()), so the stats box would otherwise show a meaningless entry count -- set it
            // explicitly to the real total so it matches the drawn distribution.
            double total_entries = 0.0;
            for(double v : summed) {
                total_entries += v;
            }

            for(int idx : orbit) {
                int jx = idx % nbins_x + 1;
                int jy = idx / nbins_x + 1;
                auto* h = new TH1F(Form("clusterSizeDist_ix%02d_iy%02d", jx, jy),
                                   "Symmetry-folded cluster size distribution (D4-equivalent in-pixel bins "
                                   "merged);cluster size;# entries (folded)",
                                   nbins_z,
                                   zaxis->GetXmin(),
                                   zaxis->GetXmax());
                for(int iz = 1; iz <= nbins_z; ++iz) {
                    h->SetBinContent(iz, summed[static_cast<size_t>(iz - 1)]);
                }
                h->SetEntries(total_entries);
                written[static_cast<size_t>(idx)] = true;
            }
        }
    }

    directory->cd();
}

void AnalysisDUT::createGlobalResidualPlots() {
    TDirectory* directory = getROOTDirectory();
    TDirectory* local_directory = directory->mkdir("global_residuals");
    if(local_directory == nullptr) {
        throw RuntimeError("Cannot create or access global ROOT directory for module " + this->getUniqueName());
    }
    local_directory->cd();

    residualsX_global =
        new TH1F("residualsX", "Residual in global X;x_{track}-x_{hit}  [#mum];# entries", 4000, -500.5, 499.5);
    residualsY_global =
        new TH1F("residualsY", "Residual in global Y;y_{track}-y_{hit}  [#mum];# entries", 4000, -500.5, 499.5);
    residualsPos_global =
        new TH1F("residualsPos",
                 "Absolute distance between track and hit in global coordinates;|pos_{track}-pos_{hit}|  [#mum];# entries",
                 4000,
                 -500.5,
                 499.5);
    residualsPosVsresidualsTime_global = new TH2F(
        "residualsPosVsresidualsTime",
        "Absolute global position residuals vs. time;time_{track}-time_{hit} [ns];|pos_{track}-pos_{hit}| [#mum];# entries",
        n_timebins_,
        -(n_timebins_ + 1) / 2. * time_binning_,
        (n_timebins_ - 1) / 2. * time_binning_,
        800,
        -0.25,
        199.75);

    for(int i = 1; i <= 5; ++i) {
        auto name = (i <= 4 ? std::to_string(i) : ("atLeast5"));
        residualsXclusterColGlobal.push_back(new TH1F(
            ("residualsX" + name + "pixCol").c_str(),
            ("Residual for " + name + "-pixel clusters along column in global X;x_{track}-x_{hit} [#mum];# entries").c_str(),
            4000,
            -500.5,
            499.5));

        residualsXclusterRowGlobal.push_back(new TH1F(
            ("residualsX" + name + "pixRow").c_str(),
            ("Residual for " + name + "-pixel clusters along row in global X;x_{track}-x_{hit} [#mum];# entries").c_str(),
            4000,
            -500.5,
            499.5));

        residualsYclusterColGlobal.push_back(new TH1F(
            ("residualsY" + name + "pixCol").c_str(),
            ("Residual for " + name + "-pixel clusters along column in global Y;y_{track}-y_{hit} [#mum];# entries").c_str(),
            4000,
            -500.5,
            499.5));

        residualsYclusterRowGlobal.push_back(new TH1F(
            ("residualsY" + name + "pixRow").c_str(),
            ("Residual for " + name + "-pixel clusters along row in global Y;y_{track}-y_{hit} [#mum];# entries").c_str(),
            4000,
            -500.5,
            499.5));
    }

    directory->cd();
}

void AnalysisDUT::createLocalResidualPlots() {
    TDirectory* directory = getROOTDirectory();
    TDirectory* local_directory = directory->mkdir("local_residuals");
    if(local_directory == nullptr) {
        throw RuntimeError("Cannot create or access local ROOT directory for module " + this->getUniqueName());
    }
    local_directory->cd();

    residualsX_local =
        new TH1F("residualsX", "Residual in local X;x_{track}-x_{hit}  [#mum];# entries", 1100, -500.5, 499.5);
    residualsY_local =
        new TH1F("residualsY", "Residual in local Y;y_{track}-y_{hit}  [#mum];# entries", 1100, -500.5, 499.5);
    residualsRVsTime_local =
        new TProfile("residualsRVsTime",
                     "sqrt(#Deltax^{2}+#Deltay^{2}) vs time; time [ns]; sqrt(#Deltax^{2}+#Deltay^{2}) [mm]",
                     3000000,
                     0,
                     3e12);
    residualsXVsTime_local =
        new TProfile("residualsXVsEventTime", "#Deltax vs time; time [ns]; #Deltax [mm]", 3000000, 0, 3e12);
    residualsYVsTime_local =
        new TProfile("residualsYVsEventTime", "#Deltay vs time; time [ns]; #Deltay [mm]", 3000000, 0, 3e12);
    residualsPos_local =
        new TH1F("residualsPos",
                 "Absolute distance between track and hit in local coordinates;|pos_{track}-pos_{hit}|  [#mum];# entries",
                 4000,
                 -500.5,
                 499.5);
    residualsPosVsresidualsTime_local = new TH2F(
        "residualsPosVsresidualsTime",
        "Absolute local position residuals vs. time;time_{track}-time_{hit} [ns];|pos_{track}-pos_{hit}| [#mum];# entries",
        n_timebins_,
        -(n_timebins_ + 1) / 2. * time_binning_,
        (n_timebins_ - 1) / 2. * time_binning_,
        800,
        -0.25,
        199.75);

    for(int i = 1; i <= 5; ++i) {
        auto name = (i <= 4 ? std::to_string(i) : ("atLeast5"));
        residualsXclusterColLocal.push_back(
            new TH1F(("residualsX" + name + "pix").c_str(),
                     ("Residual for " + name + "-pixel clusters in local X;x_{track}-x_{hit} [#mum];# entries").c_str(),
                     4000,
                     -500.5,
                     499.5));
        residualsYclusterRowLocal.push_back(
            new TH1F(("residualsY" + name + "pix").c_str(),
                     ("Residual for " + name + "-pixel clusters in local Y;y_{track}-y_{hit} [#mum];# entries").c_str(),
                     4000,
                     -500.5,
                     499.5));
    }
    auto detname = m_detector->getName();
    std::string title = detname + " Residuals X;x_{track}-x [#mum];events";
    title = detname + " Residual profile dY/X;column;y_{track}-y [#mum]";
    profile_dY_X_local =
        new TProfile("profile_dY_X", title.c_str(), m_detector->nPixels().x(), -0.5, m_detector->nPixels().x() - 0.5);
    title = detname + " Residual profile dY/Y;row;y_{track}-y [#mum]";
    profile_dY_Y_local =
        new TProfile("profile_dY_Y", title.c_str(), m_detector->nPixels().y(), -0.5, m_detector->nPixels().y() - 0.5);
    title = detname + " Residual profile dX/X;column;x_{track}-x [#mum]";
    profile_dX_X_local =
        new TProfile("profile_dX_X", title.c_str(), m_detector->nPixels().x(), -0.5, m_detector->nPixels().x() - 0.5);
    title = detname + " Residual profile dX/y;row;x_{track}-x [#mum]";
    profile_dX_Y_local =
        new TProfile("profile_dX_Y", title.c_str(), m_detector->nPixels().y(), -0.5, m_detector->nPixels().y() - 0.5);

    directory->cd();
}

namespace {
    // step function of width p[3] convolved with a Gaussian of sigma p[2]: height p[0], centre p[1], constant p[4]
    double boxGauss(const double* x, const double* p) {
        const double s = std::fabs(p[2]) + 1e-6;
        return p[4] + p[0] / 2. *
                          (std::erf((x[0] - p[1] + p[3] / 2.) / (std::sqrt(2.) * s)) -
                           std::erf((x[0] - p[1] - p[3] / 2.) / (std::sqrt(2.) * s)));
    }
} // namespace

void AnalysisDUT::boxFitFinalize() {
    TDirectory* directory = getROOTDirectory();
    TDirectory* bdir = directory->mkdir("boxfit");
    if(bdir == nullptr) {
        throw RuntimeError("Cannot create or access boxfit ROOT directory for module " + this->getUniqueName());
    }
    bdir->cd();

    const auto pitch = m_detector->getPitch();
    const auto npix = m_detector->nPixels();
    const int nrc = boxfit_regions_[0], nrr = boxfit_regions_[1];
    const bool correct = (nrc > 0 && nrr > 0);
    auto region = [&](const BoxFitEntry& e) {
        int ic = std::clamp(e.col * nrc / std::max(npix.X(), 1), 0, nrc - 1);
        int ir = std::clamp(e.row * nrr / std::max(npix.Y(), 1), 0, nrr - 1);
        return ic * nrr + ir;
    };

    // tie bookkeeping (clusters with more than one pixel)
    auto* hTie = new TH1D("earliest_pixel_tie",
                          "Earliest pixel of the cluster shared with another pixel (cluster size > 1);;# clusters",
                          2,
                          -0.5,
                          1.5);
    hTie->GetXaxis()->SetBinLabel(1, "unique");
    hTie->GetXaxis()->SetBinLabel(2, "tie");
    for(const auto& e : boxfit_entries_) {
        if(e.size > 1) {
            hTie->Fill(e.tie ? 1. : 0.);
        }
    }
    hTie->Write();

    struct Variant {
        std::string name, title;
        std::function<bool(const BoxFitEntry&)> sel;
        bool fast;
    };
    std::vector<Variant> variants = {
        {"fastest_all", "earliest pixel, all cluster sizes", [](const BoxFitEntry&) { return true; }, true},
        {"fastest_notie", "earliest pixel, all sizes, no tie", [](const BoxFitEntry& e) { return !e.tie; }, true},
        {"fastest_size1", "earliest pixel, size 1", [](const BoxFitEntry& e) { return e.size == 1; }, true},
        {"fastest_size2", "earliest pixel, size 2", [](const BoxFitEntry& e) { return e.size == 2; }, true},
        {"fastest_size3", "earliest pixel, size 3", [](const BoxFitEntry& e) { return e.size == 3; }, true},
        {"fastest_size4plus", "earliest pixel, size >= 4", [](const BoxFitEntry& e) { return e.size >= 4; }, true},
        {"centre_size1", "cluster centre, size 1", [](const BoxFitEntry& e) { return e.size == 1; }, false},
    };

    // results tree
    auto* tree = new TTree("results", "box (x) Gauss fit results (um)");
    std::string t_variant;
    char t_axis[2] = "x";
    int t_corrected = 0, t_ndf = 0, t_wfixed = 0;
    double t_n = 0, t_A = 0, t_mu = 0, t_s = 0, t_ds = 0, t_w = 0, t_dw = 0, t_B = 0, t_chi2 = 0, t_range = 0, t_corr_sw = 0;
    tree->Branch("variant", &t_variant);
    tree->Branch("axis", t_axis, "axis/C");
    tree->Branch("corrected", &t_corrected);
    tree->Branch("w_fixed", &t_wfixed);
    tree->Branch("entries", &t_n);
    tree->Branch("A", &t_A);
    tree->Branch("mu", &t_mu);
    tree->Branch("s", &t_s);
    tree->Branch("ds", &t_ds);
    tree->Branch("w", &t_w);
    tree->Branch("dw", &t_dw);
    tree->Branch("B", &t_B);
    tree->Branch("chi2", &t_chi2);
    tree->Branch("ndf", &t_ndf);
    tree->Branch("range", &t_range);
    tree->Branch("corr_sw", &t_corr_sw);

    LOG(STATUS) << "Box (x) Gauss fits of the DUT residuals [um] (w " << (boxfit_width_ > 0 ? "fixed" : "free") << "):";
    // core + tail results
    auto* cttree = new TTree("coretail_results", "box (x) (core + tail Gauss) Poisson-likelihood fit results (um)");
    std::string c_variant, c_kind;
    char c_axis[2] = "x";
    int c_corrected = 0, c_ntail = 1, c_wfree = 0, c_ndf = 0;
    double c_n = 0, c_R = 0, c_w = 0, c_dw = 0, c_mu = 0, c_s = 0, c_ds = 0, c_st = 0, c_dst = 0, c_st2 = 0, c_f = 0, c_df = 0,
           c_bc = 0, c_chi2 = 0, c_pval = 0, c_out = 0, c_s_rvar = 0, c_syst_r = 0, c_s_wm = 0, c_s_wp = 0, c_syst_w = 0,
           c_Ac = 0, c_At = 0;
    cttree->Branch("variant", &c_variant);
    cttree->Branch("axis", c_axis, "axis/C");
    cttree->Branch("corrected", &c_corrected);
    cttree->Branch("kind", &c_kind);
    cttree->Branch("ntail", &c_ntail);
    cttree->Branch("w_free", &c_wfree);
    cttree->Branch("entries", &c_n);
    cttree->Branch("range", &c_R);
    cttree->Branch("w", &c_w);
    cttree->Branch("dw", &c_dw);
    cttree->Branch("mu", &c_mu);
    cttree->Branch("s_core", &c_s);
    cttree->Branch("ds_core", &c_ds);
    cttree->Branch("s_tail", &c_st);
    cttree->Branch("ds_tail", &c_dst);
    cttree->Branch("s_tail2", &c_st2);
    cttree->Branch("A_core", &c_Ac);
    cttree->Branch("A_tail", &c_At);
    cttree->Branch("f", &c_f);
    cttree->Branch("df", &c_df);
    cttree->Branch("chi2_bc", &c_bc);
    cttree->Branch("chi2", &c_chi2);
    cttree->Branch("ndf", &c_ndf);
    cttree->Branch("pval", &c_pval);
    cttree->Branch("frac_out", &c_out);
    cttree->Branch("s_core_range_var", &c_s_rvar);
    cttree->Branch("syst_range", &c_syst_r);
    cttree->Branch("s_core_w_minus", &c_s_wm);
    cttree->Branch("s_core_w_plus", &c_s_wp);
    cttree->Branch("syst_w", &c_syst_w);
    for(const auto& v : variants) {
        TDirectory* vdir = bdir->mkdir(v.name.c_str());
        vdir->cd();
        for(int ax = 0; ax < 2; ++ax) {
            const char* an = ax == 0 ? "x" : "y";
            auto res = [&](const BoxFitEntry& e) {
                return static_cast<double>(v.fast ? (ax == 0 ? e.rx_fast : e.ry_fast) : (ax == 0 ? e.rx_centre : e.ry_centre));
            };
            // mean residual per chip region (within +-window around 0)
            std::vector<double> sum(static_cast<size_t>(std::max(nrc * nrr, 1)), 0.), cnt(sum.size(), 0.);
            double gsum = 0, gcnt = 0;
            for(const auto& e : boxfit_entries_) {
                if(!v.sel(e)) {
                    continue;
                }
                double r = res(e);
                if(std::fabs(r) < boxfit_mean_window_) {
                    gsum += r;
                    gcnt += 1;
                    if(correct) {
                        sum[static_cast<size_t>(region(e))] += r;
                        cnt[static_cast<size_t>(region(e))] += 1;
                    }
                }
            }
            const double gmean = gcnt > 0 ? gsum / gcnt : 0.;
            TH2D* hMean = nullptr;
            if(correct) {
                hMean = new TH2D((std::string("region_mean_") + an).c_str(),
                                 (std::string("mean residual ") + an + " per region (|r| < window) [um];column;row").c_str(),
                                 nrc,
                                 -0.5,
                                 npix.X() - 0.5,
                                 nrr,
                                 -0.5,
                                 npix.Y() - 0.5);
                for(int ic = 0; ic < nrc; ++ic) {
                    for(int ir = 0; ir < nrr; ++ir) {
                        auto k = static_cast<size_t>(ic * nrr + ir);
                        if(cnt[k] >= boxfit_min_region_entries_) {
                            hMean->SetBinContent(ic + 1, ir + 1, sum[k] / cnt[k]);
                        }
                    }
                }
                hMean->Write();
            }
            for(int corr = 0; corr < (correct ? 2 : 1); ++corr) {
                std::string hn = std::string("residual_") + an + (corr ? "_corrected" : "");
                auto* h = new TH1D(hn.c_str(),
                                   (v.title + (corr ? ", region mean subtracted" : "") + ";" + an +
                                    "_{track} - " + an + "_{DUT} [#mum];# entries / 1 #mum")
                                       .c_str(),
                                   1000,
                                   -500,
                                   500);
                for(const auto& e : boxfit_entries_) {
                    if(!v.sel(e)) {
                        continue;
                    }
                    double r = res(e);
                    if(corr) {
                        auto k = static_cast<size_t>(region(e));
                        // region mean if enough entries, else the overall mean
                        r -= (cnt[k] >= boxfit_min_region_entries_ ? sum[k] / cnt[k] : gmean) - gmean;
                    }
                    h->Fill(r);
                }
                t_variant = v.name;
                t_axis[0] = an[0];
                t_corrected = corr;
                const double wax = ax == 0 ? boxfit_width_ : boxfit_width_y_;
                t_wfixed = wax > 0 ? 1 : 0;
                t_n = h->GetEntries();
                if(h->GetEntries() < 100) {
                    h->Write();
                    continue;
                }
                // fit: range |r - mu| < clamp(w/2 + nsigma s, range_min, range_max), iterated (as hat_common.fit)
                const double p0 = ax == 0 ? Units::convert(pitch.X(), "um") : Units::convert(pitch.Y(), "um");
                double mu = 0, prob = 0.5;
                h->GetQuantiles(1, &mu, &prob);
                double s = 6., w = wax > 0 ? wax : p0, R = boxfit_range_min_;
                auto* f = new TF1(("boxgauss_" + hn).c_str(), boxGauss, -500, 500, 5);
                f->SetParNames("A", "mu", "s", "w", "B");
                f->SetNpx(2000);
                TFitResultPtr fr;
                for(int it = 0; it < 4; ++it) {
                    R = std::clamp(w / 2. + boxfit_nsigma_ * s, boxfit_range_min_, boxfit_range_max_);
                    f->SetRange(mu - R, mu + R);
                    f->SetParameters(h->GetMaximum(), mu, s, w, 0.);
                    if(wax > 0) {
                        f->FixParameter(3, wax);
                    }
                    fr = h->Fit(f, "QSRN");
                    mu = f->GetParameter(1);
                    s = std::fabs(f->GetParameter(2));
                    w = f->GetParameter(3);
                }
                fr = h->Fit(f, "QSR+");
                const double chi2 = f->GetChisquare();
                const int ndf = f->GetNDF();
                const double scale = ndf > 0 ? std::sqrt(std::max(1., chi2 / ndf)) : 1.;
                t_A = f->GetParameter(0);
                t_mu = f->GetParameter(1);
                t_s = std::fabs(f->GetParameter(2));
                t_ds = f->GetParError(2) * scale;
                t_w = f->GetParameter(3);
                t_dw = wax > 0 ? 0. : f->GetParError(3) * scale;
                t_B = f->GetParameter(4);
                t_chi2 = chi2;
                t_ndf = ndf;
                t_range = R;
                t_corr_sw = (wax > 0 || !fr.Get() || fr->Status() != 0) ? 0. : fr->Correlation(2, 3);
                tree->Fill();

                // ---- box (x) (core + tail) Poisson-likelihood fits (CoreTailFit.hpp) ----
                if(boxfit_coretail_) {
                    std::vector<double> hx, hy;
                    for(int b = 1; b <= h->GetNbinsX(); ++b) {
                        hx.push_back(h->GetBinCenter(b));
                        hy.push_back(h->GetBinContent(b));
                    }
                    const double wsys = ax == 0 ? boxfit_coretail_width_syst_.front() : boxfit_coretail_width_syst_.back();
                    auto fill_row = [&](const coretail::Result& r, const std::string& kind) {
                        c_variant = v.name;
                        c_axis[0] = an[0];
                        c_corrected = corr;
                        c_kind = kind;
                        c_ntail = r.ntail;
                        c_wfree = r.wfree ? 1 : 0;
                        c_n = r.n;
                        c_R = r.range;
                        c_w = r.w;
                        c_dw = r.dw;
                        c_mu = r.mu;
                        c_s = r.s_core;
                        c_ds = r.ds_core;
                        c_st = r.s_tail;
                        c_dst = r.ds_tail;
                        c_st2 = (r.ntail == 2 && r.q.size() > 5) ? r.q[5] : 0.;
                        c_Ac = r.A_core;
                        c_At = r.A_tail;
                        c_f = r.f;
                        c_df = r.df;
                        c_bc = r.chi2_bc;
                        c_chi2 = r.chi2;
                        c_ndf = r.ndf;
                        c_pval = r.pval;
                        c_out = r.frac_out;
                        cttree->Fill();
                        c_s_rvar = c_syst_r = c_s_wm = c_s_wp = c_syst_w = 0;
                    };
                    for(auto nt : boxfit_coretail_ntail_) {
                        auto r = coretail::fit(hx, hy, nt, wax, boxfit_coretail_range_);
                        if(!r.ok) {
                            continue;
                        }
                        if(nt == 1) {
                            // systematics of the nominal fit: range (max |s(R_var) - s(R)|) and box width (w +- dw)
                            c_syst_r = 0;
                            c_s_rvar = r.s_core;
                            for(auto rv : boxfit_coretail_range_var_) {
                                auto rr = coretail::fit(hx, hy, 1, wax, rv);
                                if(rr.ok && std::fabs(rr.s_core - r.s_core) >= c_syst_r) {
                                    c_syst_r = std::fabs(rr.s_core - r.s_core);
                                    c_s_rvar = rr.s_core;
                                }
                            }
                            c_s_wm = c_s_wp = r.s_core;
                            if(wsys > 0) {
                                auto rm = coretail::fit(hx, hy, 1, wax - wsys, boxfit_coretail_range_);
                                auto rp = coretail::fit(hx, hy, 1, wax + wsys, boxfit_coretail_range_);
                                c_s_wm = rm.s_core;
                                c_s_wp = rp.s_core;
                            }
                            c_syst_w = std::max(std::fabs(c_s_wm - r.s_core), std::fabs(c_s_wp - r.s_core));
                            // fitted function, drawn with the histogram
                            auto* fct = new TF1(("coretail_" + hn).c_str(),
                                                [r](const double* xx, const double*) {
                                                    double val = r.q[0] * coretail::box(xx[0], r.q[1], r.q[2], r.w);
                                                    for(int i = 0; i < r.ntail; ++i) {
                                                        val += r.q[static_cast<size_t>(4 + 2 * i)] *
                                                               coretail::box(xx[0], r.q[1], r.q[static_cast<size_t>(3 + 2 * i)], r.w);
                                                    }
                                                    return val;
                                                },
                                                r.mu0 - r.range,
                                                r.mu0 + r.range,
                                                0);
                            fct->SetNpx(2000);
                            fct->SetLineColor(kBlue);
                            h->GetListOfFunctions()->Add(fct);
                            LOG(STATUS) << "  " << v.name << " " << an << (corr ? " corrected" : "          ")
                                        << "  core+tail (Poisson, R " << r.range << "): s_core " << r.s_core << " +- " << r.ds_core
                                        << " (range " << c_syst_r << ", w " << c_syst_w << ")  s_tail " << r.s_tail << "  f "
                                        << r.f << " +- " << r.df << "  chi2/ndf " << r.chi2 << "/" << r.ndf << "  p " << r.pval;
                        }
                        fill_row(r, nt == 1 ? "nominal" : (nt == 0 ? "one_gauss" : "two_tails"));
                    }
                    if(boxfit_coretail_free_width_) {
                        // free box width (as dut_residual_w_determination.py: errors not scaled by chi2/ndf)
                        auto r = coretail::fit(hx, hy, 1, wax, boxfit_coretail_range_, true, false);
                        if(r.ok) {
                            fill_row(r, "free_width");
                        }
                    }
                    for(auto R_ : boxfit_coretail_range_scan_) {
                        auto r = coretail::fit(hx, hy, 1, wax, R_);
                        if(r.ok) {
                            fill_row(r, "range_scan");
                        }
                    }
                }
                h->Write();
                LOG(STATUS) << "  " << v.name << " " << an << (corr ? " corrected" : "          ") << "  N " << t_n
                            << "  s " << t_s << " +- " << t_ds << "  w " << t_w << " +- " << t_dw << "  mu " << t_mu
                            << "  chi2/ndf " << chi2 << "/" << ndf;
            }
        }
    }
    bdir->cd();
    tree->Write();
    if(boxfit_coretail_) {
        cttree->Write();
    } else {
        delete cttree;
    }
    if(boxfit_inpixel_) {
        boxFitInPixelFinalize(bdir);
    }
    directory->cd();
}

void AnalysisDUT::boxFitInPixelFinalize(TDirectory* bdir) {
    TDirectory* idir = bdir->mkdir("inpixel");
    idir->cd();
    const auto pitch = m_detector->getPitch();
    const auto npix = m_detector->nPixels();
    const int nrc = boxfit_regions_[0], nrr = boxfit_regions_[1];
    const bool correct = (nrc > 0 && nrr > 0);
    // per-entry tree (residuals before / after the region correction), for cross-checks
    auto* etree = new TTree("entries", "in-pixel study: one entry per associated track and axis (um)");
    char e_axis[2] = "x";
    float e_r = 0, e_rraw = 0, e_v = 0;
    int e_col = 0, e_row = 0;
    etree->Branch("axis", e_axis, "axis/C");
    etree->Branch("r", &e_r);
    etree->Branch("r_raw", &e_rraw);
    etree->Branch("v", &e_v);
    etree->Branch("col", &e_col);
    etree->Branch("row", &e_row);
    auto* rtree = new TTree("results", "box (x) Gauss s vs perpendicular in-pixel position (um)");
    int r_bin = -1, r_wfixed = 0, r_ndf = 0;
    char r_axis[2] = "x";
    double r_lo = 0, r_hi = 0, r_s = 0, r_ds = 0, r_w = 0, r_dw = 0, r_mu = 0, r_chi2 = 0, r_n = 0, r_A = 0, r_B = 0;
    rtree->Branch("axis", r_axis, "axis/C");
    rtree->Branch("bin", &r_bin);
    rtree->Branch("lo", &r_lo);
    rtree->Branch("hi", &r_hi);
    rtree->Branch("w_fixed", &r_wfixed);
    rtree->Branch("entries", &r_n);
    rtree->Branch("A", &r_A);
    rtree->Branch("B", &r_B);
    rtree->Branch("mu", &r_mu);
    rtree->Branch("s", &r_s);
    rtree->Branch("ds", &r_ds);
    rtree->Branch("w", &r_w);
    rtree->Branch("dw", &r_dw);
    rtree->Branch("chi2", &r_chi2);
    rtree->Branch("ndf", &r_ndf);
    for(int ax = 0; ax < 2; ++ax) {
        const char* an = ax == 0 ? "x" : "y";
        const double P = static_cast<double>(Units::convert(ax == 0 ? pitch.Y() : pitch.X(), "um"));  // perpendicular pitch
        std::vector<double> r, v;
        std::vector<int> reg;
        std::vector<const InPixelEntry*> src;
        for(const auto& e : inpixel_entries_) {
            const double rr = ax == 0 ? e.rx : e.ry;
            if((ax == 0 ? e.wcol : e.wrow) != 1 || !(std::fabs(rr) < boxfit_inpixel_range_)) {
                continue;
            }
            r.push_back(rr);
            v.push_back(std::fabs(ax == 0 ? e.v : e.u));
            const int ic = std::clamp(e.col * nrc / std::max(npix.X(), 1), 0, std::max(nrc - 1, 0));
            const int ir = std::clamp(e.row * nrr / std::max(npix.Y(), 1), 0, std::max(nrr - 1, 0));
            reg.push_back(ic * std::max(nrr, 1) + ir);
            src.push_back(&e);
        }
        std::vector<double> rraw = r;
        if(correct) {
            // region mean (|r| < boxfit_mean_window, >= boxfit_min_region_entries) minus the overall mean
            double gs = 0, gc = 0;
            std::vector<double> sum(static_cast<size_t>(nrc * nrr), 0.), cnt(sum.size(), 0.);
            for(size_t i = 0; i < r.size(); ++i) {
                if(std::fabs(r[i]) < boxfit_mean_window_) {
                    gs += r[i];
                    gc += 1;
                    sum[static_cast<size_t>(reg[i])] += r[i];
                    cnt[static_cast<size_t>(reg[i])] += 1;
                }
            }
            const double g = gc > 0 ? gs / gc : 0.;
            for(size_t i = 0; i < r.size(); ++i) {
                const auto k = static_cast<size_t>(reg[i]);
                if(cnt[k] >= boxfit_min_region_entries_) {
                    r[i] -= sum[k] / cnt[k] - g;
                }
            }
        }
        for(size_t i = 0; i < r.size(); ++i) {
            e_axis[0] = an[0];
            e_r = static_cast<float>(r[i]);
            e_rraw = static_cast<float>(rraw[i]);
            e_v = static_cast<float>(v[i]);
            e_col = src[i]->col;
            e_row = src[i]->row;
            etree->Fill();
        }
        auto store = [&](const coretail::BoxChi2Result& f, int bin, double lo, double hi, bool wfixed) {
            r_axis[0] = an[0];
            r_bin = bin;
            r_lo = lo;
            r_hi = hi;
            r_wfixed = wfixed ? 1 : 0;
            r_n = f.n;
            r_A = f.A;
            r_B = f.B;
            r_mu = f.mu;
            r_s = f.s;
            r_ds = f.ds;
            r_w = f.w;
            r_dw = f.dw;
            r_chi2 = f.chi2;
            r_ndf = f.ndf;
            rtree->Fill();
        };
        auto allfree = coretail::boxChi2Fit(r, 0.);
        auto allfix = coretail::boxChi2Fit(r, allfree.w);
        store(allfree, -1, 0., P / 2., false);
        store(allfix, -1, 0., P / 2., true);
        auto* g = new TGraphErrors();
        g->SetName((std::string("s_vs_inpixel_") + an).c_str());
        g->SetTitle((std::string("s_") + an + " (w fixed " + std::to_string(allfree.w) + " um) vs |" + (ax == 0 ? "v" : "u") +
                     "|;|track position perpendicular| from the pixel centre [um];s [um]")
                        .c_str());
        for(int b = 0; b < boxfit_inpixel_bins_; ++b) {
            const double lo = P / 2. * b / boxfit_inpixel_bins_, hi = P / 2. * (b + 1) / boxfit_inpixel_bins_;
            std::vector<double> rb;
            for(size_t i = 0; i < r.size(); ++i) {
                if(v[i] >= lo && v[i] < hi) rb.push_back(r[i]);
            }
            auto ffix = coretail::boxChi2Fit(rb, allfree.w);
            auto ffree = coretail::boxChi2Fit(rb, 0.);
            store(ffix, b, lo, hi, true);
            store(ffree, b, lo, hi, false);
            g->SetPoint(b, 0.5 * (lo + hi), ffix.s);
            g->SetPointError(b, 0.5 * (hi - lo), ffix.ds);
        }
        g->Write();
        LOG(STATUS) << "  in-pixel " << an << ": " << r.size() << " tracks, all: s " << allfree.s << " w " << allfree.w;
    }
    etree->Write();
    rtree->Write();
    bdir->cd();
}
