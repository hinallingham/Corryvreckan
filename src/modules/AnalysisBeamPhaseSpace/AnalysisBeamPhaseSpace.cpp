/**
 * @file
 * @brief Implementation of module AnalysisBeamPhaseSpace
 *
 * @copyright Copyright (c) 2018-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "AnalysisBeamPhaseSpace.h"

#include <cmath>
#include <limits>

#include <TDirectory.h>
#include <TNamed.h>

using namespace corryvreckan;

AnalysisBeamPhaseSpace::AnalysisBeamPhaseSpace(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors)
    : Module(config, std::move(detectors)) {

    // reference_up / reference_down are mandatory: no sensible default exists for which two
    // planes bracket the beam, so a missing key throws rather than silently picking one.
    reference_up_name_ = config_.get<std::string>("reference_up");
    reference_down_name_ = config_.get<std::string>("reference_down");

    config_.setDefault<bool>("use_tracks", true);
    config_.setDefault<bool>("require_single_cluster", false);
    config_.setDefault<bool>("require_within_matrix", true);
    config_.setDefault<double>("pos_range_mm", 12.0);
    config_.setDefault<int>("pos_bins", 120);
    config_.setDefault<double>("angle_range_mrad", 10.0);
    config_.setDefault<int>("angle_bins", 100);

    use_tracks_ = config_.get<bool>("use_tracks");
    require_single_cluster_ = config_.get<bool>("require_single_cluster");
    require_within_matrix_ = config_.get<bool>("require_within_matrix");
    pos_range_mm_ = config_.get<double>("pos_range_mm");
    pos_bins_ = config_.get<int>("pos_bins");
    angle_range_mrad_ = config_.get<double>("angle_range_mrad");
    angle_bins_ = config_.get<int>("angle_bins");
}

void AnalysisBeamPhaseSpace::initialize() {

    reference_up_ = get_detector(reference_up_name_);
    reference_down_ = get_detector(reference_down_name_);
    if(reference_up_ == nullptr) {
        throw InvalidValueError(config_, "reference_up", "Detector not found in geometry");
    }
    if(reference_down_ == nullptr) {
        throw InvalidValueError(config_, "reference_down", "Detector not found in geometry");
    }
    if(reference_up_ == reference_down_) {
        throw InvalidValueError(config_, "reference_down", "reference_up and reference_down must be different planes");
    }

    // Nominal geometry of the two reference planes, used both for the metadata logged below and,
    // in the no-track pairing mode, as a sanity fallback. The per-event lever arm used for theta and
    // x_mid is always recomputed from the actual cluster global positions (see fillCommon), since
    // small per-hit z-variations from plane tilts are otherwise silently dropped.
    z_up_ = reference_up_->displacement().z();
    z_down_ = reference_down_->displacement().z();
    if(z_down_ <= z_up_) {
        LOG(WARNING) << "reference_down (" << reference_down_name_ << ", z=" << z_down_
                     << " mm) is not downstream of reference_up (" << reference_up_name_ << ", z=" << z_up_
                     << " mm). Check reference_up/reference_down assignment.";
    }
    z_mid_ = 0.5 * (z_up_ + z_down_);
    d_ = z_down_ - z_up_;

    LOG(STATUS) << "AnalysisBeamPhaseSpace geometry: " << reference_up_name_ << " (z_up=" << z_up_ << " mm), "
                << reference_down_name_ << " (z_down=" << z_down_ << " mm), z_mid=" << z_mid_ << " mm, d=" << d_
                << " mm";

    TDirectory* directory = getROOTDirectory();
    directory->cd();

    // Unlike TH1-derived histograms, TNamed does not auto-register with gDirectory on
    // construction, so it must be appended explicitly to be picked up by the module's
    // directory->Write() call at the end of the run.
    directory->Append(new TNamed("z_up_mm", std::to_string(z_up_).c_str()));
    directory->Append(new TNamed("z_down_mm", std::to_string(z_down_).c_str()));
    directory->Append(new TNamed("z_mid_mm", std::to_string(z_mid_).c_str()));
    directory->Append(new TNamed("d_mm", std::to_string(d_).c_str()));
    directory->Append(new TNamed("reference_up", reference_up_name_.c_str()));
    directory->Append(new TNamed("reference_down", reference_down_name_.c_str()));

    // --- (1) Payload: phase space to be sampled downstream via GetRandom2(). Axes: mm, mrad. ---
    hPhaseSpaceX_ = new TH2F("hPhaseSpaceX",
                              "Beam phase space H(x_{mid},#theta_{x}) at z_{mid};x_{mid} [mm];#theta_{x} [mrad]",
                              pos_bins_,
                              -pos_range_mm_,
                              pos_range_mm_,
                              angle_bins_,
                              -angle_range_mrad_,
                              angle_range_mrad_);
    hPhaseSpaceY_ = new TH2F("hPhaseSpaceY",
                              "Beam phase space H(y_{mid},#theta_{y}) at z_{mid};y_{mid} [mm];#theta_{y} [mrad]",
                              pos_bins_,
                              -pos_range_mm_,
                              pos_range_mm_,
                              angle_bins_,
                              -angle_range_mrad_,
                              angle_range_mrad_);

    // --- (2) Validation: naive (self-correlated) vs. midpoint (corrected) ---
    hNaiveX_ = new TH2F("hNaiveX",
                         "Naive phase space (self-correlated): x_{up} vs #theta_{x};x_{up} [mm];#theta_{x} [mrad]",
                         pos_bins_,
                         -pos_range_mm_,
                         pos_range_mm_,
                         angle_bins_,
                         -angle_range_mrad_,
                         angle_range_mrad_);
    hNaiveY_ = new TH2F("hNaiveY",
                         "Naive phase space (self-correlated): y_{up} vs #theta_{y};y_{up} [mm];#theta_{y} [mrad]",
                         pos_bins_,
                         -pos_range_mm_,
                         pos_range_mm_,
                         angle_bins_,
                         -angle_range_mrad_,
                         angle_range_mrad_);

    hProfNaiveX_ = new TProfile("hProfNaiveX",
                                 "x_{up} vs #theta_{x} (naive, slope = spurious correlation);x_{up} [mm];#LT#theta_{x}#GT [mrad]",
                                 pos_bins_,
                                 -pos_range_mm_,
                                 pos_range_mm_);
    hProfNaiveY_ = new TProfile("hProfNaiveY",
                                 "y_{up} vs #theta_{y} (naive, slope = spurious correlation);y_{up} [mm];#LT#theta_{y}#GT [mrad]",
                                 pos_bins_,
                                 -pos_range_mm_,
                                 pos_range_mm_);
    hProfCorrX_ = new TProfile("hProfCorrX",
                                "x_{mid} vs #theta_{x} (midpoint, slope = true beam correlation);x_{mid} [mm];#LT#theta_{x}#GT [mrad]",
                                pos_bins_,
                                -pos_range_mm_,
                                pos_range_mm_);
    hProfCorrY_ = new TProfile("hProfCorrY",
                                "y_{mid} vs #theta_{y} (midpoint, slope = true beam correlation);y_{mid} [mm];#LT#theta_{y}#GT [mrad]",
                                pos_bins_,
                                -pos_range_mm_,
                                pos_range_mm_);

    // --- (3) 1D projections / diagnostics ---
    hXmid_ = new TH1F("hXmid", "Beam spot at z_{mid}, x;x_{mid} [mm];events", pos_bins_, -pos_range_mm_, pos_range_mm_);
    hYmid_ = new TH1F("hYmid", "Beam spot at z_{mid}, y;y_{mid} [mm];events", pos_bins_, -pos_range_mm_, pos_range_mm_);
    hThetaX_ = new TH1F(
        "hThetaX", "Beam divergence #theta_{x};#theta_{x} [mrad];events", angle_bins_, -angle_range_mrad_, angle_range_mrad_);
    hThetaY_ = new TH1F(
        "hThetaY", "Beam divergence #theta_{y};#theta_{y} [mrad];events", angle_bins_, -angle_range_mrad_, angle_range_mrad_);

    hBeamSpotUp_ = new TH2F("hBeamSpotUp",
                             (reference_up_name_ + " hit map;x [mm];y [mm]").c_str(),
                             pos_bins_,
                             -pos_range_mm_,
                             pos_range_mm_,
                             pos_bins_,
                             -pos_range_mm_,
                             pos_range_mm_);
    hBeamSpotDown_ = new TH2F("hBeamSpotDown",
                               (reference_down_name_ + " hit map;x [mm];y [mm]").c_str(),
                               pos_bins_,
                               -pos_range_mm_,
                               pos_range_mm_,
                               pos_bins_,
                               -pos_range_mm_,
                               pos_range_mm_);

    hThetaXvsThetaY_ = new TH2F("hThetaXvsThetaY",
                                 "#theta_{x} vs #theta_{y};#theta_{x} [mrad];#theta_{y} [mrad]",
                                 angle_bins_,
                                 -angle_range_mrad_,
                                 angle_range_mrad_,
                                 angle_bins_,
                                 -angle_range_mrad_,
                                 angle_range_mrad_);

    hMultUp_ = new TH1F("hMultUp", (reference_up_name_ + " cluster multiplicity;clusters/event;events").c_str(), 20, -0.5, 19.5);
    hMultDown_ =
        new TH1F("hMultDown", (reference_down_name_ + " cluster multiplicity;clusters/event;events").c_str(), 20, -0.5, 19.5);
}

bool AnalysisBeamPhaseSpace::inMatrix(const std::shared_ptr<Detector>& detector, const Cluster* cluster) const {
    return detector->isWithinMatrix(static_cast<int>(std::lround(cluster->column())),
                                     static_cast<int>(std::lround(cluster->row())));
}

void AnalysisBeamPhaseSpace::fillCommon(double x_up, double y_up, double z_up, double x_dn, double y_dn, double z_dn) {

    const double d = z_dn - z_up;
    if(d <= 0) {
        // Should not happen for a correctly configured reference_up/reference_down pair; skip rather
        // than fill a phase space with the sign of theta flipped.
        return;
    }

    const double thx_mrad = (x_dn - x_up) / d * 1e3;
    const double thy_mrad = (y_dn - y_up) / d * 1e3;
    const double x_mid = 0.5 * (x_up + x_dn);
    const double y_mid = 0.5 * (y_up + y_dn);

    // (1) Payload
    hPhaseSpaceX_->Fill(x_mid, thx_mrad);
    hPhaseSpaceY_->Fill(y_mid, thy_mrad);

    // (2) Validation: naive (x_up) vs. midpoint (x_mid)
    hNaiveX_->Fill(x_up, thx_mrad);
    hNaiveY_->Fill(y_up, thy_mrad);
    hProfNaiveX_->Fill(x_up, thx_mrad);
    hProfNaiveY_->Fill(y_up, thy_mrad);
    hProfCorrX_->Fill(x_mid, thx_mrad);
    hProfCorrY_->Fill(y_mid, thy_mrad);

    // (3) 1D projections / diagnostics
    hXmid_->Fill(x_mid);
    hYmid_->Fill(y_mid);
    hThetaX_->Fill(thx_mrad);
    hThetaY_->Fill(thy_mrad);
    hBeamSpotUp_->Fill(x_up, y_up);
    hBeamSpotDown_->Fill(x_dn, y_dn);
    hThetaXvsThetaY_->Fill(thx_mrad, thy_mrad);
}

StatusCode AnalysisBeamPhaseSpace::run(const std::shared_ptr<Clipboard>& clipboard) {

    // Cluster multiplicity on the two reference planes is recorded association-independently, i.e.
    // straight from the clipboard rather than from whatever survived tracking/pairing below, since it
    // is meant to characterise the raw occupancy and selection effects of the association itself.
    auto clusters_up = clipboard->getData<Cluster>(reference_up_name_);
    auto clusters_down = clipboard->getData<Cluster>(reference_down_name_);
    hMultUp_->Fill(static_cast<double>(clusters_up.size()));
    hMultDown_->Fill(static_cast<double>(clusters_down.size()));

    if(use_tracks_) {
        auto tracks = clipboard->getData<Track>();
        for(auto& track : tracks) {
            // Association only: the track fit itself is never used for (x, theta), since the fitted
            // angle is contaminated by the upstream cluster the same way a naive x_up-vs-theta plot is.
            auto* c_up = track->getClusterFromDetector(reference_up_name_);
            auto* c_down = track->getClusterFromDetector(reference_down_name_);
            if(c_up == nullptr || c_down == nullptr) {
                continue;
            }

            if(require_within_matrix_ && (!inMatrix(reference_up_, c_up) || !inMatrix(reference_down_, c_down))) {
                continue;
            }

            fillCommon(c_up->global().x(),
                       c_up->global().y(),
                       c_up->global().z(),
                       c_down->global().x(),
                       c_down->global().y(),
                       c_down->global().z());
        }
    } else {
        if(clusters_up.empty() || clusters_down.empty()) {
            return StatusCode::Success;
        }
        if(require_single_cluster_ && (clusters_up.size() != 1 || clusters_down.size() != 1)) {
            return StatusCode::Success;
        }

        std::vector<std::pair<Cluster*, Cluster*>> pairs;
        if(clusters_up.size() == 1 && clusters_down.size() == 1) {
            pairs.emplace_back(clusters_up.front().get(), clusters_down.front().get());
        } else {
            // Multiple clusters on one or both planes: pair by nearest neighbour in (x, y). This is a
            // diagnostic-only fallback -- ghost combinatorics are not resolved here, unlike the
            // track-association path, so prefer use_tracks=true or require_single_cluster=true for the
            // final phase space used downstream.
            std::vector<bool> used_down(clusters_down.size(), false);
            for(auto& up : clusters_up) {
                int best_index = -1;
                double best_dist2 = std::numeric_limits<double>::max();
                for(size_t j = 0; j < clusters_down.size(); ++j) {
                    if(used_down[j]) {
                        continue;
                    }
                    const double dx = up->global().x() - clusters_down[j]->global().x();
                    const double dy = up->global().y() - clusters_down[j]->global().y();
                    const double dist2 = dx * dx + dy * dy;
                    if(dist2 < best_dist2) {
                        best_dist2 = dist2;
                        best_index = static_cast<int>(j);
                    }
                }
                if(best_index >= 0) {
                    used_down[static_cast<size_t>(best_index)] = true;
                    pairs.emplace_back(up.get(), clusters_down[static_cast<size_t>(best_index)].get());
                }
            }
        }

        for(auto& [c_up, c_down] : pairs) {
            if(require_within_matrix_ && (!inMatrix(reference_up_, c_up) || !inMatrix(reference_down_, c_down))) {
                continue;
            }
            fillCommon(c_up->global().x(),
                       c_up->global().y(),
                       c_up->global().z(),
                       c_down->global().x(),
                       c_down->global().y(),
                       c_down->global().z());
        }
    }

    return StatusCode::Success;
}

void AnalysisBeamPhaseSpace::finalize(const std::shared_ptr<ReadonlyClipboard>&) {

    const double entries = hPhaseSpaceX_->GetEntries();
    const int nbins = pos_bins_ * angle_bins_;
    LOG(STATUS) << "AnalysisBeamPhaseSpace: hPhaseSpaceX/Y entries=" << entries << ", bins=" << nbins
                << ", mean entries/bin=" << (nbins > 0 ? entries / nbins : 0.)
                << " (check for empty/underpopulated bins before using GetRandom2())";
}
