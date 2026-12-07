/**
 * @file
 * @brief Implementation of module CorrelationOutlierFilter
 *
 * @copyright Copyright (c) 2025 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "CorrelationOutlierFilter.h"
#include <TDirectory.h>

#include "objects/Cluster.hpp"

using namespace corryvreckan;

CorrelationOutlierFilter::CorrelationOutlierFilter(Configuration& config,
                                                    std::vector<std::shared_ptr<Detector>> detectors)
    : Module(config, std::move(detectors)) {

    // Same parsing/validation as AnalysisDUT's residual_x_range/residual_y_range, kept independent since the
    // semantics here are inverted (this window is rejected, not kept).
    if(config_.has("correlation_x_reject_range")) {
        auto arr = config_.getArray<double>("correlation_x_reject_range");
        if(arr.size() != 2 || arr[0] > arr[1]) {
            throw InvalidValueError(config_, "correlation_x_reject_range", "Must be [min, max] with min <= max");
        }
        reject_x_range_ = {arr[0], arr[1]};
    }
    if(config_.has("correlation_y_reject_range")) {
        auto arr = config_.getArray<double>("correlation_y_reject_range");
        if(arr.size() != 2 || arr[0] > arr[1]) {
            throw InvalidValueError(config_, "correlation_y_reject_range", "Must be [min, max] with min <= max");
        }
        reject_y_range_ = {arr[0], arr[1]};
    }
    if(!reject_x_range_ && !reject_y_range_) {
        throw InvalidValueError(config_,
                                "correlation_x_reject_range",
                                "CorrelationOutlierFilter requires correlation_x_reject_range and/or "
                                "correlation_y_reject_range to be set");
    }
}

void CorrelationOutlierFilter::initialize() {

    reference_detector_ = get_reference();
    if(!reference_detector_) {
        throw InvalidValueError(
            config_, "type", "CorrelationOutlierFilter requires a detector with role=\"reference\" in the geometry");
    }

    TDirectory* directory = getROOTDirectory();
    directory->cd();

    hSummary_ = new TH1F("hSummary", "Track filter outcome;;tracks", 2, 0.5, 2.5);
    hSummary_->GetXaxis()->SetBinLabel(1, "Removed (inside core)");
    hSummary_->GetXaxis()->SetBinLabel(2, "Kept (outlier)");

    // Book one pair of diagnostic histograms per non-reference plane that can end up on a track (i.e. the same set
    // Tracking4D uses to build tracks, excluding the DUT), so the retained outlier population can be inspected
    // directly. Only filled for tracks that pass the filter.
    for(auto& detector : get_regular_detectors(false)) {
        if(detector == reference_detector_) {
            continue;
        }
        auto detectorID = detector->getName();
        std::string title = detectorID + " correlation X vs. reference (" + reference_detector_->getName() +
                            "), kept (outlier) tracks;x_{ref}-x [mm];tracks";
        correlationX_kept_[detectorID] = new TH1F("CorrelationX_ref_kept", title.c_str(), 2000, -10.0, 10.0);
        title = detectorID + " correlation Y vs. reference (" + reference_detector_->getName() +
                "), kept (outlier) tracks;y_{ref}-y [mm];tracks";
        correlationY_kept_[detectorID] = new TH1F("CorrelationY_ref_kept", title.c_str(), 2000, -10.0, 10.0);
    }
}

StatusCode CorrelationOutlierFilter::run(const std::shared_ptr<Clipboard>& clipboard) {

    auto tracks = clipboard->getData<Track>();

    for(auto& track : tracks) {
        auto refCluster = track->getClusterFromDetector(reference_detector_->getName());
        if(refCluster == nullptr) {
            // Track doesn't include the reference plane -- nothing to compare against, so it cannot be classified
            // as a correlation outlier. Drop it.
            clipboard->removeData(track);
            hSummary_->Fill(1);
            continue;
        }

        bool is_outlier = false;
        for(auto* trackCluster : track->getClusters()) {
            std::string detectorID = trackCluster->detectorID();
            if(detectorID == reference_detector_->getName()) {
                continue;
            }
            double dx = refCluster->global().x() - trackCluster->global().x();
            double dy = refCluster->global().y() - trackCluster->global().y();

            bool x_outside = reject_x_range_.has_value() && (dx < reject_x_range_->first || dx > reject_x_range_->second);
            bool y_outside = reject_y_range_.has_value() && (dy < reject_y_range_->first || dy > reject_y_range_->second);
            if(x_outside || y_outside) {
                is_outlier = true;
            }
        }

        if(!is_outlier) {
            hSummary_->Fill(1);
            clipboard->removeData(track);
            continue;
        }

        hSummary_->Fill(2);
        for(auto* trackCluster : track->getClusters()) {
            std::string detectorID = trackCluster->detectorID();
            if(detectorID == reference_detector_->getName() || correlationX_kept_.count(detectorID) == 0) {
                continue;
            }
            correlationX_kept_[detectorID]->Fill(refCluster->global().x() - trackCluster->global().x());
            correlationY_kept_[detectorID]->Fill(refCluster->global().y() - trackCluster->global().y());
        }
    }

    return StatusCode::Success;
}

void CorrelationOutlierFilter::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    auto kept = hSummary_->GetBinContent(2);
    auto total = hSummary_->GetBinContent(1) + kept;
    LOG(STATUS) << kept << " out of " << total << " tracks kept as correlation outliers.";
}
