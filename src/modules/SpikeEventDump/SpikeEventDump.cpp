/**
 * @file
 * @brief Implementation of module SpikeEventDump
 *
 * @copyright Copyright (c) 2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "SpikeEventDump.h"
#include <TDirectory.h>

#include "core/utils/text.h"

using namespace corryvreckan;

SpikeEventDump::SpikeEventDump(Configuration& config, std::shared_ptr<Detector> detector)
    : Module(config, detector), m_detector(std::move(detector)) {

    config_.setDefault<bool>("use_closest_cluster", false);
    use_closest_cluster_ = config_.get<bool>("use_closest_cluster");

    // Same parsing/validation as AnalysisDUT's residual_x_range/residual_y_range, kept independent so this module's
    // window can be tuned without touching the AnalysisDUT configuration block.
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
    if(!residual_x_range_ && !residual_y_range_) {
        throw InvalidValueError(
            config_, "residual_x_range", "SpikeEventDump requires residual_x_range and/or residual_y_range to be set");
    }
}

void SpikeEventDump::initialize() {

    TDirectory* directory = getROOTDirectory();
    directory->cd();

    spikeAssociatedMultiplicity_ = new TH1F("spikeAssociatedMultiplicity",
                                            "Associated DUT cluster multiplicity, spike associations;"
                                            "associated clusters on track;spike associations",
                                            20, -0.5, 19.5);
    allAssociatedMultiplicity_ = new TH1F("allAssociatedMultiplicity",
                                          "Associated DUT cluster multiplicity, all tracks;"
                                          "associated clusters on track;tracks",
                                          20, -0.5, 19.5);

    spikeVsWallClockTime_ =
        new TH1F("spikeVsWallClockTime", "Spike associations vs wall-clock time;wall-clock time [s];spikes", 200, 0, 200);
    spikeVsWallClockTime_->SetCanExtend(TH1::kXaxis);
    allTracksVsWallClockTime_ = new TH1F(
        "allTracksVsWallClockTime", "Associated tracks vs wall-clock time;wall-clock time [s];tracks", 200, 0, 200);
    allTracksVsWallClockTime_->SetCanExtend(TH1::kXaxis);

    spikeVsTriggerID_ = new TGraph();
    spikeVsTriggerID_->SetName("spikeVsTriggerID");
    spikeVsTriggerID_->SetTitle("Spike associations vs trigger ID;trigger ID;spike # (cumulative)");
    spikeVsTriggerID_->SetMarkerStyle(20);
    spikeVsTriggerID_->SetMarkerSize(0.3);

    tree_ = new TTree("spikeEvents", "Raw seed-pixel addresses for track-DUT associations flagged as residual spikes");
    tree_->Branch("triggerID", &treeTriggerID_);
    tree_->Branch("wallClockTime", &treeWallClockTime_);
    tree_->Branch("associatedMultiplicity", &treeAssociatedMultiplicity_);
    tree_->Branch("residualX", &treeResidualX_);
    tree_->Branch("residualY", &treeResidualY_);
    tree_->Branch("dutSeedCol", &treeDutSeedCol_);
    tree_->Branch("dutSeedRow", &treeDutSeedRow_);
    tree_->Branch("refDetectorID", &treeRefDetectorID_);
    tree_->Branch("refSeedCol", &treeRefSeedCol_);
    tree_->Branch("refSeedRow", &treeRefSeedRow_);
}

StatusCode SpikeEventDump::run(const std::shared_ptr<Clipboard>& clipboard) {

    auto tracks = clipboard->getData<Track>();
    if(tracks.empty()) {
        return StatusCode::Success;
    }

    auto event = clipboard->getEvent();
    auto wall_clock_tag = event->getTag("wall_clock_time");
    bool has_wall_clock_time = !wall_clock_tag.empty();
    double wall_clock_time = has_wall_clock_time ? corryvreckan::from_string<double>(wall_clock_tag) : 0.0;

    auto triggers = event->triggerList();
    bool has_trigger = !triggers.empty();
    unsigned int trigger_id = has_trigger ? triggers.begin()->first : 0;

    for(auto& track : tracks) {
        auto associatedClusters = track->getAssociatedClusters(m_detector->getName());
        if(associatedClusters.empty()) {
            continue;
        }

        trackCount_++;
        auto multiplicity = static_cast<int>(associatedClusters.size());
        allAssociatedMultiplicity_->Fill(multiplicity);
        if(has_wall_clock_time) {
            allTracksVsWallClockTime_->Fill(wall_clock_time);
        }

        auto intercept = m_detector->getLocalIntercept(track.get());

        for(auto assoc_cluster : associatedClusters) {
            if(use_closest_cluster_ && track->getClosestCluster(m_detector->getName()) != assoc_cluster) {
                continue;
            }

            double local_x_distance = intercept.X() - assoc_cluster->local().x();
            double local_y_distance = intercept.Y() - assoc_cluster->local().y();

            bool in_residual_range = true;
            if(residual_x_range_) {
                in_residual_range &= (local_x_distance >= residual_x_range_->first &&
                                      local_x_distance <= residual_x_range_->second);
            }
            if(residual_y_range_) {
                in_residual_range &= (local_y_distance >= residual_y_range_->first &&
                                      local_y_distance <= residual_y_range_->second);
            }
            if(!in_residual_range) {
                continue;
            }

            spikeCount_++;
            spikeAssociatedMultiplicity_->Fill(multiplicity);
            if(has_wall_clock_time) {
                spikeVsWallClockTime_->Fill(wall_clock_time);
            }
            if(has_trigger) {
                spikeVsTriggerID_->SetPoint(spikeVsTriggerIDPoints_++, static_cast<double>(trigger_id),
                                            static_cast<double>(spikeCount_));
            }

            treeTriggerID_ = trigger_id;
            treeWallClockTime_ = wall_clock_time;
            treeAssociatedMultiplicity_ = multiplicity;
            treeResidualX_ = local_x_distance;
            treeResidualY_ = local_y_distance;
            treeDutSeedCol_ = assoc_cluster->getSeedPixel()->column();
            treeDutSeedRow_ = assoc_cluster->getSeedPixel()->row();

            treeRefDetectorID_.clear();
            treeRefSeedCol_.clear();
            treeRefSeedRow_.clear();
            for(auto* refCluster : track->getClusters()) {
                if(refCluster->detectorID() == m_detector->getName()) {
                    continue;
                }
                treeRefDetectorID_.push_back(refCluster->detectorID());
                treeRefSeedCol_.push_back(refCluster->getSeedPixel()->column());
                treeRefSeedRow_.push_back(refCluster->getSeedPixel()->row());
            }
            tree_->Fill();
        }
    }

    return StatusCode::Success;
}

void SpikeEventDump::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    spikeVsTriggerID_->Write();
    LOG(STATUS) << spikeCount_ << " spike associations found out of " << trackCount_
               << " tracks with an associated DUT cluster on " << m_detector->getName();
}
