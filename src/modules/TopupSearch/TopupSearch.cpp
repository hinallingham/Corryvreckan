/**
 * @file
 * @brief Implementation of module TopupSearch
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "TopupSearch.h"
#include "core/utils/text.h"

using namespace corryvreckan;

TopupSearch::TopupSearch(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors)
    : Module(config, std::move(detectors)) {}

void TopupSearch::initialize() {

    reference_ = get_reference();

    for(auto& detector : get_regular_detectors(false)) {
        auto detectorID = detector->getName();

        // Trend plot: multiplicity vs wall-clock time, for every regular plane including the reference.
        // The time axis range is not known ahead of time, so start small and let ROOT auto-extend it.
        std::string trend_title = detectorID + " cluster multiplicity vs wall-clock time;wall-clock time [s];" +
                                  detectorID + " cluster multiplicity;events";
        auto* trend = new TH2F(
            ("multiplicityVsTime_" + detectorID).c_str(), trend_title.c_str(), 200, 0, 200, 50, -0.5, 49.5);
        trend->SetCanExtend(TH1::kXaxis);
        multiplicityVsTime_[detectorID] = trend;

        std::string trend_mult2_title = detectorID +
                                        " cluster multiplicity vs wall-clock time (cluster multiplicity #geq 2);"
                                        "wall-clock time [s];" +
                                        detectorID + " cluster multiplicity;events";
        auto* trend_mult2 = new TH2F(
            ("multiplicityVsTime_mult2_" + detectorID).c_str(), trend_mult2_title.c_str(), 200, 0, 200, 50, -0.5, 49.5);
        trend_mult2->SetCanExtend(TH1::kXaxis);
        multiplicityVsTime_mult2_[detectorID] = trend_mult2;

        // Trend plot: multiplicity vs hardware trigger ID, one point per trigger.
        auto* trigger_trend = new TGraph();
        trigger_trend->SetName(("multiplicityVsTriggerID_" + detectorID).c_str());
        trigger_trend->SetTitle(
            (detectorID + " cluster multiplicity vs trigger ID;trigger ID;" + detectorID + " cluster multiplicity")
                .c_str());
        trigger_trend->SetMarkerStyle(20);
        trigger_trend->SetMarkerSize(0.3);
        multiplicityVsTriggerID_[detectorID] = trigger_trend;

        auto* trigger_trend_mult2 = new TGraph();
        trigger_trend_mult2->SetName(("multiplicityVsTriggerID_mult2_" + detectorID).c_str());
        trigger_trend_mult2->SetTitle((detectorID +
                                       " cluster multiplicity vs trigger ID (cluster multiplicity #geq 2);trigger ID;" +
                                       detectorID + " cluster multiplicity")
                                          .c_str());
        trigger_trend_mult2->SetMarkerStyle(20);
        trigger_trend_mult2->SetMarkerSize(0.3);
        multiplicityVsTriggerID_mult2_[detectorID] = trigger_trend_mult2;

        if(detector == reference_) {
            continue;
        }

        // Correlation plot: reference plane multiplicity (x) vs this plane's multiplicity (y)
        std::string title = reference_->getName() + " vs " + detectorID +
                            " cluster multiplicity;" + reference_->getName() + " cluster multiplicity;" + detectorID +
                            " cluster multiplicity;events";
        clusterMultiplicityCorrelation_[detectorID] = new TH2F(
            ("clusterMultiplicityCorrelation_" + detectorID).c_str(), title.c_str(), 50, -0.5, 49.5, 50, -0.5, 49.5);
    }
}

StatusCode TopupSearch::run(const std::shared_ptr<Clipboard>& clipboard) {

    auto referenceMultiplicity = static_cast<double>(clipboard->getData<Cluster>(reference_->getName()).size());

    for(auto& [detectorID, histogram] : clusterMultiplicityCorrelation_) {
        auto multiplicity = static_cast<double>(clipboard->getData<Cluster>(detectorID).size());
        histogram->Fill(referenceMultiplicity, multiplicity);
    }

    auto wall_clock_tag = clipboard->getEvent()->getTag("wall_clock_time");
    if(!wall_clock_tag.empty()) {
        auto wall_clock_time = corryvreckan::from_string<double>(wall_clock_tag);
        for(auto& [detectorID, histogram] : multiplicityVsTime_) {
            auto multiplicity = static_cast<double>(clipboard->getData<Cluster>(detectorID).size());
            histogram->Fill(wall_clock_time, multiplicity);
            if(multiplicity >= 2) {
                multiplicityVsTime_mult2_[detectorID]->Fill(wall_clock_time, multiplicity);
            }
        }
    }

    auto triggers = clipboard->getEvent()->triggerList();
    if(!triggers.empty()) {
        auto triggerID = static_cast<double>(triggers.begin()->first);
        for(auto& [detectorID, graph] : multiplicityVsTriggerID_) {
            auto multiplicity = static_cast<double>(clipboard->getData<Cluster>(detectorID).size());
            graph->SetPoint(graph->GetN(), triggerID, multiplicity);
            if(multiplicity >= 2) {
                auto* graph_mult2 = multiplicityVsTriggerID_mult2_[detectorID];
                graph_mult2->SetPoint(graph_mult2->GetN(), triggerID, multiplicity);
            }
        }
    }

    return StatusCode::Success;
}

void TopupSearch::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    for(auto& [detectorID, graph] : multiplicityVsTriggerID_) {
        graph->Write();
    }
    for(auto& [detectorID, graph] : multiplicityVsTriggerID_mult2_) {
        graph->Write();
    }
}
