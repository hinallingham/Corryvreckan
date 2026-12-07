/**
 * @file
 * @brief Implementation of module RelativeTimeDistribution
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "RelativeTimeDistribution.h"

using namespace corryvreckan;

RelativeTimeDistribution::RelativeTimeDistribution(Configuration& config, std::shared_ptr<Detector> detector)
    : Module(config, detector), m_detector(detector) {

    config_.setDefault<double>("time_window", Units::get<double>(1000, "ns"));
    config_.setDefault<double>("time_binning", Units::get<double>(1, "ns"));

    time_window_ = config_.get<double>("time_window");
    time_binning_ = config_.get<double>("time_binning");
}

void RelativeTimeDistribution::initialize() {

    // No clusters are ever produced for auxiliary detectors, so no histogram is booked for them.
    if(m_detector->isAuxiliary()) {
        return;
    }

    std::string title = m_detector->getName() +
                        ": cluster time relative to trigger (all clusters);t - t_{trigger} [ns];clusters";
    relativeTimeAllClusters = new TH1F("relativeTimeAllClusters",
                                       title.c_str(),
                                       static_cast<int>(time_window_ / time_binning_),
                                       0,
                                       static_cast<double>(Units::convert(time_window_, "ns")));

    title = m_detector->getName() +
           ": cluster time relative to trigger, event cluster multiplicity #geq 2;t - t_{trigger} [ns];clusters";
    relativeTimeAllClusters_mult2 = new TH1F("relativeTimeAllClusters_mult2",
                                             title.c_str(),
                                             static_cast<int>(time_window_ / time_binning_),
                                             0,
                                             static_cast<double>(Units::convert(time_window_, "ns")));

    title = m_detector->getName() +
           ": raw pixel time relative to trigger, before clustering (all pixels);t - t_{trigger} [ns];pixels";
    relativeTimeAllPixels = new TH1F("relativeTimeAllPixels",
                                     title.c_str(),
                                     static_cast<int>(time_window_ / time_binning_),
                                     0,
                                     static_cast<double>(Units::convert(time_window_, "ns")));

    // Subdirectory for the same histogram split by exact cluster multiplicity, booked lazily in run() as new
    // multiplicity values are encountered
    cluster_multiplicity_dir_ = getROOTDirectory()->mkdir("cluster_multiplicity");
}

StatusCode RelativeTimeDistribution::run(const std::shared_ptr<Clipboard>& clipboard) {

    if(m_detector->isAuxiliary()) {
        return StatusCode::Success;
    }

    // Need the event's first trigger to define the time origin; without one there is nothing to be relative to.
    auto triggerlist = clipboard->getEvent()->triggerList();
    if(triggerlist.empty()) {
        return StatusCode::Success;
    }
    auto firsttrigger = triggerlist.begin()->first;
    auto triggerTime = clipboard->getEvent()->getTriggerTime(firsttrigger);

    // Raw pixels, before clustering, to check whether a time window around the trigger peak could be used as a
    // noise cut independently of how the clustering groups pixels.
    auto pixels = clipboard->getData<Pixel>(m_detector->getName());
    for(auto& pixel : pixels) {
        double relativePixelTime = pixel->timestamp() - triggerTime;
        relativeTimeAllPixels->Fill(static_cast<double>(Units::convert(relativePixelTime, "ns")));
    }

    auto clusters = clipboard->getData<Cluster>(m_detector->getName());

    TH1F* relativeTimeMultiplicity = nullptr;
    if(!clusters.empty()) {
        auto multiplicity = static_cast<int>(clusters.size());
        auto it = relativeTimeAllClusters_multiplicity_.find(multiplicity);
        if(it == relativeTimeAllClusters_multiplicity_.end()) {
            std::string name = "relativeTimeAllClusters_mult" + std::to_string(multiplicity);
            std::string title = m_detector->getName() +
                                ": cluster time relative to trigger, event cluster multiplicity == " +
                                std::to_string(multiplicity) + ";t - t_{trigger} [ns];clusters";
            cluster_multiplicity_dir_->cd();
            auto* hist = new TH1F(name.c_str(),
                                  title.c_str(),
                                  static_cast<int>(time_window_ / time_binning_),
                                  0,
                                  static_cast<double>(Units::convert(time_window_, "ns")));
            it = relativeTimeAllClusters_multiplicity_.emplace(multiplicity, hist).first;
        }
        relativeTimeMultiplicity = it->second;
    }

    for(auto& cluster : clusters) {
        double relativeTime = cluster->timestamp() - triggerTime;
        auto relativeTimeNs = static_cast<double>(Units::convert(relativeTime, "ns"));
        relativeTimeAllClusters->Fill(relativeTimeNs);
        relativeTimeMultiplicity->Fill(relativeTimeNs);
        if(clusters.size() >= 2) {
            relativeTimeAllClusters_mult2->Fill(relativeTimeNs);
        }
    }

    return StatusCode::Success;
}
