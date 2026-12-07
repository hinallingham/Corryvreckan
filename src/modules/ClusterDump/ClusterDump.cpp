/**
 * @file
 * @brief Implementation of module ClusterDump
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "ClusterDump.h"
#include <cmath>
#include <map>
#include <sstream>

using namespace corryvreckan;

ClusterDump::ClusterDump(Configuration& config, std::shared_ptr<Detector> detector)
    : Module(config, detector), m_detector(detector) {

    config_.setDefault<int>("n_events_to_dump", 10);
    config_.setDefault<int>("min_cluster_multiplicity", 2);
    n_events_to_dump_ = config_.get<int>("n_events_to_dump");
    min_cluster_multiplicity_ = config_.get<int>("min_cluster_multiplicity");
}

void ClusterDump::initialize() {
    LOG_ONCE(WARNING) << "ClusterDump module is enabled and will print raw hit and cluster information to the log";
}

StatusCode ClusterDump::run(const std::shared_ptr<Clipboard>& clipboard) {

    // No clusters are ever produced for auxiliary detectors
    if(m_detector->isAuxiliary()) {
        return StatusCode::Success;
    }

    ++event_number_;

    auto clusters = clipboard->getData<Cluster>(m_detector->getName());
    if(static_cast<int>(clusters.size()) < min_cluster_multiplicity_) {
        return StatusCode::Success;
    }

    if(n_events_to_dump_ >= 0 && events_dumped_ >= n_events_to_dump_) {
        return StatusCode::Success;
    }
    ++events_dumped_;

    // Map each pixel to the index of the cluster it ended up in, to look up cluster membership per hit below
    std::map<const Pixel*, size_t> pixel_to_cluster;
    for(size_t i = 0; i < clusters.size(); ++i) {
        for(const auto* pixel : clusters[i]->pixels()) {
            pixel_to_cluster[pixel] = i;
        }
    }

    auto pixels = clipboard->getData<Pixel>(m_detector->getName());

    std::ostringstream dump;
    dump << "Event " << event_number_ << " (" << m_detector->getName() << ", nCluster=" << clusters.size() << ")";
    for(auto& pixel : pixels) {
        // MALTA-specific: raw() carries the original bcid (see EventLoaderMALTA::decodeAndStore). winid/phase are
        // recovered from the residual of timestamp after removing the bcid contribution, using the same formula
        // (bcid * 25ns + winid * 3.125ns + phase * 0.39ns) the residual was originally built with.
        int bcid = pixel->raw();
        double residual = static_cast<double>(Units::convert(pixel->timestamp(), "ns")) - static_cast<double>(bcid) * 25.0;
        int winid = static_cast<int>(residual / 3.125);
        int phase = static_cast<int>(std::lround((residual - static_cast<double>(winid) * 3.125) / 0.39));

        dump << "\n  hit: col=" << pixel->column() << " row=" << pixel->row()
             << " timestamp=" << Units::convert(pixel->timestamp(), "ns") << "ns bcid=" << bcid << " winid=" << winid
             << " phase=" << phase << " -> ";
        auto it = pixel_to_cluster.find(pixel.get());
        if(it != pixel_to_cluster.end()) {
            dump << "cluster " << it->second;
        } else {
            dump << "unclustered";
        }
    }
    for(size_t i = 0; i < clusters.size(); ++i) {
        dump << "\n  cluster " << i << ": size=" << clusters[i]->size() << " col=" << clusters[i]->column()
             << " row=" << clusters[i]->row();
    }

    LOG(STATUS) << dump.str();

    return StatusCode::Success;
}
