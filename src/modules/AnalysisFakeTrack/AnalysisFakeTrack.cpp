/**
 * @file
 * @brief Implementation of module AnalysisFakeTrack
 *
 * @copyright Copyright (c) 2026 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "AnalysisFakeTrack.h"
#include "objects/Cluster.hpp"

#include <TDirectory.h>
#include <cfloat>
#include <cmath>
#include <set>

using namespace corryvreckan;

AnalysisFakeTrack::AnalysisFakeTrack(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors)
    : Module(config, std::move(detectors)) {

    config_.setDefault<double>("spatial_cut_abs", Units::get<double>(100, "um"));
    spatial_cut_ = config_.get<double>("spatial_cut_abs");

    if(config_.has("detectors")) {
        detector_names_ = config_.getArray<std::string>("detectors");
    }
}

void AnalysisFakeTrack::initialize() {

    // Default to all non-DUT regular detectors -- the planes Tracking4D's
    // require_detectors is expected to list for the "full non-DUT coincidence" design.
    if(detector_names_.empty()) {
        for(auto& detector : get_regular_detectors(false)) {
            detector_names_.push_back(detector->getName());
        }
    }
    LOG(INFO) << "Truth-matching against " << detector_names_.size() << " detectors, spatial cut "
              << Units::display(spatial_cut_, {"um", "mm"});

    fakeTracksPerEvent_ = new TH1F("fakeTracksPerEvent", "Fake tracks per event;fake tracks;events", 21, -0.5, 20.5);
    trueTracksPerEvent_ = new TH1F("trueTracksPerEvent", "True tracks per event;true tracks;events", 21, -0.5, 20.5);
    chi2ndofTrue_ = new TH1F("chi2ndofTrue", "#chi^{2}/ndof of true tracks;#chi^{2}/ndof;tracks", 200, 0, 20);
    chi2ndofFake_ = new TH1F("chi2ndofFake", "#chi^{2}/ndof of fake tracks;#chi^{2}/ndof;tracks", 200, 0, 20);
    // Single-bin counters: efficiency = nMatchedTrueParticles_ / nTrackableParticles_
    nTrackableParticles_ =
        new TH1F("nTrackableParticles", "Beam particles with an MCParticle on every required plane;;particles", 1, 0, 1);
    nMatchedTrueParticles_ = new TH1F(
        "nMatchedTrueParticles", "Trackable particles found as a true track;;particles", 1, 0, 1);
}

int AnalysisFakeTrack::closestTrackID(const ROOT::Math::XYZPoint& position, const MCParticleVector& particles) const {
    double smallestDistance = DBL_MAX;
    int trackID = -1;
    for(auto& particle : particles) {
        ROOT::Math::XYZPoint entry = particle->getLocalStart();
        ROOT::Math::XYZPoint exit = particle->getLocalEnd();
        ROOT::Math::XYZPoint centre((entry.X() + exit.X()) / 2., (entry.Y() + exit.Y()) / 2., (entry.Z() + exit.Z()) / 2.);
        double distance = std::sqrt((centre.X() - position.X()) * (centre.X() - position.X()) +
                                     (centre.Y() - position.Y()) * (centre.Y() - position.Y()));
        if(distance < smallestDistance) {
            smallestDistance = distance;
            trackID = particle->getTrackID();
        }
    }
    if(smallestDistance > spatial_cut_) {
        return -1;
    }
    return trackID;
}

StatusCode AnalysisFakeTrack::run(const std::shared_ptr<Clipboard>& clipboard) {

    // Trackable beam particles this event: track ids with an MCParticle on every
    // required plane, independent of whether Tracking4D found a track for them.
    std::map<int, int> hitPlaneCount; // track id -> number of required planes with an MCParticle for it
    for(auto& name : detector_names_) {
        std::set<int> seen;
        for(auto& particle : clipboard->getData<MCParticle>(name)) {
            int id = particle->getTrackID();
            if(id < 0 || seen.count(id) != 0) {
                continue;
            }
            seen.insert(id);
            hitPlaneCount[id]++;
        }
    }
    std::set<int> trackableParticles;
    for(auto& entry : hitPlaneCount) {
        if(entry.second == static_cast<int>(detector_names_.size())) {
            trackableParticles.insert(entry.first);
            nTrackableParticles_->Fill(0.5);
        }
    }

    auto tracks = clipboard->getData<Track>();
    int nTrue = 0;
    int nFake = 0;
    std::set<int> matchedTrueParticles;

    for(auto& track : tracks) {
        // Only classify tracks built from exactly the required planes -- other tracks
        // (e.g. built with a different require_detectors elsewhere in the chain) are
        // not this module's concern.
        auto trackClusters = track->getClusters();
        if(trackClusters.size() != detector_names_.size()) {
            continue;
        }

        int commonTrackID = -2; // -2 = not yet assigned; -1 reserved for "no match"
        bool consistent = true;
        for(auto& cluster : trackClusters) {
            auto name = cluster->detectorID();
            auto mcParticles = clipboard->getData<MCParticle>(name);
            int id = closestTrackID(cluster->local(), mcParticles);
            if(commonTrackID == -2) {
                commonTrackID = id;
            } else if(id != commonTrackID) {
                consistent = false;
            }
        }

        bool isTrue = consistent && commonTrackID >= 0;
        if(isTrue) {
            nTrue++;
            chi2ndofTrue_->Fill(track->getChi2ndof());
            matchedTrueParticles.insert(commonTrackID);
        } else {
            nFake++;
            chi2ndofFake_->Fill(track->getChi2ndof());
        }
    }

    for(auto& id : matchedTrueParticles) {
        if(trackableParticles.count(id) != 0) {
            nMatchedTrueParticles_->Fill(0.5);
        }
    }

    fakeTracksPerEvent_->Fill(nFake);
    trueTracksPerEvent_->Fill(nTrue);

    return StatusCode::Success;
}
