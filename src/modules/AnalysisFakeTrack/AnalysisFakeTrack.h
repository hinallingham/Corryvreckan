/**
 * @file
 * @brief Definition of module AnalysisFakeTrack
 *
 * @copyright Copyright (c) 2026 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef AnalysisFakeTrack_H
#define AnalysisFakeTrack_H 1

#include <TH1F.h>
#include <string>
#include <vector>

#include "core/module/Module.hpp"
#include "objects/MCParticle.hpp"
#include "objects/Track.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     * @brief Classifies Tracking4D tracks as truth-matched ("true") or combinatorial
     * ("fake"), for the topup fake-track-rate study (Topup Simulation 研究計画, item 1).
     *
     * A track is classified using the per-event MCTrack id that CorryvreckanWriterModule
     * embeds in MCParticle -- not MCParticle::getID() (the PDG code, degenerate for a
     * beam of identical particles). On each of `detectors`, the closest MCParticle to
     * the track's cluster (within `spatial_cut_abs`) is looked up; the track is "true"
     * only if every plane's closest match resolves to the same track id, "fake"
     * otherwise (including when any plane has no match within the cut).
     *
     * Efficiency is computed against beam particles that have an MCParticle on every
     * one of `detectors` (i.e. were in principle trackable), independent of whether
     * Tracking4D actually produced a track for them.
     */
    class AnalysisFakeTrack : public Module {

    public:
        AnalysisFakeTrack(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors);

        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;

    private:
        // track id of the closest MCParticle to `position` (local coordinates) among
        // `particles`, or -1 if none exist or the closest one is beyond spatial_cut_.
        int closestTrackID(const ROOT::Math::XYZPoint& position, const MCParticleVector& particles) const;

        std::vector<std::string> detector_names_;
        double spatial_cut_;

        TH1F* fakeTracksPerEvent_{};
        TH1F* trueTracksPerEvent_{};
        TH1F* chi2ndofTrue_{};
        TH1F* chi2ndofFake_{};
        TH1F* nTrackableParticles_{};
        TH1F* nMatchedTrueParticles_{};
    };
} // namespace corryvreckan
#endif // AnalysisFakeTrack_H
