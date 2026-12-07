/**
 * @file
 * @brief Definition of module SpikeEventDump
 *
 * @copyright Copyright (c) 2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef SPIKEEVENTDUMP_H
#define SPIKEEVENTDUMP_H 1

#include <TGraph.h>
#include <TH1F.h>
#include <TTree.h>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "core/module/Module.hpp"
#include "objects/Track.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     */
    class SpikeEventDump : public Module {

    public:
        // Constructors and destructors
        SpikeEventDump(Configuration& config, std::shared_ptr<Detector> detector);
        ~SpikeEventDump() {}

        // Functions
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        std::shared_ptr<Detector> m_detector;

        // Definition of the "spike" residual window on this DUT, in local coordinates. Mirrors the semantics of
        // AnalysisDUT's residual_x_range/residual_y_range: a track-cluster association whose local residual falls
        // inside this window (instead of near zero) is flagged as a spike event.
        std::optional<std::pair<double, double>> residual_x_range_;
        std::optional<std::pair<double, double>> residual_y_range_;
        bool use_closest_cluster_;

        // Task B: distribution of the number of DUT clusters associated to the track, for tracks that produced at
        // least one spike association. A burst/noise origin is expected to skew this towards >=2.
        TH1F* spikeAssociatedMultiplicity_;
        // Denominator for the above: same distribution, filled for every track with >=1 associated DUT cluster,
        // regardless of residual. Lets the spike population be compared against the overall multiplicity spectrum.
        TH1F* allAssociatedMultiplicity_;

        // Task A: rate of spike associations over the run, using the wall-clock time tag (seconds since run start,
        // provided by EventLoaderMALTA - see TopupSearch for the same pattern) rather than the cluster/track
        // timestamp, since the latter is local to the current L1ID/trigger and does not accumulate over the run.
        TH1F* spikeVsWallClockTime_;
        // Denominator: rate of all associated tracks (any residual) over wall-clock time, for normalization.
        TH1F* allTracksVsWallClockTime_;
        // Same information indexed by hardware trigger ID instead of wall-clock time, in case no wall_clock_time tag
        // is present or a DAQ-log cross-check by trigger count is wanted. One point per spike/track, as in
        // TopupSearch, since a fixed-bin histogram would either need one bin per trigger or mix multiple triggers.
        TGraph* spikeVsTriggerID_;
        int spikeVsTriggerIDPoints_{0};

        // Task C: raw seed-pixel addresses for cross-plane comparison. One TTree entry per spike association: the
        // DUT's seed pixel address plus the seed pixel address of every cluster used to build the associated track
        // (i.e. the reference-plane clusters), so the raw addresses can be checked for coincidental agreement
        // (evidence of a shared noise pattern) independently of the geometric alignment.
        TTree* tree_;
        unsigned int treeTriggerID_{};
        double treeWallClockTime_{};
        int treeAssociatedMultiplicity_{};
        double treeResidualX_{};
        double treeResidualY_{};
        int treeDutSeedCol_{};
        int treeDutSeedRow_{};
        std::vector<std::string> treeRefDetectorID_;
        std::vector<int> treeRefSeedCol_;
        std::vector<int> treeRefSeedRow_;

        size_t spikeCount_{0};
        size_t trackCount_{0};
    };
} // namespace corryvreckan
#endif // SPIKEEVENTDUMP_H
