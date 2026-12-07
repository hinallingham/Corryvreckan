/**
 * @file
 * @brief Definition of module TopupSearch
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef TOPUPSEARCH_H
#define TOPUPSEARCH_H 1

#include <TGraph.h>
#include <TH2F.h>
#include <map>
#include <string>
#include "core/module/Module.hpp"
#include "objects/Cluster.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     */
    class TopupSearch : public Module {

    public:
        // Constructors and destructors
        TopupSearch(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors);
        ~TopupSearch() {}

        // Functions
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        std::shared_ptr<Detector> reference_;

        // Cluster multiplicity correlation of the reference plane (x) against each other non-DUT plane (y)
        std::map<std::string, TH2F*> clusterMultiplicityCorrelation_;

        // Cluster multiplicity (y) vs wall-clock time since run start (x), one per non-DUT plane including reference.
        // Requires the event to carry a "wall_clock_time" tag (e.g. provided by EventLoaderMALTA); planes are simply not
        // filled if the tag is absent.
        std::map<std::string, TH2F*> multiplicityVsTime_;
        // Same as above, but only filled for events where the plane's own cluster multiplicity is >= 2.
        std::map<std::string, TH2F*> multiplicityVsTime_mult2_;

        // Cluster multiplicity (y) vs hardware trigger ID (x), one per non-DUT plane including reference. A TGraph of
        // individual (trigger ID, multiplicity) points is used instead of a histogram, since with one entry per
        // trigger a 2D histogram would either need one y-bin per trigger (wasteful) or coarser x-binning that mixes
        // multiple triggers per bin. Points are appended in run() and the graph is written out explicitly in
        // finalize(), since TGraph, unlike TH1-derived classes, does not auto-register with the ROOT directory.
        // Uses the first entry of the event's triggerList(); planes are simply not filled if no trigger is present.
        std::map<std::string, TGraph*> multiplicityVsTriggerID_;
        // Same as above, but only filled for events where the plane's own cluster multiplicity is >= 2.
        std::map<std::string, TGraph*> multiplicityVsTriggerID_mult2_;
    };
} // namespace corryvreckan
#endif // TOPUPSEARCH_H
