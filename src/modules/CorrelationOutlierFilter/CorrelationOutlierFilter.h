/**
 * @file
 * @brief Definition of module CorrelationOutlierFilter
 *
 * @copyright Copyright (c) 2025 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef CORRELATIONOUTLIERFILTER_H
#define CORRELATIONOUTLIERFILTER_H 1

#include <TH1F.h>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "core/module/Module.hpp"
#include "objects/Track.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     */
    class CorrelationOutlierFilter : public Module {

    public:
        // Constructors and destructors
        CorrelationOutlierFilter(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors);
        ~CorrelationOutlierFilter() {}

        // Functions
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        std::shared_ptr<Detector> reference_detector_;

        // "Reject window" on the reference-vs-other-plane cluster global position difference -- the same quantity as
        // Tracking4D's correlationX_ref/correlationY_ref (recomputed here, since those histograms are private to
        // Tracking4D and filled only for diagnostic purposes there). A track is removed from the clipboard if this
        // difference falls inside the configured window on every other plane; it survives (is kept for downstream
        // modules such as AnalysisDUT) as soon as at least one axis, on at least one plane, falls outside it. This is
        // the opposite of the "keep the core, drop the tail" cuts used elsewhere (e.g. AnalysisDUT's
        // residual_x_range/residual_y_range): here the tail is exactly what we want to keep, since the window is
        // meant to be set to the +-5 sigma envelope of a Gaussian fit to the correlation peak.
        std::optional<std::pair<double, double>> reject_x_range_;
        std::optional<std::pair<double, double>> reject_y_range_;

        TH1F* hSummary_;
        std::map<std::string, TH1F*> correlationX_kept_;
        std::map<std::string, TH1F*> correlationY_kept_;
    };
} // namespace corryvreckan
#endif // CORRELATIONOUTLIERFILTER_H
