/**
 * @file
 * @brief Definition of module RelativeTimeDistribution
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef RELATIVETIMEDISTRIBUTION_H
#define RELATIVETIMEDISTRIBUTION_H 1

#include <TDirectory.h>
#include <TH1F.h>
#include <map>
#include "core/module/Module.hpp"
#include "objects/Cluster.hpp"
#include "objects/Pixel.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     */
    class RelativeTimeDistribution : public Module {

    public:
        // Constructors and destructors
        RelativeTimeDistribution(Configuration& config, std::shared_ptr<Detector> detector);
        ~RelativeTimeDistribution() {}

        // Functions
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;

    private:
        std::shared_ptr<Detector> m_detector;

        // Cluster time relative to the event's first trigger timestamp, all clusters (no selection)
        TH1F* relativeTimeAllClusters;
        // Same as above, but only filled for events where this detector's cluster multiplicity is >= 2
        TH1F* relativeTimeAllClusters_mult2;

        // Raw pixel time relative to the event's first trigger timestamp, all pixels, filled before clustering (no
        // selection). Used to check whether a time window around the trigger peak could be used as a noise cut,
        // independently of how the clustering groups pixels.
        TH1F* relativeTimeAllPixels;

        // Same as above, split by the exact cluster multiplicity of the event on this detector, booked lazily in
        // run() as new multiplicity values are encountered
        TDirectory* cluster_multiplicity_dir_;
        std::map<int, TH1F*> relativeTimeAllClusters_multiplicity_;

        // Parameters which can be set by user
        double time_window_;
        double time_binning_;
    };
} // namespace corryvreckan
#endif // RELATIVETIMEDISTRIBUTION_H
