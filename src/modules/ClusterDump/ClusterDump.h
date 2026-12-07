/**
 * @file
 * @brief Definition of module ClusterDump
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef CLUSTERDUMP_H
#define CLUSTERDUMP_H 1

#include "core/module/Module.hpp"
#include "objects/Cluster.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     */
    class ClusterDump : public Module {

    public:
        // Constructors and destructors
        ClusterDump(Configuration& config, std::shared_ptr<Detector> detector);
        ~ClusterDump() {}

        // Functions
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;

    private:
        std::shared_ptr<Detector> m_detector;

        // Parameters which can be set by user
        int n_events_to_dump_;
        int min_cluster_multiplicity_;

        // Running index of events seen by this module instance (independent of whether they get dumped)
        long event_number_ = 0;
        // Number of events dumped so far; stops dumping once n_events_to_dump_ is reached (unless set to -1)
        int events_dumped_ = 0;
    };
} // namespace corryvreckan
#endif // CLUSTERDUMP_H
