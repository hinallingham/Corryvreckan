/**
 * @file
 * @brief Definition of module FILTEREVENTS
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */
#ifndef FILTEREVENTS_H
#define FILTEREVENTS_H
#include <TH1F.h>
#include <array>
#include <vector>
#include "core/module/Module.hpp"
#include "objects/Cluster.hpp"
#include "objects/Track.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     * @brief Module to do function
     *
     * More detailed explanation of module
     */
    class FilterEvents : public Module {

    public:
        /**
         * @brief Constructor for this unique module
         * @param config Configuration object for this module as retrieved from the steering file
         * @param detectors Vector of pointers to the detectors
         */
        FilterEvents(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors);

        /**
         * @brief [Initialise this module]
         */
        void initialize() override;

        /**
         * @brief [Run the function of this module]
         */
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;

        /**
         * @brief [Finalise module]
         */
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        // Histogram with filters applied
        TH1F* hFilter_;

        std::vector<std::array<uint32_t, 2>> exclude_trigger_windows_{};
        std::optional<long unsigned> max_number_tracks_{};
        std::optional<long unsigned> min_number_tracks_{};
        std::optional<long unsigned> min_clusters_per_reference_{};
        std::optional<long unsigned> max_clusters_per_reference_{};
        std::optional<long unsigned> min_cluster_size_{};
        std::optional<long unsigned> max_cluster_size_{};
        std::optional<long unsigned> coincidence_cluster_threshold_{};
        std::optional<long unsigned> min_coincident_planes_{};
        std::optional<double> min_event_duration_{};
        std::optional<double> max_event_duration_{};
        bool filter_duts_{};

        // Top-up veto: trigger IDs (l1idC) of top-up injections, from a CSV (trigger ID, hits) with hits >= topup_min_hits,
        // each widened to [id - topup_veto_before, id + topup_veto_after]; merged and sorted
        std::vector<std::array<uint64_t, 2>> topup_veto_windows_{};

        bool only_tracks_on_dut_{};
        std::map<std::string, std::function<bool(const std::string&)>> tag_filter_funcs_{};

        /**
         * @brief Function to filter events based on trigger windows
         * @param clipboard with the current event
         * @return true if the event is within one of the trigger windows, false otherwise
         */
        bool filter_trigger_windows(const std::shared_ptr<Clipboard>& clipboard);

        /**
         * @brief Function to read the top-up CSV and build the veto windows
         */
        void load_topup_windows();

        /**
         * @brief Function to filter events close in trigger ID to a top-up
         * @param clipboard with the current event
         * @return true if a trigger ID of the event is within a top-up veto window, false otherwise
         */
        bool filter_topup(const std::shared_ptr<Clipboard>& clipboard);

        /**
         * @brief Function to filter events based on the number of tracks
         * @param clipboard with the current event
         * @return true if number of tracks is not within specified range, false otherwise
         */
        bool filter_tracks(const std::shared_ptr<Clipboard>& clipboard);

        /**
         * @brief Function to filter events based on the number of clusters on each reference plane
         * @param clipboard with the current event
         * @return true if number of clusters on one plane is not within specified range, false otherwise
         */
        bool filter_cluster(const std::shared_ptr<Clipboard>& clipboard);

        /**
         * @brief Function to filter events based on a maximum cluster size, checked on every regular
         * detector including DUTs
         * @param clipboard with the current event
         * @return true if any cluster on any (non-`Auxiliary`) detector exceeds `max_cluster_size`, false
         * otherwise
         */
        bool filter_max_cluster_size(const std::shared_ptr<Clipboard>& clipboard);

        /**
         * @brief Function to filter events based on multiple non-DUT planes being busy at the same time
         * @param clipboard with the current event
         * @return true if at least `min_coincident_planes_` planes simultaneously have a cluster count at or
         * above `coincidence_cluster_threshold_`, false otherwise
         */
        bool filter_cluster_coincidence(const std::shared_ptr<Clipboard>& clipboard);

        /**
         * @brief Function to filter events based on event duration
         * @param clipboard with the current event
         * @return true if the event duration is not within specified range, false otherwise
         */
        bool filter_event_duration(const std::shared_ptr<Clipboard>& clipboard);

        /**
         * @brief Function to load decoded tag filters
         * @param tag_filter_map map of tag filters as strings
         */
        void load_tag_filters(const std::map<std::string, std::string>& tag_filter_map);

        /**
         * @brief Function to filter events based on tag requirements
         * @param clipboard with the current event
         * @return true if tags in configuration fulfill the specified requirements, false otherwise
         */
        bool filter_tags(const std::shared_ptr<Clipboard>& clipboard);
    };

} // namespace corryvreckan
#endif // FILTEREVENTS.H
