/**
 * @file
 * @brief Implementation of module FilterEvents
 *
 * @copyright Copyright (c) 2021-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "FilterEvents.h"

#include <algorithm>
#include <fstream>
#include <sstream>

using namespace corryvreckan;

FilterEvents::FilterEvents(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors)
    : Module(config, std::move(detectors)) {}

void FilterEvents::initialize() {

    config_.setDefault<bool>("only_tracks_on_dut", false);

    // Get trigger windows as matrix from config, copy to vec<arr<2>> if requirements fulfilled
    auto exclude_trigger_windows_matrix = config_.getMatrix("exclude_trigger_windows", Matrix<uint32_t>{});
    for(auto& trigger_window : exclude_trigger_windows_matrix) {
        if(trigger_window.size() != 2) {
            throw InvalidValueError(config_,
                                    "exclude_trigger_windows",
                                    "Trigger windows may only contain two values, a lower and an upper bound");
        }
        if(trigger_window[0] > trigger_window[1]) {
            throw InvalidValueError(
                config_, "exclude_trigger_windows", "Lower bound of trigger window may not be larger than upper bound");
        }
        exclude_trigger_windows_.push_back({trigger_window[0], trigger_window[1]});
    }

    min_number_tracks_ = config_.getOptional<long unsigned>("min_tracks");
    max_number_tracks_ = config_.getOptional<long unsigned>("max_tracks");
    min_clusters_per_reference_ = config_.getOptional<long unsigned>("min_clusters_per_plane");
    max_clusters_per_reference_ = config_.getOptional<long unsigned>("max_clusters_per_plane");
    min_cluster_size_ = config_.getOptional<long unsigned>("min_cluster_size");
    max_cluster_size_ = config_.getOptional<long unsigned>("max_cluster_size");
    coincidence_cluster_threshold_ = config_.getOptional<long unsigned>("coincidence_cluster_threshold");
    min_coincident_planes_ = config_.getOptional<long unsigned>("min_coincident_planes");
    if(coincidence_cluster_threshold_.has_value() != min_coincident_planes_.has_value()) {
        throw InvalidValueError(config_,
                                coincidence_cluster_threshold_.has_value() ? "coincidence_cluster_threshold"
                                                                            : "min_coincident_planes",
                                "coincidence_cluster_threshold and min_coincident_planes must be set together");
    }
    only_tracks_on_dut_ = config_.get<bool>("only_tracks_on_dut");
    min_event_duration_ = config_.getOptional<double>("min_event_duration");
    max_event_duration_ = config_.getOptional<double>("max_event_duration");
    filter_duts_ = config_.get<bool>("filter_duts", false);
    LOG(INFO) << (filter_duts_ ? "Filtering also" : "Not filtering") << " on DUT detectors";

    if(only_tracks_on_dut_ && get_duts().size() != 1) {
        LOG(WARNING) << "Multiple DUTs in geometry, only_tracks_on_dut_ forced to true";
        only_tracks_on_dut_ = false;
    }

    if(min_coincident_planes_.has_value() && min_coincident_planes_.value() > get_regular_detectors(false).size()) {
        throw InvalidValueError(config_,
                                "min_coincident_planes",
                                "min_coincident_planes exceeds the number of non-DUT planes available; this cut could "
                                "never trigger");
    }

    load_topup_windows();

    auto tag_filters = config_.getMap<std::string, std::string>("filter_tags", std::map<std::string, std::string>{});
    load_tag_filters(tag_filters);

    hFilter_ = new TH1F("FilteredEvents", "Events filtered;events", 13, 0.5, 13.5);
    hFilter_->GetXaxis()->SetBinLabel(1, "Events");
    hFilter_->GetXaxis()->SetBinLabel(2, "Excluded trigger");
    std::string label = (only_tracks_on_dut_ ? "Too few tracks on dut " : "Too few tracks");
    hFilter_->GetXaxis()->SetBinLabel(3, label.c_str());
    label = (only_tracks_on_dut_ ? "Too many tracks on dut " : "Too many tracks");
    hFilter_->GetXaxis()->SetBinLabel(4, label.c_str());
    hFilter_->GetXaxis()->SetBinLabel(5, "Too few clusters");
    hFilter_->GetXaxis()->SetBinLabel(6, "Too many clusters");
    hFilter_->GetXaxis()->SetBinLabel(7, "Rejected by tag filter");
    hFilter_->GetXaxis()->SetBinLabel(8, "Event too short");
    hFilter_->GetXaxis()->SetBinLabel(9, "Event too long");
    hFilter_->GetXaxis()->SetBinLabel(10, "Coincident busy planes");
    hFilter_->GetXaxis()->SetBinLabel(11, "Cluster size above max_cluster_size");
    hFilter_->GetXaxis()->SetBinLabel(12, "Events passed ");
    hFilter_->GetXaxis()->SetBinLabel(13, "Top-up veto"); // after "Events passed": existing bin numbers unchanged
}

StatusCode FilterEvents::run(const std::shared_ptr<Clipboard>& clipboard) {

    hFilter_->Fill(1); // number of events
    auto status = filter_trigger_windows(clipboard) ? StatusCode::DeadTime : StatusCode::Success;
    status = filter_topup(clipboard) ? StatusCode::DeadTime : status;
    status = filter_tracks(clipboard) ? StatusCode::DeadTime : status;
    status = filter_cluster(clipboard) ? StatusCode::DeadTime : status;
    status = filter_max_cluster_size(clipboard) ? StatusCode::DeadTime : status;
    status = filter_cluster_coincidence(clipboard) ? StatusCode::DeadTime : status;
    status = filter_tags(clipboard) ? StatusCode::DeadTime : status;
    status = filter_event_duration(clipboard) ? StatusCode::DeadTime : status;

    if(status == StatusCode::Success) {
        hFilter_->Fill(12);
    }
    return status;
}

void FilterEvents::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    LOG(STATUS) << hFilter_->GetBinContent(12) << " out of " << hFilter_->GetBinContent(1) << " events passed.";
}

bool FilterEvents::filter_trigger_windows(const std::shared_ptr<Clipboard>& clipboard) {
    const auto trigger_list = clipboard->getEvent()->triggerList();
    for(auto& [trigger_window_low, trigger_window_high] : exclude_trigger_windows_) {
        for(auto& [trigger_id, trigger_ts] : trigger_list) {
            if(trigger_id >= trigger_window_low && trigger_id <= trigger_window_high) {
                hFilter_->Fill(2);
                LOG(TRACE) << "Excluding event within trigger window";
                return true;
            }
        }
    }
    return false;
}

void FilterEvents::load_topup_windows() {
    if(!config_.has("topup_csv")) {
        return;
    }
    if(!config_.has("topup_min_hits")) {
        throw MissingKeyError("topup_min_hits", config_.getName());
    }
    const auto path = config_.getPath("topup_csv", true);
    const auto min_hits = config_.get<long unsigned>("topup_min_hits");
    const auto before = config_.get<long unsigned>("topup_veto_before", 10);
    const auto after = config_.get<long unsigned>("topup_veto_after", 10);

    std::ifstream file(path);
    if(!file.is_open()) {
        throw InvalidValueError(config_, "topup_csv", "cannot open file");
    }
    std::vector<uint64_t> topups;
    std::string line;
    std::size_t n_lines = 0;
    while(std::getline(file, line)) {
        // first column trigger ID, second column number of hits; lines not starting with a number (header) are skipped
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream ss(line);
        uint64_t trigger_id = 0;
        uint64_t hits = 0;
        if(!(ss >> trigger_id >> hits)) {
            continue;
        }
        n_lines++;
        if(hits >= min_hits) {
            topups.push_back(trigger_id);
        }
    }
    if(n_lines == 0) {
        throw InvalidValueError(config_, "topup_csv", "no (trigger ID, hits) line found");
    }
    std::sort(topups.begin(), topups.end());
    for(const auto id : topups) {
        const uint64_t low = (id > before ? id - before : 0);
        const uint64_t high = id + after;
        if(!topup_veto_windows_.empty() && low <= topup_veto_windows_.back()[1] + 1) {
            topup_veto_windows_.back()[1] = std::max(topup_veto_windows_.back()[1], high);
        } else {
            topup_veto_windows_.push_back({low, high});
        }
    }
    uint64_t n_vetoed = 0;
    for(const auto& w : topup_veto_windows_) {
        n_vetoed += w[1] - w[0] + 1;
    }
    LOG(STATUS) << "Top-up veto: " << topups.size() << " of " << n_lines << " trigger IDs in " << path << " with >= "
                << min_hits << " hits, vetoing " << before << " before / " << after << " after: "
                << topup_veto_windows_.size() << " windows, " << n_vetoed << " trigger IDs";
}

bool FilterEvents::filter_topup(const std::shared_ptr<Clipboard>& clipboard) {
    if(topup_veto_windows_.empty()) {
        return false;
    }
    for(auto& [trigger_id, trigger_ts] : clipboard->getEvent()->triggerList()) {
        // first window whose upper bound is >= trigger_id
        auto it = std::lower_bound(topup_veto_windows_.begin(),
                                   topup_veto_windows_.end(),
                                   static_cast<uint64_t>(trigger_id),
                                   [](const std::array<uint64_t, 2>& w, uint64_t id) { return w[1] < id; });
        if(it != topup_veto_windows_.end() && (*it)[0] <= trigger_id) {
            hFilter_->Fill(13);
            LOG(TRACE) << "Excluding event with trigger " << trigger_id << " close to a top-up";
            return true;
        }
    }
    return false;
}

bool FilterEvents::filter_tracks(const std::shared_ptr<Clipboard>& clipboard) {
    auto tracks = clipboard->getData<Track>();
    auto num_tracks = tracks.size();

    // check how many tracks are on the dut
    if(only_tracks_on_dut_) {
        num_tracks = 0;
        for(const auto& track : tracks) {
            if(get_duts().front()->hasIntercept(track.get()))
                num_tracks++;
        }
    }

    if(max_number_tracks_.has_value() && num_tracks > max_number_tracks_.value()) {
        hFilter_->Fill(4); // too many tracks
        LOG(TRACE) << "Number of tracks above maximum";
        return true;
    } else if(min_number_tracks_.has_value() && num_tracks < min_number_tracks_.value()) {
        hFilter_->Fill(3); //  too few tracks
        LOG(TRACE) << "Number of tracks below minimum";
        return true;
    }
    return false;
}

bool FilterEvents::filter_cluster(const std::shared_ptr<Clipboard>& clipboard) {

    bool has_large_cluster = false;

    // Loop over all reference detectors
    for(auto& detector : get_regular_detectors(filter_duts_)) {
        std::string det = detector->getName();
        LOG(TRACE) << "Checking clusters for detector " << det;
        // Check if number of Clusters on plane is within acceptance
        auto clusters = clipboard->getData<Cluster>(det);
        if(max_clusters_per_reference_.has_value() && clusters.size() > max_clusters_per_reference_.value()) {
            hFilter_->Fill(6); //  too many clusters
            LOG(TRACE) << "Number of Clusters " << det << " above maximum";
            return true;
        } else if(min_clusters_per_reference_.has_value() && clusters.size() < min_clusters_per_reference_.value()) {
            hFilter_->Fill(5); //  too few clusters
            LOG(TRACE) << "Number of Clusters on " << det << " below minimum";
            return true;
        } else if(min_cluster_size_.has_value()) {
            for(const auto& cluster : clusters) {
                if(cluster->size() > min_cluster_size_) {
                    LOG(DEBUG) << "Found cluster with size above threshold: " << cluster->size();
                    has_large_cluster = true;
                }
            }
        }
    }
    // If none of the clusters is above threshold, filter the event, but only if requested.
    if(min_cluster_size_.has_value()) {
        return !has_large_cluster;
    } else {
        return false;
    }
}

bool FilterEvents::filter_max_cluster_size(const std::shared_ptr<Clipboard>& clipboard) {
    if(!max_cluster_size_.has_value()) {
        return false;
    }

    // Unlike the other cluster filters above (which follow filter_duts_), this cut always includes DUTs:
    // it selects clean, e.g. single-pixel (max_cluster_size=1), events regardless of which plane happens to
    // be marked DUT in a given geometry.
    for(auto& detector : get_regular_detectors(true)) {
        auto clusters = clipboard->getData<Cluster>(detector->getName());
        for(const auto& cluster : clusters) {
            if(cluster->size() > max_cluster_size_.value()) {
                hFilter_->Fill(11); // cluster size above max_cluster_size
                LOG(TRACE) << "Cluster size " << cluster->size() << " on " << detector->getName()
                           << " above max_cluster_size=" << max_cluster_size_.value();
                return true;
            }
        }
    }
    return false;
}

bool FilterEvents::filter_cluster_coincidence(const std::shared_ptr<Clipboard>& clipboard) {
    if(!coincidence_cluster_threshold_.has_value() || !min_coincident_planes_.has_value()) {
        return false;
    }

    std::size_t busy_planes = 0;
    for(auto& detector : get_regular_detectors(false)) {
        auto clusters = clipboard->getData<Cluster>(detector->getName());
        if(clusters.size() >= coincidence_cluster_threshold_.value()) {
            busy_planes++;
        }
    }

    if(busy_planes >= min_coincident_planes_.value()) {
        hFilter_->Fill(10); // coincident busy planes
        LOG(TRACE) << busy_planes << " planes simultaneously at or above coincidence_cluster_threshold="
                   << coincidence_cluster_threshold_.value();
        return true;
    }
    return false;
}

bool FilterEvents::filter_event_duration(const std::shared_ptr<Clipboard>& clipboard) {
    auto duration = clipboard->getEvent()->duration();
    if(max_event_duration_.has_value() && duration > max_event_duration_.value()) {
        hFilter_->Fill(9); // too long event
        LOG(TRACE) << "Event too long: " << duration << " vs max: " << max_event_duration_.value();
        return true;
    } else if(min_event_duration_.has_value() && duration < min_event_duration_.value()) {
        hFilter_->Fill(8); // too short event
        LOG(TRACE) << "Event too short: " << duration << " vs max: " << max_event_duration_.value();
        return true;
    }
    return false;
}

void FilterEvents::load_tag_filters(const std::map<std::string, std::string>& tag_filter_map) {
    for(auto& [tag_name, tag_filter] : tag_filter_map) {
        // locate range brackets if they exist
        std::size_t open_bracket_pos = tag_filter.find("[");
        std::size_t close_bracket_pos = tag_filter.find("]");
        if((open_bracket_pos != std::string::npos) && (close_bracket_pos != std::string::npos)) {
            if((open_bracket_pos != 0) || (close_bracket_pos != tag_filter.size() - 1)) {
                throw std::invalid_argument("invalid key value : range-based tag filter should start with an opening "
                                            "bracket and end with a closing bracket. Check for typos");
            }
            // found range brackets, now fetch range values
            std::vector<double> range_values = corryvreckan::split<double>(
                tag_filter.substr(open_bracket_pos + 1, close_bracket_pos - open_bracket_pos - 1), ":");
            if(range_values.size() > 2) {
                throw std::invalid_argument("invalid key value : tag range should hold two values in brackets, separated by "
                                            "a semicolon. Check for extra semicolon");
            }
            // define range-based filtering function
            double min = range_values.at(0);
            double max = range_values.at(1);
            tag_filter_funcs_[tag_name] = [min, max](const std::string& val) {
                double value = corryvreckan::from_string<double>(val);
                return !(value < min) && !(max < value);
            };
        } else {
            // define list-based filtering function
            std::vector<std::string> list = corryvreckan::split<std::string>(tag_filter, ",");
            tag_filter_funcs_[tag_name] = [list](const std::string& val) {
                return std::find(list.begin(), list.end(), val) != list.end();
            };
        }
    }
}

bool FilterEvents::filter_tags(const std::shared_ptr<Clipboard>& clipboard) {
    auto event = clipboard->getEvent();
    for(auto& [tag_name, filter_func] : tag_filter_funcs_) {
        try {
            auto tag_value = event->getTag(tag_name);
            if(tag_value.empty()) {
                hFilter_->Fill(7);
                return true;
            } else {
                bool is_tag_filter_passed = filter_func(tag_value);
                LOG(TRACE) << "Event with tag : " << tag_name << " -- value : " << tag_value << " -- "
                           << (is_tag_filter_passed ? "PASSED" : "REJETED");
                // If filter not passed, then reject (i.e. return true), otherwise check other filters
                if(!is_tag_filter_passed) {
                    hFilter_->Fill(7);
                    return true;
                }
            }
        } catch(std::out_of_range& e) {
            throw MissingKeyError(tag_name, config_.getName());
        } catch(std::invalid_argument& e) {
            throw InvalidValueError(config_, "filter_tags", e.what());
        }
    }
    return false;
}
