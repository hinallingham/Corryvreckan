---
# SPDX-FileCopyrightText: 2017-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# FilterEvents
**Maintainer**: Lennart Huth (lennart.huth@desy.de)  
**Module Type**: *GLOBAL*  
**Status**: Work in progress  

### Description
This module allows for a filtering of events based on the number of tracks/clusters on the clipboard. If no value for the parameters is given, the filter on the parameter is inactive.
Events can be skipped based on the number of tracks and clusters per plane. The accepted cluster range is defined for all planes, that are not a `DUT` or a `Auxiliary`.
Events can also be skipped based on tag values where the tag value is either checked to be witihin a specified range, or matching at least one value of a specified list.

### Parameters

* `filter_duts`: If set to `true`, also detectors marked as DUT are included in the filtering. If set to `false`, DUT data is not considered for filtering events. Defaults to `false`
* `exclude_trigger_windows`: List of trigger windows to exclude in analysis. A trigger window is a list of a lower and a higher trigger ID bound. For example, the trigger window `[51, 99]` would ignore all events with trigger numbers between 50 and 100. Defaults to an empty list.
* `topup_csv`: CSV file of trigger IDs and hit counts (first column: trigger ID as in the event's trigger list, e.g. `l1idC` of `EventLoaderMALTA`; second column: number of hits of that trigger on one plane; lines that do not start with two numbers, like a header, are skipped). Trigger IDs with at least `topup_min_hits` hits are taken as accelerator top-up injections, and events with a trigger ID from `topup_veto_before` before to `topup_veto_after` after one of them are rejected (bin "Top-up veto" of the histogram). Relative paths are relative to the configuration file. Per default inactive.
* `topup_min_hits`: Minimum number of hits in `topup_csv` for a trigger ID to count as a top-up. Required if `topup_csv` is set; no default, since the hit distribution differs from run to run.
* `topup_veto_before`: Number of trigger IDs before a top-up that are rejected as well. Defaults to `10`.
* `topup_veto_after`: Number of trigger IDs after a top-up that are rejected as well. Defaults to `10`.
* `min_tracks`: Minimum number of tracks to continue analyzing event. Per default inactive.
* `max_tracks`: Maximum number of tracks to continue analyzing event. Per default inactive.
* `only_tracks_on_dut`: Apply the `min_tracks` and `max_tracks` cut only on tracks that intersect the DUT. If more than one DUT is defined in the geometry,the bool is set to its default. Defaults to `false`
* `min_clusters_per_plane`: Minimum number of clusters on each plane to continue analyzing event. Planes of type `auxiliary` are excluded in this cut. Per default inactive.
* `max_clusters_per_plane`: Maximum number of clusters on each plane to continue analyzing event. Planes of type `auxiliary` are excluded in this cut. Per default inactive.
* `min_cluster_size`: Requires a minimum cluster size on any of the filtered planes for the event to pass.
* `max_cluster_size`: Rejects the event if any cluster, on any regular (non-`Auxiliary`) plane -- including `DUT`s, regardless of `filter_duts` -- exceeds this size. Set to `1` to keep only events where every cluster on every plane is a single pixel. Per default inactive.
* `coincidence_cluster_threshold`: Per-plane cluster count at or above which a non-`DUT`, non-`Auxiliary` plane is considered "busy" for the purpose of the coincidence cut below. Must be set together with `min_coincident_planes`. Per default inactive.
* `min_coincident_planes`: Minimum number of non-`DUT` planes that must simultaneously be "busy" (see `coincidence_cluster_threshold`) for the event to be rejected. Unlike `max_clusters_per_plane`, which rejects an event if *any single* plane exceeds its limit, this requires *multiple* planes to be busy at the same time, which is useful to reject pile-up events (e.g. accelerator top-up injection) affecting the whole telescope without discarding events where only one plane happens to be noisy. Must be set together with `coincidence_cluster_threshold`. Per default inactive. Throws a configuration error at startup if set higher than the number of available non-DUT planes.
* `filter_tags` : List of tag value requirements to be fulfilled to continue analyzing event. The list of tag-filter pairs should be enclosed in global pair of brackets `[ list_of_tag_filter_pairs ]`. Each individual tag-filter pair should be enclosed in local pair of square brackets `[]`, and each element enclosed in a pair of quotes `""` (ie : `["tag_name", "tag_filter"]`). If the tag filter is to be a range of values (casted to `double` type) the minimum and maximum values should be enclosed in a pair of squared brackets `[]` and separated by a semicolomn `:` (ie : `["tag_name", "[value_min:value_max]"]`). If the tag filter is to be a list of values, the values should separated by a comma `,` (ie : `["tag_name", "value1,value2,...,valueN"]`). For range-based filtering, the values are compared as doubles and events with tag values outside the range are not processed. For list-based filtering, the values are compared as strings and events with tag values different from the listed ones are not processed.
* `min_event_duration`: Minimal event length to continue analyzing the event. Per default inactive.
* `max_event_duration`: Maximal event length to continue analyzing the event. Per default inactive.

### Plots produced
* 1D histogram of the events filtered by a certain parameter and the total number of filtered events. The top-up veto is the last bin (13), after "Events passed", so the earlier bin numbers are unchanged.

### Usage
```toml
[FilterEvents]
exclude_trigger_windows = [[0, 100], [2600, 2600]]
min_tracks = 0
max_tracks = 10
min_clusters_per_plane = 0
max_clusters_per_plane = 100
coincidence_cluster_threshold = 2
min_coincident_planes = 2
min_event_duration = 0ns
max_event_duration = 50ns
max_cluster_size = 1
topup_csv = "hitsPerEvent_l1idC_plane1.csv"
topup_min_hits = 20
topup_veto_before = 10
topup_veto_after = 10
```
