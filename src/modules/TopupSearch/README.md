---
# SPDX-FileCopyrightText: 2017-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# TopupSearch
**Maintainer**: -
**Module Type**: *GLOBAL*
**Detector Type**: *all*
**Status**: Functional

### Description
This module produces, for each non-`DUT` plane other than the reference plane, a 2D histogram correlating the cluster
multiplicity (number of clusters in the event) of the reference plane against the cluster multiplicity of that plane.

This is intended as a diagnostic plot to visually identify events affected by correlated multi-plane pile-up (e.g.
accelerator top-up injection): such events show up as a population away from the diagonal/low-multiplicity region that is
correlated across several planes simultaneously, as opposed to single-plane noise which only affects one axis.

In addition, for every non-`DUT` plane (including the reference), this module produces a 2D histogram of cluster
multiplicity against wall-clock time since the start of the run. Since accelerator top-up injection happens at specific
real times during a run, this is intended to make its periodicity visible directly, independently of event number. This
requires the event to carry a `wall_clock_time` tag holding the elapsed run time in seconds (currently provided by
`EventLoaderMALTA`); for setups where no such tag is present, these histograms are simply left empty. Note that this is
deliberately *not* the cluster's own timestamp: for detectors such as MALTA2, the cluster timestamp is local to the
current L1ID/trigger (on the order of tens of ns) and does not increase monotonically over the run, so it cannot show
run-wide periodicity.

Similarly, for every non-`DUT` plane (including the reference), this module also produces a `TProfile` of mean cluster
multiplicity against the event's hardware trigger ID, taken from the first entry of `Event::triggerList()`, with a
trigger ID bin width of 1. Unlike wall-clock time, this does not need any event-loader-specific tag, since trigger IDs
are a generic part of the `Event` object; it is simply not filled for events without a trigger. This is useful to
correlate multiplicity spikes with a specific hardware trigger count instead of (or in addition to) real time, e.g. to
cross-check against DAQ-side logs.

For both the wall-clock time and trigger ID trend plots, a second version suffixed `_mult2` is produced which is only
filled for events where the plane's own cluster multiplicity is 2 or higher. This makes it easier to spot
position-independent, time-independent noise (e.g. an unmasked noisy pixel firing at random times uncorrelated with
real hits) by isolating the pile-up population from the dominant single-cluster population.

This module only fills histograms; it does not reject or otherwise modify events. To actually filter events based on
cluster multiplicity, use the [FilterEvents](../FilterEvents/README.md) module (`max_clusters_per_plane`, or
`coincidence_cluster_threshold`/`min_coincident_planes` for a cut targeted at correlated multi-plane pile-up).

The module must be placed after the clustering module(s) (e.g. `ClusteringSpatial`, `Clustering4D`) in the configuration
file, since it reads clusters already placed on the clipboard.

The reference plane is the single detector marked with `role = "reference"` in the detectors file. All other detectors
without the `DUT`, `AUXILIARY` or `PASSIVE` role are compared against it individually.

### Parameters
No parameters are used by this module.

### Plots produced
For each non-DUT plane other than the reference plane, the following plot is produced:

* 2D histogram of reference plane cluster multiplicity vs. this plane's cluster multiplicity

For each non-DUT plane, including the reference, the following plots are produced:

* 2D histogram of cluster multiplicity vs. wall-clock time since run start (requires the `wall_clock_time` event tag),
  and a `_mult2` version filled only for events with cluster multiplicity #geq 2 on that plane
* `TProfile` of mean cluster multiplicity vs. hardware trigger ID (from the event's `triggerList()`), with a trigger ID
  bin width of 1, and a `_mult2` version filled only for events with cluster multiplicity #geq 2 on that plane

### Usage
```toml
[TopupSearch]
```
