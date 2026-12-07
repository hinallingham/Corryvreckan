---
# SPDX-FileCopyrightText: 2017-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# RelativeTimeDistribution
**Maintainer**: -
**Module Type**: *DETECTOR*
**Detector Type**: *all*
**Status**: Functional

### Description
This module produces, for each non-auxiliary detector, a histogram of the cluster time relative to the event's first
hardware trigger (`t - t_{trigger}`), using all clusters on that plane without any selection.

Real hits caused by the particle that fired the trigger arrive after a fixed delay (set by cable length and sensor
response time), so they accumulate into a sharp peak at a specific relative time. An unmasked noisy pixel, in
contrast, fires independently of the trigger and is recorded whenever it happens to be active within the readout
window, so it is spread roughly flat across the full window. This histogram therefore allows a first, purely visual
and quantitative estimate of how much of the data is noise versus genuine hits: the area under the flat pedestal gives
the number of noise hits, the area under the peak gives the number of real hits.

In addition, the same histogram is produced restricted to events with a cluster multiplicity of 2 or higher on that
plane (`relativeTimeAllClusters_mult2`), as well as split by the exact cluster multiplicity of the event (i.e. one
histogram per number of clusters actually observed in an event, booked on demand, no upper limit), stored in the
`cluster_multiplicity` subdirectory. This makes it easier to check whether the flat noise pedestal is specifically tied
to pile-up events (multiplicity #geq 2) or present even in single-cluster events.

A further histogram (`relativeTimeAllPixels`) fills the same quantity from the raw pixels, before clustering, with no
selection. Since clustering (e.g. `time_cut_abs` in `Clustering4D`) already groups pixels by proximity in time, this
raw distribution is what determines whether a fixed time window around the trigger peak could be used as a noise cut
independently of the clustering, before any pixels have been merged into clusters.

No plots are produced for `auxiliary` devices, since they do not carry clusters or pixels. Events without a trigger
are simply not filled.

### Parameters
* `time_window`: Width of the relative-time axis, starting at the trigger time (`t = 0`). Defaults to `1000ns`.
* `time_binning`: Bin width of the relative-time axis. Defaults to `1ns`.

### Plots produced
For each non-auxiliary detector, the following plot is produced:

* 1D histogram of cluster time relative to the event's first trigger, all clusters (`relativeTimeAllClusters`)
* 1D histogram of the above, restricted to events with cluster multiplicity #geq 2 (`relativeTimeAllClusters_mult2`)
* 1D histograms of the above, split by exact event cluster multiplicity `N`
  (`cluster_multiplicity/relativeTimeAllClusters_multN`)
* 1D histogram of raw pixel time relative to the event's first trigger, before clustering, all pixels
  (`relativeTimeAllPixels`)

### Usage
```toml
[RelativeTimeDistribution]
time_window = 1000ns
time_binning = 1ns
```
