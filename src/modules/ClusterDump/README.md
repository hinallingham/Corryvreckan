---
# SPDX-FileCopyrightText: 2017-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# ClusterDump
**Maintainer**: -
**Module Type**: *DETECTOR*
**Detector Type**: *all*
**Status**: Functional

### Description
This module is a debugging aid: for events where a detector's own cluster multiplicity is at or above
`min_cluster_multiplicity`, it prints the raw hit-level information (column, row, timestamp) together with the cluster
each hit ended up in, plus a summary line per cluster (size, local centroid), to the log at `STATUS` level. This is
intended to let the raw information behind a high-multiplicity event be inspected directly, e.g. to check clustering
behaviour on real data by eye.

Only hits that made it onto the clipboard as `Pixel` objects for this detector are shown; upstream event loaders may
already have discarded hits (e.g. `EventLoaderMALTA` drops entries with `isDuplicate == 1` before they ever reach the
clipboard). No plots are produced for `auxiliary` devices, since they do not carry clusters. Not all event loaders
provide a genuine charge-equivalent (`ToT`/`ADC`) value on the `Pixel` object; `timestamp` is always printed since it
is guaranteed to be meaningful across detector types.

For MALTA detectors specifically (see the `EventLoaderMALTA` README for the field semantics involved), the hit line
also prints `bcid` (read directly from `Pixel::raw()`) and `winid`/`phase` (recovered from the residual of `timestamp`
after removing the `bcid` contribution). This assumes the standard MALTA encoding `timestamp = bcid * 25ns +
winid * 3.125ns + phase * 0.39ns`; for other detector types these two numbers are not meaningful and should be
ignored.

The module must be placed after the clustering module (e.g. `Clustering4D`, `ClusteringSpatial`) in the configuration
file, since it reads clusters already placed on the clipboard.

### Parameters
* `n_events_to_dump`: Number of qualifying events (see `min_cluster_multiplicity`) to dump before the module stops
  printing. Set to `-1` for no limit. Defaults to `10`.
* `min_cluster_multiplicity`: Minimum cluster multiplicity (on this detector) an event must have to be dumped.
  Defaults to `2`.

### Plots produced
None. This module only writes to the log.

### Usage
```toml
[ClusterDump]
n_events_to_dump = 10
min_cluster_multiplicity = 2
```

Example output for one event:
```
Event 12345 (MALTA_0, nCluster=2)
  hit: col=120 row=45 timestamp=2552ns bcid=102 winid=0 phase=0 -> cluster 0
  hit: col=121 row=45 timestamp=2552ns bcid=102 winid=0 phase=0 -> cluster 0
  hit: col=200 row=310 timestamp=2575ns bcid=103 winid=0 phase=0 -> cluster 1
  cluster 0: size=2 col=120.5 row=45
  cluster 1: size=1 col=200 row=310
```
