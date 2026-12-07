---
# SPDX-FileCopyrightText: 2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---

# SpikeEventDump

**Maintainer**: -
**Module Type**: *DUT*
**Detector Type**: *all*
**Status**: Functional

### Description

Diagnostic module to help decide whether a secondary peak ("spike") in the DUT residual distribution — away from the
main near-zero peak, as isolated by `residual_x_range`/`residual_y_range` (see [AnalysisDUT](../AnalysisDUT/README.md),
which uses the same parameter semantics) — is caused by real particles or by a correlated detector noise pattern
(e.g. a burst of digital noise shared across the readout).

For every track with at least one DUT cluster associated by `DUTAssociation`, the local residual of each associated
cluster is checked against the configured window. Associations whose residual falls inside the window are counted as
"spike associations" and recorded in three ways:

* Rate over the run: a histogram of spike associations vs. wall-clock time since run start (using the event's
  `wall_clock_time` tag, the same mechanism used by [TopupSearch](../TopupSearch/README.md); the cluster/track
  timestamp itself is *not* used since for detectors such as MALTA2 it is local to the current L1ID/trigger and does
  not accumulate over the run), and vs. hardware trigger ID. A denominator histogram of all associated tracks vs.
  wall-clock time is also produced, to normalize the spike rate against the overall track rate.
* Multiplicity: a histogram of the number of DUT clusters associated to the track, for tracks that produced a spike
  association, together with the same distribution for all associated tracks as a reference. A shift towards
  multiplicity >= 2 in the spike population suggests multiple simultaneous (noise) clusters rather than a single real
  hit.
* Raw addresses: a `TTree` (`spikeEvents`) with one entry per spike association, holding the trigger ID, wall-clock
  time, associated-cluster multiplicity, the residual, the DUT's seed-pixel (column, row), and the seed-pixel
  (column, row) of every cluster used to build the associated track (i.e. the reference-plane clusters). This allows
  checking offline whether the raw pixel addresses across planes coincide (evidence of a shared noise pattern)
  independently of the geometric alignment.

### Parameters

* `residual_x_range`: `[min, max]` window on the local X residual (`track - cluster`) defining a spike association.
  At least one of `residual_x_range`/`residual_y_range` must be set.
* `residual_y_range`: `[min, max]` window on the local Y residual. At least one of `residual_x_range`/`residual_y_range`
  must be set.
* `use_closest_cluster`: If true, only the closest associated cluster is considered per track, mirroring the
  `AnalysisDUT` parameter of the same name. Defaults to `false`.

### Plots produced

* `spikeVsWallClockTime`/`allTracksVsWallClockTime`: spike associations / all associated tracks vs. wall-clock time.
* `spikeVsTriggerID`: cumulative spike count vs. hardware trigger ID (`TGraph`, one point per spike).
* `spikeAssociatedMultiplicity`/`allAssociatedMultiplicity`: associated DUT cluster multiplicity for spike
  associations / all associated tracks.
* `spikeEvents`: `TTree` with the raw seed-pixel addresses described above.

### Usage

```toml
[SpikeEventDump]
residual_x_range = 11um, 14um
```
