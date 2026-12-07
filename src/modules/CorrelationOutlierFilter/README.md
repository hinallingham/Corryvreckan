---
# SPDX-FileCopyrightText: 2025 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---

# CorrelationOutlierFilter

**Maintainer**: -
**Module Type**: *GLOBAL*
**Status**: Functional

### Description

Diagnostic filter to isolate tracks whose reference-plane vs. other-plane cluster correlation lies in the non-Gaussian
tail, so that downstream modules (typically `AnalysisDUT`) only see this outlier population instead of the full track
sample. This is the inverse of a normal "keep the core" cut such as `AnalysisDUT`'s
`residual_x_range`/`residual_y_range`: here the region configured by `correlation_x_reject_range` /
`correlation_y_reject_range` is the one that gets *removed*.

The quantity compared against the configured window is the same one filled into `Tracking4D`'s
`correlationX_ref`/`correlationY_ref` histograms (reference cluster global position minus the other plane's cluster
global position, evaluated per accepted track after all `Tracking4D` cuts), recomputed here since those histograms are
private to `Tracking4D`. The window is expected to be set to the +-5 sigma envelope of a Gaussian fit performed on
those histograms from a previous run with `correlation_time_binning`/correlation histograms enabled; this module does
not perform the fit itself.

For every track, the correlation is evaluated against every non-reference plane it contains. A track is removed from
the clipboard (via `Clipboard::removeData`) if the correlation falls inside the configured window on all such planes;
it is kept if at least one axis, on at least one plane, falls outside the window. If neither `correlation_x_reject_range`
nor `correlation_y_reject_range` is set for a given axis, that axis never triggers a "kept" decision on its own.

Because this module removes tracks from the shared clipboard, any module placed after it in the same configuration
(not just `AnalysisDUT`) will only see the retained outlier tracks. Place it in a config dedicated to this outlier
study, separate from the normal analysis chain, unless that behaviour is explicitly wanted for other modules too.

### Parameters

* `correlation_x_reject_range`: `[min, max]` window, in the same global-coordinate units as `Tracking4D`'s
  `correlationX_ref` (i.e. millimetres unless a unit suffix is given). Tracks whose X correlation falls inside this
  window on every other plane are removed. At least one of `correlation_x_reject_range`/`correlation_y_reject_range`
  must be set.
* `correlation_y_reject_range`: `[min, max]` window on the Y correlation. At least one of
  `correlation_x_reject_range`/`correlation_y_reject_range` must be set.

### Plots produced

* `hSummary`: number of tracks removed vs. kept.
* `CorrelationX_ref_kept`/`CorrelationY_ref_kept` (per non-reference plane): correlation distribution of the tracks
  that were kept (i.e. the tail beyond the configured window), for visual cross-check that the filter is doing what is
  expected.

### Usage

```toml
[Tracking4D]
require_detectors = "MALTA_0", "MALTA_2"

[CorrelationOutlierFilter]
# Example: mean +-5 sigma from a Gaussian fit to Tracking4D's correlationX_ref/correlationY_ref for MALTA_2
correlation_x_reject_range = -123um, 456um
correlation_y_reject_range = -78um, 90um

[AnalysisDUT]
# Only sees the tracks that CorrelationOutlierFilter kept
```
