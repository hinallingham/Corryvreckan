---
# SPDX-FileCopyrightText: 2017-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---

# Tracking4D

**Maintainer**: Simon Spannagel (<simon.spannagel@cern.ch>), Paul Schütze (<paul.schuetze@desy.de>)  
**Module Type**: *GLOBAL*  
**Status**: Functional

### Description

This module performs a basic tracking method.

The track finding works as follows.
All combinations of clusters in the first and the last hit detector plane are connected to form a straight line.
Clusters in further detectors are consecutively added if they are within the spatial cuts (in local coordinates) and time cuts, updating the reference track at each stage.
The DUT plane can be excluded from the track finding.

By construction, a track built from exactly two reference planes (e.g. two telescope planes with the DUT excluded) has
zero degrees of freedom: the fitted line always passes exactly through both points, so `chi2`/`chi2/ndof` is always zero
and cannot be used to reject an incorrectly paired combination when several clusters are present on both reference
planes in the same event. The optional `seed_spatial_cut_abs` (see below) addresses this specific case by cutting on the
difference in global position between the two reference clusters (`Deltax = x1 - x2`, `Deltay = y1 - y2`) instead,
using the beam direction as the discriminating information rather than track redundancy. It has no effect, and is not
needed, for setups with three or more planes actually participating in the fit, since `chi2` already discriminates
combinations there.

### Parameters

* `time_cut_rel`: Factor by which the `time_resolution` of each detector plane will be multiplied, either the `time_resolution` of the first plane in Z or the current telescope plane, whichever is largest. This calculated value is then used as the maximum time difference allowed between clusters and a track for association to the track. This allows the time cuts between different planes to be detector appropriate. By default, a relative time cut is applied. Absolute and relative time cuts are mutually exclusive. Defaults to `3.0`.
* `time_cut_abs`: Specifies an absolute value for the maximum time difference allowed between clusters and a track for association to the track. Absolute and relative time cuts are mutually exclusive. No default value.
* `spatial_cut_rel`: Factor by which the `spatial_resolution` in x and y of each detector plane will be multiplied. These calculated values are defining an ellipse which is then used as the maximum distance in the local XY plane allowed between clusters and a track for association to the track. This allows the spatial cuts between different planes to be detector appropriate. By default, a relative spatial cut is applied. Absolute and relative spatial cuts are mutually exclusive. Defaults to `3.0`.
* `spatial_cut_abs`: Specifies a set of absolute value (x and y) which defines an ellipse for the maximum spatial distance in the local XY plane between clusters and a track for association to the track. Absolute and relative spatial cuts are mutually exclusive. No default value.
* `min_hits_on_track`: Minimum number of associated clusters needed to create a track, equivalent to the minimum number of planes required for each track. Default value is `6`.
* `exclude_dut`: Boolean to choose if the DUT plane is included in the track finding. Default value is `true`.
* `exclude_from_seed`: Names of detectors which should not be used as the first detector for the creation of the straight line track seed, even if they are used in the tracking. This can be useful to build better seed tracks e.g. if the first plane in z has a much worse spatial resolution than the following tracking planes. Default is empty.
* `require_detectors`: Names of detectors which are required to have a cluster on the track. If a track does not have a cluster from all detectors listed here, it is rejected. If empty, no detector is required. Default is empty.
* `timestamp_from`: Defines the detector which provides the track timestamp. This detector is by default added to `required_detector`. If empty, the average timestamp of all clusters on the track will be used. Empty by default.
* `track_model`: Select the track model used for reconstruction. A simple line fit ignoring scattering (`straightline`) and a General-Broken-Lines (`gbl`) are currently supported. Defaults to  `straightline`.
* `exclude_auxiliary`: Switch to select whether to include or exclude auxiliary devices
* `momentum`: Set the beam momentum. Defaults to 5 GeV
* `volume_scattering`: Select if volume scattering will be taken into account - defaults to false
* `volume_radiation_length`: Define the radiation length of the volume around the telescope. Defaults to dry air with a radiation length of `304.2 m`
* `lorentz_beta`: Lorentz beta factor. For low momentum particles, it impacts the estimation of the scattering angle. Defaults to `1`.
* `particle_charge`: Particle charge number. Defaults to `1`.
* `reject_by_roi`: If true, tracks intercepting any detector outside its ROI will be rejected. Defaults to `false`.
* `unique_cluster_usage`: Only use a cluster for one track - in the case of multiple assignments, the track with the best chi2/ndof is kept. Defaults to `false`
* `max_plot_chi2`: Option to define the maximum chi2 in plots for chi2 and chi2/ndof - with an ill-aligned telescope, this is necessary for an initial alignment step. Defaults to `50.0`
* `seed_spatial_cut_abs`: Optional absolute half-width (x and y) of a window cut on the difference in global position between the two reference-plane clusters used to seed the track (`Deltax = x1 - x2`, `Deltay = y1 - y2`). Only active if set; disabled by default. Intended for setups where the track is built from exactly two reference planes, where `chi2` has zero degrees of freedom and therefore cannot discriminate between correct and incorrectly paired combinations (see description above). The window center and width should be determined beforehand from the `seedDeltaX_allPairs`/`seedDeltaY_allPairs` histograms (fit the narrow true-pair peak to get its mean and width, then choose e.g. 3-5 standard deviations). If, for a given event, more than one candidate pair passes the window and they share a cluster, there is no information available to disambiguate them, so the whole event is dropped (this count is reported via `LOG(STATUS)` at the end of the run).
* `seed_spatial_offset`: Optional center (x and y) of the `seed_spatial_cut_abs` window, i.e. the expected `Deltax`/`Deltay` for correctly paired clusters. This is generally *not* zero, since it absorbs the mean beam incidence angle and any residual alignment offset between the two reference planes. Defaults to `0um, 0um`. Only used if `seed_spatial_cut_abs` is set.
* `correlation_time_binning`: Bin width of the `CorrelationTime_ref` histograms (see below). The histogram range is fixed at +/-100ns. Defaults to `0.2ns`.

### Plots produced

The following plots are produced only once:

* Histograms of the track chi2 and track chi2/ndf
* Histogram of the clusters per track, and tracks per event
* Histograms of the track angle with respect to the X/Y-axis
* For every detector other than the reference-role (`role = "reference"`) detector, per-detector `CorrelationX_ref`/`CorrelationY_ref`/`CorrelationTime_ref` histograms: the difference between the reference detector's cluster and this detector's cluster (raw cluster position/time, not the track-fit residual), filled once per accepted track, i.e. after all cuts from this and upstream modules. `CorrelationTime_ref`'s bin width is set by `correlation_time_binning`.

If `seed_spatial_cut_abs` is set, the following diagnostic histograms are also produced, to determine the window
parameters and check for mis-pairing contamination:

* `seedDeltaX_allPairs`/`seedDeltaY_allPairs`: distribution of `Deltax`/`Deltay` for all candidate reference pairs passing the time cut, before the spatial window cut. Expected to show a narrow true-pair peak on top of a broad pedestal from mis-paired combinations. At the end of the run, two red dashed `TLine`s marking the currently configured window (`seed_spatial_offset` +/- `seed_spatial_cut_abs`) are attached, so the peak position/width can be compared visually against where the cut sits.
* `seedDeltaX_mult1`/`seedDeltaY_mult1`: the same, restricted to events with exactly one cluster on each reference plane, i.e. events with no combinatorial ambiguity at all. This is a pure true-pair template for comparison, and is automatically fit with a single Gaussian (`->Fit("gaus")`) at the end of the run; the fitted mean/sigma is what `seed_spatial_offset`/`seed_spatial_cut_abs` should be based on.
* `seedDeltaX_multGE2`/`seedDeltaY_multGE2`: the complement of the above, restricted to events with two or more clusters on either reference plane, i.e. the population where mis-pairing is actually possible. Automatically fit with a Gaussian (seeded from the `_mult1` fit) plus a constant pedestal (`gaus(0)+pol0(3)`), to separate the true-pair peak from the mis-pairing contamination and estimate the mixing fraction.
* `seedDeltaXY_allPairs`: 2D distribution of `Deltax` vs `Deltay` for all candidate pairs, showing the true-pair cluster and the broad mis-pairing background jointly. A red `TBox` marking the configured 2D window is attached at the end of the run.
* `seedEvents_accepted`/`seedEvents_ambiguous`/`seedEvents_windowFail`: number of events, versus event multiplicity (`max` of the cluster counts on the two reference planes), broken down by outcome - an accepted seed pair (track(s) built), the whole event dropped due to an ambiguous match, or no candidate pair passing the window/time cut at all. Draw these three stacked (e.g. with `THStack`) to see the loss breakdown as a function of multiplicity; `seedEvents_ambiguous` should be empty at multiplicity 1 (no combinatorics possible there), and should grow with multiplicity.

For each detector, the following plots are produced:

* Histograms of the track residual in X/Y for various cluster sizes (1-3)
* Histograms with the pointing resolution on each detector
* If `seed_spatial_cut_abs` is set: `seedClusterDistance_accepted`/`seedClusterDistance_rejected` - distribution of the distance between clusters on this plane in the same event, for events with multiplicity >= 2 on this plane, split by whether the event was accepted or dropped as ambiguous. A sharp excess at a few pixels' distance in the rejected distribution indicates cluster splitting (a clustering configuration issue) rather than genuine two-particle events; a distribution at the beam-size scale with no such excess indicates the ambiguity cut is correctly dropping genuinely unresolvable close-by two-particle events.
* If `seed_spatial_cut_abs` is set, for DUT planes only: `seedRejectedIntersects` - global intercept map of the straight line through each candidate pair belonging to an ambiguous-dropped event. Compare against the existing `global_intersect` map (accepted tracks) - if the ratio of the two maps is flat, the ambiguity cut has no effect on the efficiency map; a peak at the beam center is expected from the electron density profile and is not by itself a problem, as discussed for the position-dependence of the ambiguity cut.

### Usage

```toml
[Tracking4D]
min_hits_on_track = 4
spatial_cut_abs = 300um, 300um
time_cut_abs = 200ns
exclude_dut = true
require_detectors = "ExampleDetector_0", "ExampleDetector_1"
track_model = "straightline"
```

Two-reference-plane setup, using the seed spatial window instead of relying on `chi2` (see description above):

```toml
[Tracking4D]
min_hits_on_track = 2
require_detectors = "ExampleDetector_0", "ExampleDetector_1"
time_cut_abs = 10ns
exclude_dut = true
# determine from seedDeltaX_allPairs/seedDeltaY_allPairs first, then set these two:
seed_spatial_offset = 5um, -2um
seed_spatial_cut_abs = 100um, 100um
```
