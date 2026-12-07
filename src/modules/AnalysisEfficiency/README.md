---
# SPDX-FileCopyrightText: 2018-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# AnalysisEfficiency
**Maintainer**: Simon Spannagel (<simon.spannagel@cern.ch>), Jens Kroeger (<jens.kroeger@cern.ch>)
**Module Type**: *DUT*
**Detector Type**: *all*
**Status**: Functional

### Description
This module measures the efficiency of the DUT by comparing its cluster positions with the interpolated track position at the DUT.
It also comprises a range of histograms to investigate where inefficiencies might come from.

The efficiency is calculated as the fraction of tracks with associated clusters on the DUT over the the total number of tracks intersecting the DUT (or region-of-interest, if defined).
It is stored in a ROOT `TEfficiency` object (see below).
Its uncertainty is calculated using the default ROOT `TEfficiency` method which is applying a Clopper-Pearson confidence interval of one sigma.
Analogue to a Gaussian sigma, this corresponds to the central 68.3% of a binomial distribution for the given efficiency but taking into account a lower limit of 0 and an upper limit of 1.
This method is recommended by the Particle Data Group.
More information can be found in the ROOT `TEfficiency` class reference, section `ClopperPearson()` @root-tefficiency-class-ref.

### Parameters
* `time_cut_frameedge`: Parameter to discard telescope tracks at the frame edges (start and end of the current event window). Defaults to `20ns`.
* `chi2ndof_cut`: Acceptance criterion for telescope tracks, defaults to a value of `3`.
* `inpixel_bin_size`: Parameter to set the bin size of the in-pixel 2D efficiency histogram. This should be given in units of distance. Different bin sizes can be set for the x and y axis. Defaults to `1.0um`, `1.0um`.
* `inpixel_cut_edge`: Parameter to exclude tracks going within a cut-distance to the pixel edge. Effectively defines an in-pixel ROI. Different cuts can be set for the x and y axis. Defaults to `5um`, `5um`.
* `masked_pixel_distance_cut`: Distance (in pixels) to exclude tracks passing close to masked pixel. Defaults to `1`.
* `require_associated_cluster_on`: Names of detectors which are required to have an associated cluster to the telescope tracks. Detectors listed here must be marked as `role = DUT` in the detector configuration file. Only tracks satisfying this requirement are accepted for the efficiency measurement. If empty, no detector is required. Default is empty.
* `spatial_cut_sensoredge`: Parameter to discard telescope tracks at the sensor edges in fractions of pixel pitch. Defaults to `1`.
* `fake_rate_distance`: Distance cut used in the fake rate estimate. Given in units of the pixel pitch. Defaults to `2`.
* `fake_rate_method`: Method used in the fake rate estimate. The main idea is to look for clusters and hits that are far away from reconstructed tracks. Those are defined as fake, which neglects effects of tracking in-efficiency. There are two slightly different methods. The `RADIUS` method considers DUT clusters without reconstructed track in a radius of `fake_rate_distance` pixel pitches around them as fake. The `EDGE` method looks for events without tracks intercepting the DUT within its active area plus `fake_rate_distance` pixel pitches in each direction, and considers all DUT activity in these events as fake. The former method is intended for large DUTs, the latter for small ones. Defaults to `RADIUS`.
* `fake_rate_histo_range`: Specifies the maximum x-axis value for fake rate histograms. Defaults to `25`.
* `n_charge_bins`: Number of bins for pixel and cluster charge distributions. Defaults to `1000`.
* `charge_histo_range`: Maximum value for pixel and cluster charge distributions. Defaults to `1000`.
* `calculate_accidental_rate`: Enables the accidental association rate (`f_acc`) estimate described below. Defaults to `false`; none of the `accidental_*` parameters below are read unless this is `true`.
* `accidental_shift`: List of `[dx, dy]` shift vectors (e.g. `[[2mm,0mm],[-2mm,0mm],[0mm,2mm],[0mm,-2mm]]`), only used if `calculate_accidental_rate = true`. No default: an unset shift (or a `[0,0]` shift) would place the "accidental" window on top of the real track intercept and silently report the real association rate instead of `f_acc`. Using several directions makes the spread between them available as an estimate of the systematic uncertainty caused by a non-uniform beam profile.
* `accidental_window_n_sigma`: List of window half-widths, in units of the detector's spatial resolution (`n` in `n`x`sigma`), only used if `calculate_accidental_rate = true`. Defaults to `[3.0]`. To reproduce the exact same window used for the real association (e.g. for a `spatial_cut_rel = 6.0` in `[DUTAssociation]`), list `6.0` here; to scan the window width, list several values, e.g. `[3,4,5,6,7,8,9,10]`.
* `time_cut_rel`/`time_cut_abs`/`time_cut_mean`/`elliptic_cut`: Timing and shape of the accidental-rate search window, only used if `calculate_accidental_rate = true`. Same parameter names and defaults as in `[DUTAssociation]` (`time_cut_rel = 3.0` if neither is given, `elliptic_cut = true`) so the values used for the real association can be copied verbatim into this module's configuration section.

### Plots produced

For the DUT, the following plots are produced:

* 2D histograms:
  * 2D Map of in-pixel efficiency and in-pixel efficiency within in-pixel ROI
  * 2D Maps of chip efficiency in local and global coordinates, filled at the position of the track intercept point or at the position of the associated cluster center
  * 2D Map of pixel efficiency, for the full matrix, filled at the pixel (of the associated cluster) through which the track goes, constrained to an in-pixel ROI defined by `inpixel_cut_edge`.
  * 2D Maps of the position difference of a track with and without associated cluster to the previous track
  * 2D Map of the distance between track intersection and associated cluster

* 1D histograms:
  * Histogram of all single-pixel efficiencies
  * Histograms of time difference of the matched and non-matched track time to the previous track
  * Histograms of the row and column difference of the matched and non-matched track time to the previous track
  * Histograms of the time difference of a matched (non-matched) cluster to a previous hit (not matter if noise or track)
  * Distribution of cluster-track distances

* Fake rate plots (if enabled):
  * Number of fake pixels per event as histogram, map, and as function of time.
  * Number of fake clusters per event as histogram.
  * Pixel and cluster charge distributions for fake pixels and clusters.
  * Cluster size of fake clusters as histogram.

* Other:
  * Value of total efficiency as `TEfficiency` including (asymmetric) error bars (total and restricted to in-pixel ROI)
  * Efficiency as function of column and row, and vs. time

* Accidental association rate plots (if `calculate_accidental_rate = true`, in subdirectory `accidental_rate`):
  * `fAccVsWindow_dir<i>`: `f_acc` vs. window width (in sigma), one `TGraphAsymmErrors` per configured shift direction, with Clopper-Pearson error bars.
  * `fAccVsWindow_average`: `f_acc` vs. window width, averaged over all shift directions; the error bar is the standard deviation across directions (systematic spread due to non-uniform occupancy).
  * `epsilonCorrVsWindow`: the accidental-corrected efficiency `epsilon_corr = (epsilon_raw - f_acc) / (1 - f_acc)` vs. window width, using the fixed total efficiency reported above as `epsilon_raw` and the averaged `f_acc` for each window width. Plotting this against window width shows whether the raw efficiency's rise at large windows is explained by accidental associations (the corrected curve should plateau).
  * `nAccidentalVsWindow`: estimated number of tracks that were truly inefficient but counted as matched because the search window happened to catch an unrelated cluster, `f_acc x (1 - epsilon_corr) x total_tracks`, vs. window width. This is a statistical expectation value derived from `f_acc` and `epsilon_corr`, not a per-track tag — individual accidentally-matched tracks cannot be identified from `f_acc` alone.
  * `hAccidentalClusterDistance_dir<i>`: 2D distance between the shifted intercept and every DUT cluster found within the largest configured window, one histogram per shift direction. A flat distribution confirms genuinely accidental (uncorrelated) clusters; a peak indicates the shift is too small and residual correlation with the real track leaks into the estimate.

  `f_acc(n)`, `epsilon_corr(n)` and the estimated accidental-matched track count are also printed to the log at the `STATUS` level for every configured window width.

### Usage
```toml
[AnalysisEfficiency]
chi2ndof_cut = 5
```

To scan the accidental association rate `f_acc` and the resulting corrected efficiency over a range of window widths in a single run:
```toml
[AnalysisEfficiency]
calculate_accidental_rate = true
accidental_shift = [[2mm,0mm],[-2mm,0mm],[0mm,2mm],[0mm,-2mm]]
accidental_window_n_sigma = [3,4,5,6,7,8,9,10]
time_cut_rel = 3.0
elliptic_cut = true
```
[@root-tefficiency-class-ref]: https://root.cern.ch/doc/master/classTEfficiency.html#ae80c3189bac22b7ad15f57a1476ef75b
