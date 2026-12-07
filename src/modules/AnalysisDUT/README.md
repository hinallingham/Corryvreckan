---
# SPDX-FileCopyrightText: 2018-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# AnalysisDUT
**Maintainer**: Simon Spannagel (<simon.spannagel@cern.ch>)  
**Module Type**: *DUT*  
**Detector Type**: *all*  
**Status**: Functional

### Description
Generic analysis module for all types of detectors. Produces a number of commonly used plots to gauge detector performance and allows to discard tracks based on their chi2/ndf value.
If a region of interest (ROI) is defined for the detector under investigation, only tracks from within this region are evaluated, all others are discarded.
Tracks going through pixels neighboring a masked pixel are ignored when `ignore_neighbors_masked` is set to `true` to avoid contamination.

### Parameters
* `time_cut_frameedge`: Parameter to discard telescope tracks at the frame edges (start and end of the current CLICpix2 frame). Defaults to `20ns`.
* `spatial_cut_sensoredge`: Parameter to discard telescope tracks at the sensor edges in fractions of pixel pitch. Defaults to `0.5`.
* `ignore_neighbors_masked`: Boolean so select whether to exclude tracks which go through neighbors of masked pixels to avoid influencing their efficiency. Defaults to `true`.
* `chi2ndof_cut`: Acceptance criterion for the maximum telescope tracks chi2/ndf, defaults to a value of `3`.
* `use_closest_cluster`: If `true` the cluster with the smallest distance to the track is used if a track has more than one associated cluster. If `false`, loop over all associated clusters. Defaults to `true`.
* `n_time_bins`: Number of bins in the time residual and correlation histograms. Defaults to `20000`.
* `time_binning`: Bin width in the time residual and correlation histograms. Defaults to `0.1ns`.
* `n_charge_bins`: Number of bins for charge in histograms. Defaults to `1000`.
* `charge_histo_range`: Axis range for charge axes in histograms. Defaults to `1000`.
* `n_raw_bins`: Number of bins for pixel raw values in histograms. Defaults to n_charge_bins if not specified.
* `raw_histo_range`: Axis range for pixel raw values axes in histograms. Defaults to charge_histo_range if not specified.
* `correlations`: If `true`, correlation plots between all (before and after applying cuts) tracks and all clusters on the DUT (i.e. associated + non-associated) are created. Defaults to `false`.
* `inpixel_bin_size`: The bin size for inpixel plots. Different bin sizes can be set for the x and y axis. Defaults to `0.5um`, `0.5um`.
* `inpixel_clustersize_bins`: Number of in-pixel bins per axis (same for x and y) for `clusterSizeDistvsxmym`, the full cluster-size distribution per in-pixel bin. Kept independent from `inpixel_bin_size` since that default (`0.5um`) would otherwise produce far too many in-pixel bins for a per-bin distribution to be practical. Defaults to `22`.
* `boxfit`: If `true`, fit the DUT residuals with a step function of width w convolved with a Gaussian of sigma s (box (x) Gauss) in `finalize`, as in the MALTA telescope paper. Defaults to `true`.
* `boxfit_width`: Width w of the step function. `0` (default) = free in the fit; a positive value (e.g. `36.4um`) fixes it. Two values (`wx, wy`) give a different width per axis.
* `boxfit_regions`: Number of chip regions (columns, rows) in which the mean residual (|r| < `boxfit_mean_window`) is subtracted before the fit (residual misalignment correction, earliest pixel's column/row). Histograms and fits are made before and after the correction. `0 0` = no correction. Defaults to `8 8`.
* `boxfit_mean_window`: Window around 0 for the region means. Defaults to `100um`.
* `boxfit_min_region_entries`: Regions with fewer entries use the overall mean (no correction). Defaults to `100`.
* `boxfit_range_min`, `boxfit_range_max`, `boxfit_nsigma`: Fit range |r - mu| < clamp(w/2 + nsigma s, range_min, range_max), iterated 4 times. Defaults to `60um`, `150um`, `4`. The constant background is free. Parameter errors are scaled by sqrt(chi2/ndf) if > 1.
* `boxfit_coretail`: If `true`, additionally fit every boxfit histogram with one box convolved with a core and a tail Gaussian (no constant), F(r) = A_core B(r; mu, s_core, w) + A_tail B(r; mu, s_tail, w), by minimising the Baker-Cousins chi2 of the binned Poisson likelihood (empty bins included) with Minuit2 from several start values (same starts and bounds as the Python macro `coretail_common.py`). Requires a fixed `boxfit_width`. Covariance = pinv(J^T J) of the deviance residuals; the core is the narrowest Gaussian. Goodness of fit: Pearson chi2 after merging neighbouring bins until the expected count is >= 5; errors scaled by sqrt(chi2/ndf) if > 1. Defaults to `false`.
* `boxfit_coretail_range`: Fit range |r - mu0| < R around the median bin mu0. Defaults to `150um`.
* `boxfit_coretail_range_var`: Other ranges for the range systematic of s_core (largest |difference| to the nominal). Defaults to `80um`.
* `boxfit_coretail_width_syst`: Uncertainty of the fixed w (one value, or one per axis); s_core is refitted with w -/+ this value and the largest |difference| is the w systematic. `0` (default) = not evaluated.
* `boxfit_coretail_ntail`: Number of tail Gaussians fitted in addition to the nominal one tail: `0` = one box (x) one Gauss (`one_gauss`), `2` = core + two tails (`two_tails`). Defaults to `0, 1` (1 is the nominal fit and always done).
* `boxfit_coretail_free_width`: Also fit core + one tail with w free (start 36 um, bounds 25-45 um; errors not scaled, as `dut_residual_w_determination.py`). Defaults to `true`.
* `boxfit_coretail_range_scan`: List of ranges R at which the nominal core + tail fit is repeated (`range_scan`). Defaults to empty.
* `boxfit_inpixel`: If `true`, measure s as a function of the track position inside the pixel PERPENDICULAR to the residual: s_x in bins of |v| (track local y from the pixel centre), s_y in bins of |u|. Only DUT clusters one column (row) wide, |r| < `boxfit_inpixel_range`, local residual track - cluster centre, the same region correction as boxfit (cluster column / row). Fit per bin: B + box (x) Gauss, chi2 with sqrt(max(N, 1)) on 1 um bins, |r - mu| < w/2 + 4 s, iterated 3 times, w fixed to the free fit of all entries and free (as `dut_s_vs_inpixel.py`). Defaults to `false`.
* `boxfit_inpixel_bins`: Number of |v| (|u|) bins between 0 and pitch / 2. Defaults to `6`.
* `boxfit_inpixel_range`: Residual window for the in-pixel study. Defaults to `150um`.
* `two_beam_dz`: If `true`, measure the z offset of the DUT from two beam components with different track angles at the same position (dut_z_from_beam_components.py): r = x_cluster - x_track(z_used) = theta_x dz + const, so per x0 slice dz = (<r>_diagonal - <r>_band) / (<theta_x>_diagonal - <theta_x>_band) (x0, theta_x and r of the associated tracks at the z of the DUT cluster, global; <r> = truncated mean, iterated +- `two_beam_truncation` around the median). dz = z_true - z_used is the weighted mean of the slices with x0 >= `two_beam_x0_min`. Defaults to `false`.
* `two_beam_diagonal_line`, `two_beam_diagonal_width`, `two_beam_mid_offset`, `two_beam_band_lines`, `two_beam_band_veto`, `two_beam_band_index`: the beam component windows, same format and meaning as `diagonal_line`, `diagonal_width`, `mid_offset`, `band_lines`, `band_veto`, `band_index` of FilterBeamComponent (the side of a band is evaluated at the x of the DUT). Defaults: widths and veto `4mrad`, no mid offset, band index `0`; the lines are required.
* `two_beam_slice`: x0 slice width. Defaults to `0.5mm`.
* `two_beam_x0_min`: slices below (beam edge) are written but not averaged. Defaults to `-6mm`.
* `two_beam_min_tracks`: tracks per component and slice. Defaults to `150`.
* `two_beam_truncation`: window of the truncated mean. Defaults to `40um`.
* `two_beam_shifts`: the residual is also evaluated with the DUT at z_used + shift (r - theta_x shift), e.g. `0mm, 1.3466mm` to test a z correction. Defaults to `0mm`.
* `residual_x_range`: Optional `[min, max]` range on the local X residual (track minus associated cluster) used to select hits for `hClusterMapAssoc_residualCut` and `hHitMapAssoc_residualCut`. If unset, the X residual is not restricted. Only takes effect if `residual_x_range` and/or `residual_y_range` is set.
* `residual_y_range`: Optional `[min, max]` range on the local Y residual, analogous to `residual_x_range`.

### Plots produced
For the DUT, the following plots are produced:

* 2D histograms:
    * Maps of the position, size, and charge/raw value of associated clusters
    * Maps of all pixels of associated clusters
    * Maps of the position of associated clusters and their pixels, restricted to hits within `residual_x_range`/`residual_y_range` (if set)
    * Maps of the in-pixel efficiencies in local/global coordinates
    * Maps of matched/non-matched track positions
    * Maps of cluster/seed charge vs. row
    * Maps of in-pixel time/spatial resolution, mean time delay
* 3D histograms:
    * `clusterSizeDistvsxmym`: full cluster-size distribution per in-pixel bin (X: in-pixel x, Y: in-pixel y, Z: cluster size, binned like `clusterSizeAssociated`) -- slice out a single in-pixel bin's distribution with `ProjectionZ(name, xbin, xbin, ybin, ybin)`.
* 1D histograms:
    * Histograms of the cluster size of associated clusters in X/Y
    * Histogram of the charge/raw values of associated clusters
    * Various histograms for track residuals and correlations for different cluster sizes
    * Histograms of pixel timestamp minus seed pixel timestamp for different cluster sizes
    * Profiles of cluster charge vs. column/row
    * `clusterSizeDistFolded/clusterSizeDist_ix<I>_iy<J>` (`I`, `J` from `1` to `inpixel_clustersize_bins`): one
      histogram per in-pixel bin, each the sum of `clusterSizeDistvsxmym`'s per-bin distribution over all bins
      related to it by the square pixel's 8-fold (D4) symmetry -- up to 8 bins, or 4 for bins on a diagonal or on
      the line connecting two opposite edge midpoints -- to boost per-bin statistics for use cases (e.g. sampling
      a position-dependent cluster size, as in Allpix Squared's `EmpiricalDigitizer`) that need a full per-bin
      distribution rather than just the mean (`npxvsxmym`). Skipped, with a warning, if the pixel pitch is not
      square.


Box (x) Gauss fit (directory `boxfit`, if `boxfit = true`):
* Histogram `earliest_pixel_tie`: clusters with more than one pixel whose earliest timestamp is shared by another pixel (`getEarliestPixel()` keeps the first one on a tie).
* Per variant (`fastest_all`, `fastest_notie`, `fastest_size1`, `fastest_size2`, `fastest_size3`, `fastest_size4plus`: DUT position = centre of the earliest pixel of the cluster; `centre_size1`: cluster centre of size-1 clusters): histograms `residual_{x,y}` and `residual_{x,y}_corrected` (track - DUT, global, 1 um bins) with the fitted function, and `region_mean_{x,y}`.
* Tree `results`: variant, axis, corrected, w_fixed, entries, A, mu, s, ds, w, dw, B, chi2, ndf, range, corr_sw (correlation of s and w).
* Tree `coretail_results` (if `boxfit_coretail`): one row per variant, axis, corrected and kind (`nominal`, `one_gauss`, `two_tails`, `free_width`, `range_scan`): ntail, w_free, entries, range, w, dw, mu, s_core, ds_core, s_tail, ds_tail, s_tail2, A_core, A_tail, f (tail area fraction), df, chi2_bc, chi2 (merged Pearson), ndf, pval, frac_out (fraction of entries outside the range), and for `nominal` s_core_range_var, syst_range, s_core_w_minus, s_core_w_plus, syst_w. The nominal fit function (`coretail_<histogram>`) is drawn on the histogram.
* Directory `inpixel` (if `boxfit_inpixel`): tree `entries` (axis, r, r_raw (before the region correction), v (perpendicular |in-pixel position|), col, row), tree `results` (axis, bin (-1 = all entries), lo, hi, w_fixed, entries, A, B, mu, s, ds, w, dw, chi2, ndf) and graphs `s_vs_inpixel_{x,y}` (w fixed).

Two-beam DUT z (directory `two_beam`, if `two_beam_dz`): tree `entries` (x0, theta_x, r, comp: 1 diagonal, 2 band), histogram `thx_vs_x0`, tree `slices` (shift, x0, nd, nb, rd, erd, rb, erb, td, tb, dz, edz, used), tree `results` (shift, dz, dz_err, chi2, ndf, dz_no_slicing, dtheta_mean, n_diag, n_band) and graph `dz_vs_x0` (first shift). Validation: `macros/corry_validation/validate_C5_two_beam_dz.py` (Python algorithm on the corry entries identical to 1e-14 mm; run 746 with the 12/4 windows: dz = -1.348 +- 0.011 mm for the DUT at z = 0, Python cluster dump -1.352 +- 0.011 mm).

Validation against the Python macros (run 746, no chi2 cut): `macros/corry_validation/validate_B_analysisdut.py` of the analysis template. The fits that reach the same minimum agree to < 0.01 um in s_core (the nominal fits to < 1e-3 um); where they differ, either both have the same Baker-Cousins chi2 (core / tail degenerate, f -> 0 or 1, low-statistics variants or small R) or Minuit2 found the lower minimum. The in-pixel s agrees with the Python fit on the same entries to < 0.005 um.

### Usage
```toml
[AnalysisDUT]
time_cut_frameedge = 50ns
chi2ndof_cut = 5.
use_closest_cluster = false
residual_x_range = -50um, 50um
```
