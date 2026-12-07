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
* `boxfit_width`: Width w of the step function. `0` (default) = free in the fit; a positive value (e.g. `36.4um`) fixes it.
* `boxfit_regions`: Number of chip regions (columns, rows) in which the mean residual (|r| < `boxfit_mean_window`) is subtracted before the fit (residual misalignment correction, earliest pixel's column/row). Histograms and fits are made before and after the correction. `0 0` = no correction. Defaults to `8 8`.
* `boxfit_mean_window`: Window around 0 for the region means. Defaults to `100um`.
* `boxfit_min_region_entries`: Regions with fewer entries use the overall mean (no correction). Defaults to `100`.
* `boxfit_range_min`, `boxfit_range_max`, `boxfit_nsigma`: Fit range |r - mu| < clamp(w/2 + nsigma s, range_min, range_max), iterated 4 times. Defaults to `60um`, `150um`, `4`. The constant background is free. Parameter errors are scaled by sqrt(chi2/ndf) if > 1.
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

### Usage
```toml
[AnalysisDUT]
time_cut_frameedge = 50ns
chi2ndof_cut = 5.
use_closest_cluster = false
residual_x_range = -50um, 50um
```
