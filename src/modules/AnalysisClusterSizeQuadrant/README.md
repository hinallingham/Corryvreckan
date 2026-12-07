---
# SPDX-FileCopyrightText: 2018-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# AnalysisClusterSizeQuadrant
**Maintainer**: (add name/email)
**Module Type**: *DUT*
**Detector Type**: *all*
**Status**: Functional

### Description
Measures the cluster-size distribution as a function of in-pixel track position, like `AnalysisDUT`'s
`clusterSizeDistvsxmym`, and then boosts per-bin statistics by folding the in-pixel unit cell into 4
quadrants related by 90-degree rotation around the pixel centre (C4 symmetry) -- as opposed to
`AnalysisDUT`'s `foldClusterSizeDistBySymmetry()`, which uses the full 8-fold D4 symmetry (rotations
*and* the diagonal mirror reflections).

The two differ in what physical assumption they're willing to make about the pixel:

* **D4 (AnalysisDUT, 8-fold)**: assumes the in-pixel response is symmetric under both 90-degree
  rotation *and* reflection across the diagonals -- i.e. swapping the column and row directions leaves
  the charge-sharing behaviour unchanged. Gives up to an 8x statistics boost per bin.
* **C4 (this module, 4-fold)**: assumes only 90-degree rotational symmetry -- the "+"-shaped cut
  (the two axis midlines) rather than D4's "*"-shaped cut (midlines *and* diagonals). Appropriate when
  the column and row directions might genuinely have different charge-sharing behaviour (e.g. an
  asymmetric implant or routing layout) but the sensor is still invariant under a 90-degree turn. Gives
  a smaller, safer statistics boost of up to 4x per bin.

Both require a square pixel pitch, for the same reason: rotating a rectangular pixel by 90 degrees does
not map it onto itself (it swaps the pitch in x and y), so neither symmetry is physically meaningful for
a non-square sensor. Folding is skipped (with a warning) if the pitch is not square.

Unlike `AnalysisDUT`, which writes one `TH1F` per in-pixel bin into a separate directory, this module
produces a single folded `TH3F` (`clusterSizeDistvsxmymFolded`) with the same axes and binning as the
unfolded `clusterSizeDistvsxmym` -- every bin's cluster-size distribution has already been summed over
its (up to 4-bin) symmetry orbit, so any in-pixel bin's boosted distribution can still be read out with a
single `ProjectionZ(...)` call, without having to know or look up which other bins share its orbit.

In addition to cluster *size* (total pixel count), the module optionally also records cluster *shape* --
the joint distribution of `Cluster::columnWidth()` and `Cluster::rowWidth()` (the number of columns/rows
the cluster spans) per in-pixel bin, as `clusterShapeDistvsxmym`/`clusterShapeDistvsxmymFolded`. This
distinguishes, e.g., a horizontally-elongated cluster from a vertically-elongated one of the same size --
information the size-only histograms above cannot see, and which the C4 (rather than D4) folding choice
was originally motivated by (a genuine column/row asymmetry in the charge-sharing behaviour). Because a
90-degree rotation swaps the column and row directions, columnWidth and rowWidth are swapped between each
other for the two odd (90-/270-degree) rotation images before folding -- unlike cluster size, which is
rotation-invariant and needs no such swap. These are `THnSparseF` (4 axes: in-pixel x, in-pixel y,
columnWidth, rowWidth) rather than dense histograms, since the vast majority of (position, columnWidth,
rowWidth) combinations are never populated.

### Parameters
* `chi2ndof_cut`: Acceptance criterion for the maximum track chi2/ndf. Defaults to `3`.
* `disable_chi2_cut`: If `true`, disables the chi2/ndf cut entirely. Defaults to `false`.
* `spatial_cut_sensoredge`: Discards tracks intercepting within this many pixel pitches of the sensor
  edge. Defaults to `0.5`.
* `ignore_neighbors_masked`: If `true`, also discards tracks through the direct neighbours of a masked
  pixel. Defaults to `true`.
* `use_closest_cluster`: If `true`, only the closest associated cluster is used when a track has more
  than one. Defaults to `true`.
* `time_cut_frameedge`: Discards tracks whose timestamp falls within this window of the start/end of the
  current readout frame. Defaults to `20ns`.
* `inpixel_clustersize_bins`: Number of in-pixel bins per axis (same for x and y). Independent from any
  other module's in-pixel binning so this stays a manageable size regardless of how fine other in-pixel
  plots are configured elsewhere. Defaults to `22`. Also used for the in-pixel x/y axes of the cluster
  *shape* histograms below, so size and shape can be compared bin-for-bin.
* `store_cluster_shape`: If `true`, also fills and folds the cluster-shape (columnWidth/rowWidth)
  histograms described below. Defaults to `true`; set to `false` to skip them if the extra memory/CPU
  cost of the shape histograms is not needed.

### Plots produced
* `clusterSizeDistvsxmym`: `TH3F`, the raw (unfolded) cluster-size distribution vs. in-pixel position --
  same definition as `AnalysisDUT`'s histogram of the same name, for direct comparison.
* `clusterSizeDistvsxmymFolded`: `TH3F`, the same histogram after C4 (4-fold, quadrant) symmetry folding.
  This is the main product of this module.
* `clusterShapeDistvsxmym` (if `store_cluster_shape`): `THnSparseF` with axes in-pixel x, in-pixel y,
  `columnWidth`, `rowWidth` -- the raw (unfolded) joint cluster-shape distribution vs. in-pixel position.
* `clusterShapeDistvsxmymFolded` (if `store_cluster_shape`): `THnSparseF`, the same histogram after C4
  folding (with columnWidth/rowWidth swapped between the two odd-rotation orbit images, see above).

### Usage
```toml
[AnalysisClusterSizeQuadrant]
inpixel_clustersize_bins = 22
store_cluster_shape = true
```
