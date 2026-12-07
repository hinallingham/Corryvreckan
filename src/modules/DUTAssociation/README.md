---
# SPDX-FileCopyrightText: 2018-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# DUTAssociation
**Maintainer**: Simon Spannagel (<simon.spannagel@cern.ch>)  
**Module Type**: *DUT*  
**Detector Type**: *all*  
**Status**: Functional

### Description
Module to establish an association between clusters on a DUT plane and a reference track.
The association allows for cuts in position and time.
For the spatial cut, two options are implemented which can be chosen using `use_cluster_centre`.

By default, the distance of the closest pixel of a cluster to the track intercept is compared to the spatial cut in local coordinates.
If larger than the cut, the cluster is not associated to the track.
This option can be chosen, e.g. for an efficiency analysis, when the cluster center might be pulled away from the track intercept by a delta electron in the silicon.
The other option is to compare the distance between the cluster center and the track intercept to the spatial cut (also in local coordinates).

### Parameters
* `spatial_cut_rel`: Factor by which the `spatial_resolution` in X and Y of each detector plane will be multiplied. These calculated value are defining an ellipse which is then used as the maximum distance in the XY plane allowed between clusters and a track for association to the track. By default, a relative spatial cut is applied. Absolute and relative spatial cuts are mutually exclusive. Defaults to `3.0`.
* `spatial_cut_abs`: Specifies a set of absolute value (X and Y) which defines an ellipse for the maximum spatial distance in the XY plane between clusters and a track for association to the track. Absolute and relative spatial cuts are mutually exclusive. No default value.
* `elliptic_cut`: If set true, the spatial cuts define an ellipse, otherwise they define a rectangle. Defaults to `true`.
* `time_cut_rel`: Number of standard deviations the `time_resolution` of the detector plane will be multiplied by. This value is then used as the maximum time difference allowed between a DUT cluster and track for association. By default, a relative time cut is applied. Absolute and relative time cuts are mutually exclusive. Defaults to `3.0`.
* `time_cut_abs`: Specifies an absolute value for the maximum time difference allowed between DUT cluster and track for association. Absolute and relative time cuts are mutually exclusive. No default value.
* `time_cut_mean`: Centre of the time window, i.e. the expected `t_track - t_cluster` (same sign as `residualsTime` in `AnalysisDUT`). A cluster is associated only if `|(t_track - t_cluster) - time_cut_mean|` is not larger than the time cut (`time_cut_abs`, or `time_cut_rel` x `time_resolution`), so a DUT with a constant time offset can use a window centred on its offset instead of on zero. Defaults to `0`, which is the original symmetric cut.
* `use_cluster_centre`: If set true, the cluster centre will be compared to the track position for the spatial cut. If false, the nearest pixel in the cluster will be used. Defaults to `false`.
* `charge_cut`: Minimum cluster charge to associate a cluster to the DUT. Defaults to 0.0.

### Plots produced

For the DUT, the following plots are produced:

* Histograms of the distance in X/Y from the cluster to the pixel closest to the track for various cluster sizes
* Histogram of the number of associated clusters per track
* Histogram of the number of clusters discarded by a given cut
* 2D Histogram with the distance between a track and all DUT clusters of the event (`hDist_trackCluster_2D`), covering the full sensor at coarse binning, and a zoomed-in version around the configured spatial cut (`hDist_trackCluster_2D_fine`, range +/- 3x `spatial_cut`, 200 bins per axis) to judge whether the distribution flattens out beyond the cut (accidental background) or still shows a real tail (residual/resolution effect)
* Hit map, in pixel column/row, of clusters associated to a track (`hClusterHitMap`)
* Hit map, in pixel column/row, of the individual pixels belonging to clusters associated to a track (`hPixelHitMap`)

### Usage
```toml
[DUTAssociation]
spatial_cut = 100um, 50um
time_cut_rel = 3.0
use_cluster_centre = false

```
