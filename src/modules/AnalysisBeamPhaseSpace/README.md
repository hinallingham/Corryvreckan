---
# SPDX-FileCopyrightText: 2018-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# AnalysisBeamPhaseSpace
**Maintainer**: (add name/email)
**Module Type**: *GLOBAL*
**Status**: Functional

### Description
Measures the beam phase space `H(x_mid, thetax)` and `H(y_mid, thetay)` from two outer
(non-DUT) reference planes, without the self-correlation bias that a naive
"upstream position vs. angle" measurement carries.

**Why the midpoint.** Building position and angle from the same plane's cluster leaks that
plane's measurement noise into both quantities and produces a spurious position-angle
covariance that has nothing to do with the beam:

```
x_up  = x_up^true + n_up
theta = (x_down - x_up) / d
Cov(x_up, theta)|noise = -Var(n_up) / d        # spurious apparent focusing
```

Evaluating position at the geometric midpoint of the two reference planes instead,

```
x_mid = (x_up + x_down) / 2
theta = (x_down - x_up) / d,  d = z_down - z_up

Cov(x_mid, theta)|noise = (1 / 2d) * [Var(n_down) - Var(n_up)]
```

cancels exactly when both planes have the same spatial resolution -- true here, since
`reference_up` and `reference_down` are both MALTA2 sensors with identical pixel pitch
(36.4 um). This cancellation only holds at the geometric midpoint (`f = 1/2`); evaluating
position at any other z reintroduces the spurious term. The output histograms are therefore
defined at `z_mid = (z_up + z_down) / 2`, which is logged and stored in the output ROOT file
(`z_up_mm`, `z_down_mm`, `z_mid_mm`, `d_mm`, `reference_up`, `reference_down` as `TNamed`) for
downstream back-drift to the source plane.

The fitted track angle is never used for `(x, theta)`: only the association (does a good,
non-ghost combination of clusters exist?) makes use of the track. The angle and position are
always recomputed from the raw global cluster positions of `reference_up` and
`reference_down`, since the fitted angle is contaminated by the same upstream-plane noise as
the naive measurement.

### Parameters
* `reference_up`: Name of the upstream (in z) reference plane. Required.
* `reference_down`: Name of the downstream (in z) reference plane. Required.
* `use_tracks`: If `true`, use the clipboard `Track` objects only to associate one cluster per
  reference plane (ghost rejection); the fitted track parameters themselves are not used. If
  `false`, pair clusters directly from the clipboard without tracking (nearest-neighbour pairing
  when either plane has more than one cluster in the event -- diagnostic use only). Default: `true`.
* `require_single_cluster`: If `true`, only use events where each reference plane has exactly one
  cluster. Default: `false`.
* `require_within_matrix`: If `true`, only use events where both clusters fall within the sensor
  matrix of their respective plane. Default: `true`.
* `pos_range_mm`: Half-width of the position axes, in mm. Default: `12.0`.
* `pos_bins`: Number of bins on the position axes. Default: `120`.
* `angle_range_mrad`: Half-width of the angle axes, in mrad. Default: `10.0`.
* `angle_bins`: Number of bins on the angle axes. Default: `100`.

Start with the default bin counts and check the "mean entries/bin" line this module logs at
`STATUS` level after processing (also derivable from `hPhaseSpaceX_`/`hPhaseSpaceY_`
`GetEntries()`): reduce `pos_bins`/`angle_bins` if too many bins are sparsely populated for a
smooth `TH2::GetRandom2()` draw downstream; increase them if the phase space looks
block-shaped.

### Plots produced

Payload (fed to `GetRandom2()` downstream; axes in mm and mrad):
* `hPhaseSpaceX`, `hPhaseSpaceY`: `H(x_mid, thetax)`, `H(y_mid, thetay)` at `z_mid`.

Validation of the midpoint correction:
* `hNaiveX`, `hNaiveY`: naive phase space, `x_up`/`y_up` vs. angle (self-correlated).
* `hProfNaiveX`, `hProfNaiveY`: `TProfile` of the above -- a significant slope here is the
  spurious noise-induced correlation.
* `hProfCorrX`, `hProfCorrY`: `TProfile` of `x_mid`/`y_mid` vs. angle -- the slope that
  survives is the true beam position-angle correlation. If this looks the same as
  `hProfNaive*`, the midpoint cancellation did not take effect (check that both reference
  planes really do have matching spatial resolution, and that `reference_up`/`reference_down`
  are correctly assigned).

1D projections and diagnostics:
* `hXmid`, `hYmid`: beam spot at `z_mid`.
* `hThetaX`, `hThetaY`: 1D angular distributions.
* `hBeamSpotUp`, `hBeamSpotDown`: hit maps of the two reference planes.
* `hThetaXvsThetaY`: x-theta/y-theta coupling check.
* `hMultUp`, `hMultDown`: cluster multiplicity per event on each reference plane (filled from
  the clipboard directly, independent of `use_tracks`/association, to characterise raw
  occupancy and selection effects).

### Usage
```toml
[AnalysisBeamPhaseSpace]
reference_up = "MALTA_0"
reference_down = "MALTA_2"
use_tracks = true
require_within_matrix = true
pos_range_mm = 12.0
pos_bins = 120
angle_range_mrad = 10.0
angle_bins = 100
```
