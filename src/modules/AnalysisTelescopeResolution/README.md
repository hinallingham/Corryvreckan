---
# SPDX-FileCopyrightText: 2017-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# AnalysisTelescopeResolution
**Maintainer**: (MALTA2 telescope analysis)
**Module Type**: *GLOBAL*
**Status**: Functional (first version, December 2026)

### Description
Per-plane intrinsic resolution of all planes, per cluster-size class, and the pointing resolution at the DUT, from
unbiased residuals. It extends the "slide method" (one common resolution for every plane, taken from the DUT) to one
resolution per plane, measured from the planes' own residuals, so that planes with other thresholds or thicknesses are
treated correctly.

For every measured plane *i* (the reference planes and the DUT) and every set *F* of reference planes (at least
`min_planes_in_fit`, never the DUT, never *i*), an unweighted straight line is fitted through the clusters of *F* (global
x–z and y–z) and the residual `cluster_i - line(z_i)` is histogrammed per axis and per cluster-size class *s* of plane *i*.
The variance *V* of a histogram is the RMS² inside median ± `residual_window`. It is modelled as

    V_i(s;F) = sigma_int,i(s)^2 + sum_{j in F} w_j(z_i;F)^2 sum_c f_j(c) sigma_int,j(c)^2 + k^2 S_i(F)

* `w_j`: weights of the straight-line prediction at `z_i` (prediction = sum_j w_j x_j), averaged over the events
* `f_j(c)`: cluster-size fractions of plane *j* in the events of this histogram
* `S_i(F) = sum_m (theta0_m c_m)^2`: multiple scattering in every plane (`material_budget`) and in the air between the first
  and the last plane (slabs of `air_slab`), Highland at `momentum`, lever arm `c_m = (z_i - z_m)_+ - sum_j w_j (z_j - z_m)_+`
* `k = scattering_scale`

This is linear in the unknowns `sigma_int,j(c)^2` and solved by weighted least squares (weights 1/δV², δV from the fourth
moment); unknowns that come out negative are fixed to 0 and the system is solved again. Because the DUT never enters a
line, the reference-plane resolutions do not depend on the DUT. The pointing resolution at the DUT for a plane set *F* is
`sum_j w_j(z_DUT;F)^2 sigma_j^2 + k^2 S`, and the DUT resolution per plane set is `sqrt(V_DUT(s;F) - pointing(F)^2)`, which
must not depend on *F* if the model is right.
The problem is solved twice, with the scattering term (`k = scattering_scale`) and without it (`k = 0`).

**Notes**
* With a single run, `k` and the plane resolutions are strongly correlated (more scattering ↔ better planes). `k` should
  come from outside, or from a joint solution of runs at different momenta with the same setup (all the information to
  do this offline is in the `measurements` tree).
* `k` scales Highland applied to the window RMS; it is not the same number as a scale of a Gaussian core.
* The z of the planes is not corrected: the slope of the residual vs the track angle (= -dz) is reported per histogram and
  a warning is printed above `slope_warning`.

### Parameters
* `momentum`: beam momentum for Highland. Default `3GeV`.
* `scattering_scale`: k. Default `1.0`.
* `residual_window`: half width of the window around the median for the RMS. Default `60um`. Several values (e.g.
  `60um, 100um, 200um, 1000um`, at most `histogram_range`): the first is the nominal one; V, δV and the outside fraction
  of every window are stored in the `measurements` tree and the model is solved with each of them (`window_scan`).
* `scattering_scale_scan`: `kmin, kmax, n`: the model is re-solved for n values of k from kmin to kmax (tree `kscan`, as
  the Python macro `resolve_telres.py`). Default: off.
* `scattering_scale_scan_max_pointing`: in the k scan, the slope of the DUT σ_int vs the pointing uses only plane sets
  with a pointing below this value. Default `15um`.
* `analytic_sigma_int`: σ of every plane for the analytic pointing (MALTA telescope paper, tree `analytic_pointing`);
  ≤ 0 = off. Default `10.5um`.
* `linear_fit_sigma_int_x`, `linear_fit_sigma_int_y`: matrix, one row per reference plane: `plane name, σ(class 1), ...,
  σ(class max_cluster_size_class)` (plain numbers in µm, e.g. from a joint multi-run solution). If given (both), the
  per-track "Linear Fit" at the DUT is computed for every used track with a DUT cluster: σ_DUT² = Σ_j w_j²
  σ_int,j(size class of plane j on this track)², w = weights of the unweighted line through all reference planes at the
  nominal DUT z, no scattering (as `telres_linear_fit_per_track.py`, but with the real cluster sizes of each track).
* `histogram_range`, `histogram_bin_width`: residual histograms. Defaults `1mm`, `1um`.
* `max_cluster_size_class`: number of cluster-size classes; the last one is "this size or larger". Default `4`.
* `min_planes_in_fit`: smallest number of planes of a line. Default `2`.
* `min_entries`: histograms with fewer entries are not used in the solution. Default `300`.
* `max_outside_fraction`: histograms with a larger fraction outside the window are not used. Default `0.05`.
* `plane_sets`: matrix of detector names, the plane sets *F* to use (default: all subsets of the reference planes).
* `pointing_sets`: matrix of detector names, plane sets for the pointing-vs-N graph (default: the N reference planes
  closest to the DUT, ties downstream first, N = `min_planes_in_fit` ... all).
* `hat_splits`: matrix of detector names; each row is a set A of reference planes for the three-cornered hat, B = the
  other reference planes. Default: every split of the reference planes into two halves.
* `kink_sets`: matrix of detector names; each row is `A... | B...` (two sets of ≥ 2 reference planes separated by `|`).
  The kink angle is slope(line B) − slope(line A). Default: the reference planes upstream of the DUT | those downstream,
  and `r_(k−1) r_k | r_k r_(k+1)` for every inner reference plane `r_k` (z order).
* `kink_range`, `kink_bin_width`: kink histograms. Defaults `10mrad`, `5urad`.
* `kink_core_nsigma`: the Gaussian core fit is iterated in mean ± this × σ. Default `2`.
* `kink_window_nsigma`: RMS² of the kink inside mean ± this × σ_core. Default `3`.
* `truth_tree`: write the per-track tree `truth` (simulation with MCParticle objects, e.g. FileReader on a
  CorryvreckanWriter file): per plane the cluster and the true crossing point (global). Default `false`.
* `slope_warning`: threshold on |residual vs angle slope| for a warning. Default `0.3mm`.
* `chi2ndof_cut`: tracks with a larger χ²/ndf are skipped; ≤ 0 = no cut. Default `-1`.
* `volume_radiation_length`, `air_slab`: radiation length of the air and slab length. Defaults `303.9m`, `5mm`.
* `residual_frame`: `global` (default) or `local` (residual in the local frame of plane *i*).

### Inputs
Tracks (with clusters on all reference planes, e.g. Tracking4D with `exclude_dut = true`) and the clusters associated to
the DUT (DUTAssociation; the closest one is used). Tracks without a DUT cluster are still used for the reference planes.

### Plots produced
* `residuals/<plane>/F_<plane indices>/{x,y}_size<s>`: residual histograms [µm]
* `hat/A_<a>_B_<b>/{x,y}_size<s>_{CA,CB,AB}`: three-cornered hat [µm], per DUT cluster-size class, all from the same
  tracks (with a DUT cluster), at the z of the DUT cluster, global frame: DUT − line(A), DUT − line(B), line(A) − line(B).
  With independent errors, sigma_edge^2 + cov(A, B) = (V_CA + V_CB − V_AB) / 2 (analysis offline).
* `kinks/A_<a>_B_<b>/{x,y}` and `{x,y}_size1`: kink angle [µrad] = slope(B) − slope(A) of unweighted lines through the
  clusters (global, measured z), all tracks and tracks with cluster size 1 on every plane of A and B.
* `kinks` (TTree, one entry per kink histogram): set name, bit masks of A and B, variant (0 all, 1 size 1), axis, n,
  Gaussian core mean, σ_core ± error, χ²/ndf of the core fit, RMS² inside the window (V_window ± δV), window, outside
  fraction, S = Highland scattering variance of the kink at k = 1 [µrad²], momentum, `a2` (per plane, (10³ a_j)²
  [µrad²/µm²]: resolution term = Σ_j a2_j σ_j²) and size fractions `f`. The kink is Σ_j a_j x_j with a = slope
  coefficients of B minus those of A; its variance is Σ_j a_j² σ_j² + Σ_m θ0_m² c_m², c_m = Σ_j a_j (z_j − z_m)_+.
  Over runs at several momenta, width² = R + M/p² separates the resolution term R from the scattering M; M / (S p²) = k²
  directly, without the plane resolutions.
* `planes` (TTree): index, name, z, x/X0, DUT flag of the planes in z order
* `measurements` (TTree, one entry per histogram): axis, measured plane, plane-set bit mask, size class, used, n, V, δV,
  outside fraction, S (k = 1), residual-vs-angle slope and error, model predictions with/without scattering, weights `w`
  (per plane) and size fractions `f` (plane × class)
* `results/{scattering,noscattering}/{x,y}/`: `sigma_int` (TH2D plane × size class), `pointing_vs_nplanes`
  (TGraphErrors), `dut_sigma_int_vs_pointing_size<s>` (TGraphErrors, one point per plane set)
* `measurements` also holds `V_windows`, `dV_windows`, `outside_windows` (one value per `residual_window`).
* `kscan` (TTree, if `scattering_scale_scan`): axis, k, χ²/ndf of the telescope rows (measured plane ≠ DUT; ndf = rows −
  free telescope parameters) and of all rows, χ², ndf, slope of the DUT σ_int (size class 1, 2) = √(V − pointing²) vs
  the pointing of the plane set, `pointing` (per pointing set) with `pointing_nplanes`, `sigma_int` (plane × class).
* `window_scan` (TTree, if more than one `residual_window`): window, variant (0: k = `scattering_scale`, 1: no
  scattering), axis, χ², ndf, used rows, `sigma_int`, `pointing`, `pointing_nplanes`.
* `analytic_pointing` (TTree): per pointing set the analytic pointing with σ = `analytic_sigma_int` for every plane,
  unweighted line at the nominal z: without scattering (= the paper's linear regression), with Highland (k = 1) and with
  k = `scattering_scale`.
* `linear_fit/` (if `linear_fit_sigma_int_*`): `sigma_dut_{x,y}` (per-track σ_DUT, 0.01 µm bins) and the tree `results`
  (axis, tracks, mean and RMS over the tracks, √⟨σ_DUT²⟩, weights `w`).

Validation against the Python macros (run 746): `macros/corry_validation/validate_C_telres.py` of the analysis template.
k scan, window moments, window solutions and the analytic pointing agree to ≤ 2e-7 µm (relative 1e-15 for χ²); the
Linear Fit √⟨σ²⟩ equals the value from the size fractions exactly, mean ± RMS agree with the Python cluster dump within
the different track selection.

### Usage
```toml
[Tracking4D]
require_detectors = "MALTA_0", "MALTA_1", "MALTA_2", "MALTA_4", "MALTA_5", "MALTA_6"
exclude_dut = true

[DUTAssociation]

[AnalysisTelescopeResolution]
momentum = 3GeV
scattering_scale = 1.3
residual_window = 60um
```
