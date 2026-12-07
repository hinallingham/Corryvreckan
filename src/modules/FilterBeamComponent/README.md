---
# SPDX-FileCopyrightText: 2017-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# FilterBeamComponent
**Maintainer**: (local addition)
**Module Type**: *GLOBAL*
**Status**: Functional

### Description
Keeps only the tracks of one beam component and removes all other tracks from the clipboard, so that all following
modules (`DUTAssociation`, `AnalysisDUT`, `AnalysisEfficiency`, ...) only see the tracks of that component.
Place it right after the tracking module.

The beam components are separated in the plane of the track position `x0` and the track angle `theta_x`:
* `x0`: global x of the intercept of the track with the `reference` detector plane,
* `theta_x = dx/dz` of the track.

Two kinds of components are known:
* a **diagonal band**, `theta_x = a + b * x0` (position and angle strongly correlated), and
* one or more **horizontal bands**, `theta_x = A + B * x0` with a small slope `B`.

Selection (the same definition as `plot_beam_band_windows.py` / `plot_dut_residual_upstream3_bands.py`):
* `component = "diagonal"`: `|theta_x - (a + b x0)| < diagonal_width`, and, if `mid_offset` is given, more than
  `mid_offset` away from every band line on the side of the diagonal band.
  The side of each band is taken at the x position of the reference plane.
* `component = "band"`: `|theta_x - (A + B x0)| < H` for the band `band_index`, and `|theta_x - (a + b x0)| > band_veto`.
* `component = "all"`: no track is removed (histograms only).

The window values are determined outside of Corryvreckan (e.g. with `plot_beam_band_windows.py`).

### Parameters
* `reference`: detector whose plane defines `x0`, `y0`. Required.
* `component`: `"all"`, `"diagonal"` or `"band"`. Default `"all"`.
* `diagonal_line`: `a, b` of the diagonal band, e.g. `1.27mrad, 0.668mrad/mm`. Required unless `component = "all"`.
* `diagonal_width`: half width `W` of the diagonal band window. Default `4mrad`.
* `mid_offset`: minimum distance `M` of a diagonal-band track from every band line. Not applied if not given.
* `band_lines`: matrix of bands, one row `A, B, H` per band, e.g. `[[-4.71mrad, 0.2267mrad/mm, 2mrad]]`.
  Required for `component = "band"`.
* `band_veto`: minimum distance `V` of a band track from the diagonal line. Default `4mrad`.
* `band_index`: which row of `band_lines` is kept for `component = "band"`. Default `0`.

### Plots produced
* `hTracks`: tracks in / kept
* `hThxVsX0_all`, `hThxVsX0_kept`: `theta_x` [mrad] vs `x0` [mm], all and kept tracks
* `hThyVsY0_all`, `hThyVsY0_kept`: `theta_y` [mrad] vs `y0` [mm], all and kept tracks
* `hThx_all`, `hThx_kept`: `theta_x` [mrad]
* `hDistDiagonal_all`: `theta_x` - diagonal line [mrad] (if `diagonal_line` is given)

### Workflow (MALTA2 telescope, AnalysisTemplate/Telescope/macros)
The windows are determined in Python from the data. This module only applies them.
1. Run the analysis config once with `component = "all"`. This changes no result. The cluster dump
   (`output/standard/run<N>/cutstudy/base_dump/clusters.txt`) is made by the Python macros if it is missing.
2. Determine the windows: `/usr/bin/python3 plot_beam_band_windows.py <run> --band-centers=-5`.
   * It fits the diagonal line (iteratively) and the band lines (from the slice fits).
   * It chooses W, M, V, H so that the contamination by the other beam component is <= 1% (W <= 3 sigma of the
     diagonal band).
   * It prints the options `--band-line=A:B:H --mid-offset M --diag-width W --diag-veto V --line-refine 2.5`.
3. Put these options into `PRESETS[<run>]` of `plot_dut_residual_6plane_bands.py` and run it. Its JSON
   (`.../residual/dut_residual_6plane_bands_run<run>.json`) holds the diagonal line `a, b` and all windows.
4. Use the module, in one of two ways:
   * `plot_beam_component_corry.py <run>` runs corry once per component (all / diagonal / band<i>; it replaces a
     `[FilterBeamComponent]` block already in the config). It writes the residuals and the efficiency per component.
   * Or copy the values into the `[FilterBeamComponent]` block of the config and set `component` by hand.

Mapping of the Python options to the parameters of this module:

| Python | module parameter |
|---|---|
| diagonal line `alpha_mrad`, `beta_mrad_per_mm` (JSON `diag_line`) | `diagonal_line = alpha mrad, beta mrad/mm` |
| `--diag-width W` | `diagonal_width` |
| `--mid-offset M` | `mid_offset` |
| `--band-line=A:B:H` (one per band) | `band_lines = [[A mrad, B mrad/mm, H mrad], ...]` |
| `--diag-veto V` | `band_veto` |

Run 746 values (2026-12-04): `diagonal_line = 1.27138mrad, 0.668022mrad/mm`, `diagonal_width = 4mrad`,
`mid_offset = 2mrad`, `band_lines = [[-4.71mrad, 0.2267mrad/mm, 2mrad]]`, `band_veto = 4mrad`.
With these values: all 215,120 tracks, diagonal 137,340, band 39,825. With `component = "all"` the output is
identical to the config without the module (all 1481 histograms).

Notes
* The windows depend on the run (beam settings) and on the alignment. Determine them again for a new run or a
  new geometry.
* `x0` is taken at the `reference` plane. Use the same plane as in the Python macros (the DUT).
* Changing `component` in the standard analysis config changes every macro that uses this config
  (cut studies, ...). Keep `"all"` there and select the components with `plot_beam_component_corry.py`.

### Usage
```toml
[Tracking4D]
...

[FilterBeamComponent]
reference = "MALTA_3"
component = "diagonal"
diagonal_line = 1.27mrad, 0.668mrad/mm
diagonal_width = 4mrad
mid_offset = 2mrad
band_lines = [[-4.71mrad, 0.2267mrad/mm, 2mrad]]
band_veto = 4mrad

[DUTAssociation]
...
```
