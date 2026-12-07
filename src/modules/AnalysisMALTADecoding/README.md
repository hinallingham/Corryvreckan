---
# SPDX-FileCopyrightText: 2018-2024 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# AnalysisMALTADecoding
**Maintainer**: (investigation-only, temporary)
**Module Type**: *DETECTOR*
**Detector Type**: *MALTA2*
**Status**: Functional (temporary, investigation-only)

### Description
TEMPORARY investigation-only module for the MALTA2 address-decode "island" satellite peaks seen in the
`DUTAssociation` residual plots at approximately &plusmn;254.8&nbsp;&micro;m and &plusmn;109.2&nbsp;&micro;m, which
correspond to exactly &plusmn;7 and &plusmn;3 pixels at the 36.4&nbsp;&micro;m pitch. Because the island positions
are integer pixel offsets, this points at an address-bit decoding error rather than a continuous effect (scattering,
misalignment, association mistakes).

This is the v2 replacement for an earlier, EventLoaderMALTA-side heuristic that flagged a hit as anomalous when its
decoded column or row was a multiple of 8. That heuristic was a guess: turning it off made every histogram look
"normal" by construction (false-negative design). This module instead selects anomalous hits directly from the track
residual, then reconstructs the raw address fields (`group`, `parity`, `dcolumn`, one-hot `pixel` bit) from the
decoded `(column, row)` -- `EventLoaderMALTA::decodeAndStore()` is a bijection, so this recovery is exact, not a
guess.

For each track/pixel pair on the module's detector, the column/row residual (in pixel units) between the pixel hit
and the track's local intercept is computed. Hits within `signal_window_px` of zero are treated as the normal,
well-decoded population ("signal"). Hits within `island_halfwidth_px` of any of the configured `island_center_px`
values, on either axis, are treated as the anomalous population ("island"). The two are filled into raw-field
histograms with identical binning so their shapes can be compared directly, and for island hits, the address bits
that differ between the hit and the address expected from the track position are identified bit-by-bit
(`hXorX`/`hXorY` are the key result: a peak at 3/7 indicates a low-bit bundle drop tied to sampling timing, a peak at
5/9 indicates a bit-line swap tied to wiring).

No cuts or corrections are applied anywhere in Corryvreckan based on this module's output -- it is observation only.

### Parameters
* `chi2ndof_cut`: Maximum track chi2/ndf to accept. Defaults to `3.0`.
* `signal_window_px`: Half-width, in pixel units, of the "normal" (well-decoded) window around zero residual on
  each axis. Defaults to `1.5`.
* `island_center_px`: List of residual centers, in pixel units, that define the "island" (anomalous) windows.
  Deliberately in pixel units rather than physical distance so the diagnosis stays valid even if `pixel_pitch` in
  the detector geometry is wrong. Defaults to `-7, -3, 3, 7`.
* `island_halfwidth_px`: Half-width, in pixel units, of each island window. Defaults to `1.0`.
* `require_within_matrix`: If `true`, only use tracks whose intercept falls within this detector's pixel matrix.
  Defaults to `true`.

### Plots produced
* Island localization (highest priority -- pins down where the islands actually are):
    * `hDeltaColPx`, `hDeltaRowPx`: 1D column/row residual, in 0.25 pixel bins.
    * `hDeltaColRowPx`: 2D residual, to see whether islands sit on-axis or diagonally (diagonal implies the
      one-hot `pixel` field is involved on both axes at once).
* Raw-field distributions, `hSig_*` (signal window) vs. `hIsl_*` (island window), same binning for direct
  comparison: `pixbit`, `group`, `parity`, `dcolumn`, `rowingroup`, `half`, `colmod8`, `rowmod8`, `phase`, `hitmap`.
* Bit-level diff between an island hit's address and the address reconstructed from the track position:
  `hBadBitX`/`hBadBitY` (which bit index differs, labeled), `hNBadBitsX`/`hNBadBitsY` (how many bits differ at
  once), `hXorX`/`hXorY` (the diff value itself -- the plot that identifies the failure mode), `hLostGained`
  (whether the differing bits went 1&rarr;0, 0&rarr;1, or both).
* Bit-bundle-drop hypothesis check, filled for every hit (not just island ones) so the full structure is visible:
  `hDeltaColVsColMod8`, `hDeltaRowVsRowMod8` -- a clean diagonal anti-correlation with position mod 8 supports the
  bundle-drop hypothesis; a scattered plot argues against it.
* Dependence of the island-hit fraction (100% for an island hit, 0% for a signal hit, not filled otherwise) on
  `hIslandFracVsPhase`, `hIslandFracVsCol`, `hIslandFracVsRow`, `hIslandFracVsNPixels` (hits in the event on this
  plane, i.e. occupancy).

### Usage
```toml
[AnalysisMALTADecoding]
chi2ndof_cut = 3.0
signal_window_px = 1.5
island_center_px = -7, -3, 3, 7
island_halfwidth_px = 1.0
require_within_matrix = true
```
