---
# SPDX-FileCopyrightText: 2026 CERN and the Corryvreckan authors
# SPDX-License-Identifier: CC-BY-4.0 OR MIT
---
# AnalysisFakeTrack
**Maintainer**: hinata
**Module Type**: *GLOBAL*
**Status**: Functional

### Description
Classifies `Track` objects on the clipboard as truth-matched ("true") or combinatorial
("fake"), for the MALTA2 topup fake-track-rate study (see the "Topup Simulation 研究計画"
note, item 1: fake track rate vs `topup_multiplicity`). Requires MC truth: run with an
Allpix² `FileReader` (`include = "Event", "Pixel", "MCParticle"`), and needs
`CorryvreckanWriterModule`'s per-event track id embedded in `MCParticle` (not
`MCParticle::getID()`, which is just the PDG code and is degenerate for a mono-species
beam).

A track is "true" only if, on every one of `detectors`, the closest MCParticle to the
track's cluster (within `spatial_cut_abs`) resolves to the *same* track id across all of
them; otherwise the track is "fake" (this includes tracks where any plane has no
MCParticle within the cut). Tracks whose cluster count does not match the number of
`detectors` are skipped (not this module's concern -- they belong to a different
`require_detectors` combination elsewhere in the chain).

Efficiency is computed separately from a beam particle's point of view: a particle is
"trackable" if it has an MCParticle on every one of `detectors` (regardless of whether
Tracking4D produced a track for it), and "found" if it also ended up as the common track
id of a true track. Efficiency = `nMatchedTrueParticles` / `nTrackableParticles` (both
written out as single-bin histogram entry counts).

Run this after `Tracking4D` in the chain.

### Parameters
* `detectors`: Array of detector names a track must use every one of to be classified. Defaults to all non-DUT regular detectors (`get_regular_detectors(false)`) -- i.e. the full non-DUT-coincidence design (`require_detectors` listing all non-DUT planes, `exclude_dut = true` in `Tracking4D`).
* `spatial_cut_abs`: Maximum distance between a track's cluster and the closest MCParticle centre on that plane for the match to be accepted. Default `100um`, matching the `Tracking4D` `spatial_cut_abs` this study uses.

### Plots produced
* `fakeTracksPerEvent`, `trueTracksPerEvent`: fake/true track count per event.
* `chi2ndofTrue`, `chi2ndofFake`: track chi2/ndof, split by classification.
* `nTrackableParticles`, `nMatchedTrueParticles`: single-bin counters; their ratio is the true-track efficiency.

### Usage
```toml
[AnalysisFakeTrack]
spatial_cut_abs = 100um
```
