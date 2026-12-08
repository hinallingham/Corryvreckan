# Corryvreckan for the MALTA2 telescope (ARTBL)

This repository is Corryvreckan (https://gitlab.cern.ch/corryvreckan/corryvreckan, branch `master`) plus the changes
for the MALTA2 telescope analysis, on the branch `malta-analysis-integration`. The analysis configs and macros that use
it are in https://github.com/hinallingham/AnalysisTemplate (`Telescope/`).

## Build on a new machine

Needs ROOT 6 (built with C++17; here 6.28/10), Eigen3, CMake >= 3.5, a C++17 compiler (here gcc 11.4).

```bash
git clone github-hinallingham:hinallingham/Corryvreckan.git corryvreckan    # SSH alias, see below
cd corryvreckan
git checkout malta-analysis-integration
source <your ROOT>/bin/thisroot.sh
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=RelWithDebInfo -DCMAKE_INSTALL_PREFIX=.. ..
make -j4 install                     # -> ../bin/corry, ../lib/libCorryvreckanModule*.so
```

Module selection: the CMake defaults (all modules except EventLoaderEUDAQ, EventLoaderEUDAQ2, EventLoaderHDF5,
EventLoaderALiBaVa, EventLoaderMuPixTelescope, EventDefinitionM26, AnalysisItkStripEfficiency, which need external
libraries). Then set `corry_bin` in the analysis repository's `paths.json` to `<this repo>/bin/corry`.

SSH: `~/.ssh/config` on each machine

```
Host github-hinallingham
    HostName github.com
    User git
    IdentityFile ~/.ssh/hinallingham
    IdentitiesOnly yes
```

with the public key of that machine added to the GitHub account.

## Remotes

| name | URL | use |
|---|---|---|
| `origin` | `github-hinallingham:hinallingham/Corryvreckan.git` | this repository |
| `upstream` | `https://gitlab.cern.ch/corryvreckan/corryvreckan.git` | CERN Corryvreckan: `git fetch upstream; git merge upstream/master` |
| `malta-module` | `hinallingham/CorryvreckanMALTALoadModule` | old stand-alone EventLoaderMALTA repository (history of the module) |

## What differs from CERN master

New modules (`src/modules/`): EventLoaderMALTA (MaltaDAQ files; `hit_time_window = "auto"`, `noise_mask`),
EventLoaderLGAD, FilterBeamComponent, AnalysisTelescopeResolution, AnalysisMALTADecoding, AnalysisBeamPhaseSpace,
AnalysisClusterSizeQuadrant, AnalysisFakeTrack, AnalysisFocusPoint, ClusterDump, CorrelationOutlierFilter,
RelativeTimeDistribution, SpikeEventDump, TopupSearch.

Changed modules: AlignmentMillepede, AnalysisDUT, AnalysisEfficiency, AnalysisMaterialBudget, AnalysisTelescope,
Clustering4D, ClusteringSpatial, Correlations, DUTAssociation, FilterEvents, OnlineMonitor, Prealignment, Tracking4D;
also `src/core/detector`, `src/objects/MCParticle`, and `CMAKE_MINIMUM_REQUIRED` 3.5 (CMake 4 refuses < 3.5).
Each module's README lists its parameters. The ones that change results:

- AlignmentMillepede
  - the track slope in the z and rotation derivatives is dx/dz (was the track position) and is updated by the refit
    (was written to a copy); `legacy_slope = true` gives the old behaviour (2026-12-06)
  - `constrain_z` (default true): with `dofs` z = true, the mean z and the length of the aligned planes are kept
    (a common z shift and z scale are invisible to straight tracks) (2026-12-08)
- AnalysisDUT: `two_beam_dz` (DUT z from two beam components), box (x) Gauss and core + tail fits of the residuals
- AnalysisTelescopeResolution: intrinsic resolution per plane and pointing resolution vs number of planes

`git log master..malta-analysis-integration` has the details of every change.
