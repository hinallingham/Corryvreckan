/**
 * @file
 * @brief Definition of module AnalysisMALTADecoding
 *
 * @copyright Copyright (c) 2018-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef CORRYVRECKAN_ANALYSISMALTADECODING_H
#define CORRYVRECKAN_ANALYSISMALTADECODING_H

#include <TH1F.h>
#include <TH2F.h>
#include <TProfile.h>

#include <vector>

#include "core/module/Module.hpp"

namespace corryvreckan {
    /**
     * @ingroup Modules
     * @brief TEMPORARY investigation-only module (work order v2) for the MALTA2 address-decode "island"
     * satellite peaks seen at +-3 and +-7 pixels in the track residual. Unlike v1 (which used a pixel%8==0
     * proxy inside EventLoaderMALTA to guess at "line" hits), this module selects the anomalous hits directly
     * from the track residual and reconstructs the raw address fields from (column, row) -- the decode in
     * EventLoaderMALTA::decodeAndStore() is a bijection, so this is exact, not a guess. Remove once root-caused.
     */
    class AnalysisMALTADecoding : public Module {

    public:
        // Constructors and destructors
        AnalysisMALTADecoding(Configuration& config, std::shared_ptr<Detector> detector);
        ~AnalysisMALTADecoding() = default;

        // Functions
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;

    private:
        std::shared_ptr<Detector> m_detector;

        double chi2ndof_cut_;
        double signal_window_px_;
        std::vector<double> island_center_px_;
        double island_halfwidth_px_;
        bool require_within_matrix_;

        // (1) island position, in pixel units
        TH1F* hDeltaColPx;
        TH1F* hDeltaRowPx;
        TH2F* hDeltaColRowPx;

        // (2) raw-field distributions, signal window vs. island window (same binning, for direct comparison)
        TH1F *hSig_pixbit, *hSig_group, *hSig_parity, *hSig_dcolumn, *hSig_rowingroup, *hSig_half, *hSig_colmod8,
            *hSig_rowmod8, *hSig_phase;
        TH2F* hSig_hitmap;
        TH1F *hIsl_pixbit, *hIsl_group, *hIsl_parity, *hIsl_dcolumn, *hIsl_rowingroup, *hIsl_half, *hIsl_colmod8,
            *hIsl_rowmod8, *hIsl_phase;
        TH2F* hIsl_hitmap;

        // (3) bit-level diff between the island hit's address and the address reconstructed from the track
        TH1F* hBadBitX;
        TH1F* hBadBitY;
        TH1F* hNBadBitsX;
        TH1F* hNBadBitsY;
        TH1F* hXorX;
        TH1F* hXorY;
        TH1F* hLostGained;

        // (3b) bit-bundle-drop hypothesis check: does the residual correlate with position mod 8?
        TH2F* hDeltaColVsColMod8;
        TH2F* hDeltaRowVsRowMod8;

        // (4) dependence of the island-hit fraction on phase / position / occupancy
        TProfile* hIslandFracVsPhase;
        TProfile* hIslandFracVsCol;
        TProfile* hIslandFracVsRow;
        TProfile* hIslandFracVsNPixels;
    };
} // namespace corryvreckan
#endif // CORRYVRECKAN_ANALYSISMALTADECODING_H
