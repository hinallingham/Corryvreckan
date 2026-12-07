/**
 * @file
 * @brief Implementation of module AnalysisMALTADecoding
 *
 * @copyright Copyright (c) 2018-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "AnalysisMALTADecoding.h"

#include <cmath>

#include "objects/Pixel.hpp"
#include "objects/Track.hpp"

using namespace corryvreckan;

namespace {
    // TEMPORARY investigation-only: reconstruct the raw MALTA2 address fields from a decoded (column, row).
    // EventLoaderMALTA::decodeAndStore() is a bijection (real_data_ == true: ypos -= 288), so this recovers the
    // exact fields for any hit already on the clipboard -- no need to carry them separately on the Pixel.
    // Valid for the range these fields can take (group in 0..31, dcolumn in 0..255, both are hardware-width
    // fields), which keeps raw_row/column non-negative here so plain integer division/modulo is exact.
    void unpackAddress(int column,
                       int row,
                       int& group,
                       int& parity,
                       int& row_in_group,
                       int& dcolumn,
                       int& half,
                       int& pixbit) {
        const int raw_row = row + 288;
        group        =  raw_row / 16;
        parity       = (raw_row / 8) % 2;
        row_in_group =  raw_row % 8;
        dcolumn      =  column / 2;
        half         =  column % 2;
        pixbit       =  half * 8 + row_in_group;
    }

    // TEMPORARY investigation-only: recover winid/phase from the Pixel's timestamp, using the same formula
    // EventLoaderMALTA used to fold them in (see its decodeAndStore() comment: raw() carries bcid).
    int recoverPhase(const Pixel* pixel) {
        const double t_rem = pixel->timestamp() - static_cast<double>(pixel->raw()) * 25.0;
        const double winid = std::floor(t_rem / 3.125);
        return static_cast<int>(std::lround((t_rem - winid * 3.125) / 0.390625));
    }

    inline int posmod(int v, int m) { return ((v % m) + m) % m; }
} // namespace

AnalysisMALTADecoding::AnalysisMALTADecoding(Configuration& config, std::shared_ptr<Detector> detector)
    : Module(config, detector), m_detector(detector) {

    config_.setDefault<double>("chi2ndof_cut", 3.0);
    config_.setDefault<double>("signal_window_px", 1.5);
    config_.setDefault<double>("island_halfwidth_px", 1.0);
    config_.setDefault<bool>("require_within_matrix", true);

    chi2ndof_cut_ = config_.get<double>("chi2ndof_cut");
    signal_window_px_ = config_.get<double>("signal_window_px");
    island_center_px_ = config_.getArray<double>("island_center_px", {-7.0, -3.0, 3.0, 7.0});
    island_halfwidth_px_ = config_.get<double>("island_halfwidth_px");
    require_within_matrix_ = config_.get<bool>("require_within_matrix");
}

void AnalysisMALTADecoding::initialize() {
    std::string det = m_detector->getName();

    // (1) island position, in pixel units -- highest priority: pins down where the islands actually are
    // before anything downstream tries to select them.
    hDeltaColPx = new TH1F(
        "hDeltaColPx", ("column residual [" + det + "];pixel_{hit} - pixel_{track} (column);Hits").c_str(), 513, -64.125, 64.125);
    hDeltaRowPx = new TH1F(
        "hDeltaRowPx", ("row residual [" + det + "];pixel_{hit} - pixel_{track} (row);Hits").c_str(), 513, -64.125, 64.125);
    hDeltaColRowPx = new TH2F("hDeltaColRowPx",
                              ("2D residual [" + det + "];pixel_{hit} - pixel_{track} (column);pixel_{hit} - pixel_{track} (row)")
                                  .c_str(),
                              129,
                              -32.25,
                              32.25,
                              129,
                              -32.25,
                              32.25);

    // (2) raw-field distributions, signal window vs. island window -- must share axes so the two can be
    // compared bin-for-bin (a difference in shape points at the field responsible).
    auto make_field_group = [&](TH1F*& pixbit,
                                 TH1F*& group,
                                 TH1F*& parity,
                                 TH1F*& dcolumn,
                                 TH1F*& rowingroup,
                                 TH1F*& half,
                                 TH1F*& colmod8,
                                 TH1F*& rowmod8,
                                 TH1F*& phase,
                                 TH2F*& hitmap,
                                 const std::string& prefix,
                                 const std::string& label) {
        pixbit = new TH1F((prefix + "_pixbit").c_str(),
                          ("one-hot bit index, " + label + " [" + det + "];one-hot bit index;Hits").c_str(),
                          16,
                          -0.5,
                          15.5);
        group = new TH1F(
            (prefix + "_group").c_str(), ("group, " + label + " [" + det + "];group;Hits").c_str(), 32, -0.5, 31.5);
        parity = new TH1F(
            (prefix + "_parity").c_str(), ("parity, " + label + " [" + det + "];parity;Hits").c_str(), 2, -0.5, 1.5);
        dcolumn = new TH1F((prefix + "_dcolumn").c_str(),
                           ("dcolumn, " + label + " [" + det + "];dcolumn;Hits").c_str(),
                           256,
                           -0.5,
                           255.5);
        rowingroup = new TH1F((prefix + "_rowingroup").c_str(),
                              ("row-in-group, " + label + " [" + det + "];row in group;Hits").c_str(),
                              8,
                              -0.5,
                              7.5);
        half = new TH1F(
            (prefix + "_half").c_str(), ("half, " + label + " [" + det + "];half;Hits").c_str(), 2, -0.5, 1.5);
        colmod8 = new TH1F((prefix + "_colmod8").c_str(),
                           ("column mod 8, " + label + " [" + det + "];column mod 8;Hits").c_str(),
                           8,
                           -0.5,
                           7.5);
        rowmod8 = new TH1F((prefix + "_rowmod8").c_str(),
                           ("row mod 8, " + label + " [" + det + "];row mod 8;Hits").c_str(),
                           8,
                           -0.5,
                           7.5);
        phase = new TH1F(
            (prefix + "_phase").c_str(), ("phase, " + label + " [" + det + "];phase;Hits").c_str(), 16, -0.5, 15.5);
        hitmap = new TH2F((prefix + "_hitmap").c_str(),
                          ("hitmap, " + label + " [" + det + "];column;row").c_str(),
                          m_detector->nPixels().X(),
                          -0.5,
                          m_detector->nPixels().X() - 0.5,
                          m_detector->nPixels().Y(),
                          -0.5,
                          m_detector->nPixels().Y() - 0.5);
    };
    make_field_group(hSig_pixbit,
                     hSig_group,
                     hSig_parity,
                     hSig_dcolumn,
                     hSig_rowingroup,
                     hSig_half,
                     hSig_colmod8,
                     hSig_rowmod8,
                     hSig_phase,
                     hSig_hitmap,
                     "hSig",
                     "signal window");
    make_field_group(hIsl_pixbit,
                     hIsl_group,
                     hIsl_parity,
                     hIsl_dcolumn,
                     hIsl_rowingroup,
                     hIsl_half,
                     hIsl_colmod8,
                     hIsl_rowmod8,
                     hIsl_phase,
                     hIsl_hitmap,
                     "hIsl",
                     "island window");

    // (3) bit-level diff between the island hit's address and the address reconstructed from the track.
    // hXorX/hXorY are the key plots: the value where the peak sits directly identifies the failure mode
    // (3/7 => low-bit bundle drop, timing-related; 5/9 => bit-line swap, wiring-related).
    hBadBitX = new TH1F(
        "hBadBitX", ("X bit index that differs [" + det + "];X bit index that differs;Island hits").c_str(), 9, -0.5, 8.5);
    hBadBitY = new TH1F(
        "hBadBitY", ("Y bit index that differs [" + det + "];Y bit index that differs;Island hits").c_str(), 9, -0.5, 8.5);
    static const char* x_bit_labels[9] = {
        "half (one-hot)", "dcol0", "dcol1", "dcol2", "dcol3", "dcol4", "dcol5", "dcol6", "dcol7"};
    static const char* y_bit_labels[9] = {
        "row_in_group0 (one-hot)",
        "row_in_group1 (one-hot)",
        "row_in_group2 (one-hot)",
        "parity",
        "group0",
        "group1",
        "group2",
        "group3",
        "group4"};
    for(int b = 0; b < 9; ++b) {
        hBadBitX->GetXaxis()->SetBinLabel(b + 1, x_bit_labels[b]);
        hBadBitY->GetXaxis()->SetBinLabel(b + 1, y_bit_labels[b]);
    }

    hNBadBitsX = new TH1F(
        "hNBadBitsX", ("Number of differing X bits [" + det + "];Number of differing X bits;Island hits").c_str(), 10, -0.5, 9.5);
    hNBadBitsY = new TH1F(
        "hNBadBitsY", ("Number of differing Y bits [" + det + "];Number of differing Y bits;Island hits").c_str(), 10, -0.5, 9.5);
    hXorX = new TH1F("hXorX", ("xdiff, low 5 bits [" + det + "];xdiff & 0x1F;Island hits").c_str(), 32, -0.5, 31.5);
    hXorY = new TH1F("hXorY", ("ydiff, low 5 bits [" + det + "];ydiff & 0x1F;Island hits").c_str(), 32, -0.5, 31.5);

    hLostGained = new TH1F("hLostGained",
                           ("Bit(s) lost vs gained [" + det + "];0=lost(1->0) 1=gained(0->1) 2=mixed;Island hits").c_str(),
                           3,
                           -0.5,
                           2.5);

    // (3b) bit-bundle-drop hypothesis check: if true, delta should correlate cleanly with position mod 8
    // (e.g. delta=+7 only at position 0 mod 8). Filled for every hit, not just island ones, so the full
    // structure (main peak plus islands) can be seen as a function of position mod 8.
    hDeltaColVsColMod8 = new TH2F("hDeltaColVsColMod8",
                                  ("column residual vs column mod 8 [" + det + "];column_{track} mod 8;pixel_{hit} - "
                                   "pixel_{track} (column)")
                                      .c_str(),
                                  8,
                                  -0.5,
                                  7.5,
                                  33,
                                  -16.25,
                                  16.25);
    hDeltaRowVsRowMod8 = new TH2F("hDeltaRowVsRowMod8",
                                  ("row residual vs row mod 8 [" + det + "];row_{track} mod 8;pixel_{hit} - "
                                   "pixel_{track} (row)")
                                      .c_str(),
                                  8,
                                  -0.5,
                                  7.5,
                                  33,
                                  -16.25,
                                  16.25);

    // (4) dependence of the island-hit fraction on phase / position / occupancy
    hIslandFracVsPhase = new TProfile("hIslandFracVsPhase",
                                      ("Island-hit fraction vs phase [" + det + "];phase;Fraction of hits in an island window [%]")
                                          .c_str(),
                                      16,
                                      -0.5,
                                      15.5);
    hIslandFracVsCol = new TProfile("hIslandFracVsCol",
                                    ("Island-hit fraction vs column [" + det + "];column;Fraction of hits in an island window [%]")
                                        .c_str(),
                                    m_detector->nPixels().X(),
                                    -0.5,
                                    m_detector->nPixels().X() - 0.5);
    hIslandFracVsRow = new TProfile("hIslandFracVsRow",
                                    ("Island-hit fraction vs row [" + det + "];row;Fraction of hits in an island window [%]")
                                        .c_str(),
                                    m_detector->nPixels().Y(),
                                    -0.5,
                                    m_detector->nPixels().Y() - 0.5);
    hIslandFracVsNPixels = new TProfile("hIslandFracVsNPixels",
                                        ("Island-hit fraction vs occupancy [" + det +
                                         "];Hits in this event on this plane;Fraction of hits in an island window [%]")
                                            .c_str(),
                                        100,
                                        -0.5,
                                        99.5);
}

StatusCode AnalysisMALTADecoding::run(const std::shared_ptr<Clipboard>& clipboard) {
    auto tracks = clipboard->getData<Track>();
    auto pixels = clipboard->getData<Pixel>(m_detector->getName());
    const double n_pixels_this_event = static_cast<double>(pixels.size());

    for(auto& track : tracks) {
        if(track->getChi2ndof() > chi2ndof_cut_) continue;
        if(require_within_matrix_ && !m_detector->hasIntercept(track.get())) continue;

        auto local = m_detector->getLocalIntercept(track.get());
        const double col_true_f = m_detector->getColumn(local);
        const double row_true_f = m_detector->getRow(local);
        const int col_true = static_cast<int>(std::lround(col_true_f));
        const int row_true = static_cast<int>(std::lround(row_true_f));

        for(auto& pixel : pixels) {
            const double dcol = static_cast<double>(pixel->column()) - col_true_f;
            const double drow = static_cast<double>(pixel->row()) - row_true_f;

            hDeltaColPx->Fill(dcol);
            hDeltaRowPx->Fill(drow);
            hDeltaColRowPx->Fill(dcol, drow);

            // TEMPORARY investigation-only: island window is checked independently on each axis, against
            // every configured center -- a hit counts as "island" if EITHER its column or its row residual
            // lands in one of the windows. This is deliberately inclusive (broad net); hDeltaColRowPx above is
            // what actually answers whether real islands are axis-aligned or diagonal.
            bool is_island = false;
            for(double center : island_center_px_) {
                if(std::abs(dcol - center) < island_halfwidth_px_ || std::abs(drow - center) < island_halfwidth_px_) {
                    is_island = true;
                    break;
                }
            }
            const bool is_signal = std::abs(dcol) < signal_window_px_ && std::abs(drow) < signal_window_px_;

            int group = 0, parity = 0, row_in_group = 0, dcolumn = 0, half = 0, pixbit = 0;
            unpackAddress(pixel->column(), pixel->row(), group, parity, row_in_group, dcolumn, half, pixbit);
            const int phase = recoverPhase(pixel.get());
            const int colmod8 = posmod(pixel->column(), 8);
            const int rowmod8 = posmod(pixel->row(), 8);

            if(is_signal) {
                hSig_pixbit->Fill(pixbit);
                hSig_group->Fill(group);
                hSig_parity->Fill(parity);
                hSig_dcolumn->Fill(dcolumn);
                hSig_rowingroup->Fill(row_in_group);
                hSig_half->Fill(half);
                hSig_colmod8->Fill(colmod8);
                hSig_rowmod8->Fill(rowmod8);
                hSig_phase->Fill(phase);
                hSig_hitmap->Fill(pixel->column(), pixel->row());
            }
            if(is_island) {
                hIsl_pixbit->Fill(pixbit);
                hIsl_group->Fill(group);
                hIsl_parity->Fill(parity);
                hIsl_dcolumn->Fill(dcolumn);
                hIsl_rowingroup->Fill(row_in_group);
                hIsl_half->Fill(half);
                hIsl_colmod8->Fill(colmod8);
                hIsl_rowmod8->Fill(rowmod8);
                hIsl_phase->Fill(phase);
                hIsl_hitmap->Fill(pixel->column(), pixel->row());

                // (3) bit-level diff between what was hit and what the track says should have been hit.
                const int X_hit = pixel->column();
                const int X_true = col_true;
                const int Y_hit = pixel->row() + 288;
                const int Y_true = row_true + 288;
                const int xdiff = X_hit ^ X_true;
                const int ydiff = Y_hit ^ Y_true;

                for(int b = 0; b < 9; ++b) {
                    if((xdiff >> b) & 1) hBadBitX->Fill(b);
                    if((ydiff >> b) & 1) hBadBitY->Fill(b);
                }
                hNBadBitsX->Fill(__builtin_popcount(static_cast<unsigned int>(xdiff)));
                hNBadBitsY->Fill(__builtin_popcount(static_cast<unsigned int>(ydiff)));
                hXorX->Fill(xdiff & 0x1F);
                hXorY->Fill(ydiff & 0x1F);

                const bool lost = ((X_hit & X_true) == X_hit) && ((Y_hit & Y_true) == Y_hit);
                const bool gained = ((X_hit | X_true) == X_hit) && ((Y_hit | Y_true) == Y_hit);
                hLostGained->Fill(lost ? 0.0 : (gained ? 1.0 : 2.0));
            }

            hDeltaColVsColMod8->Fill(posmod(col_true, 8), dcol);
            hDeltaRowVsRowMod8->Fill(posmod(row_true, 8), drow);

            if(is_island) {
                hIslandFracVsPhase->Fill(phase, 100.0);
                hIslandFracVsCol->Fill(pixel->column(), 100.0);
                hIslandFracVsRow->Fill(pixel->row(), 100.0);
                hIslandFracVsNPixels->Fill(n_pixels_this_event, 100.0);
            } else if(is_signal) {
                hIslandFracVsPhase->Fill(phase, 0.0);
                hIslandFracVsCol->Fill(pixel->column(), 0.0);
                hIslandFracVsRow->Fill(pixel->row(), 0.0);
                hIslandFracVsNPixels->Fill(n_pixels_this_event, 0.0);
            }
        }
    }

    return StatusCode::Success;
}
