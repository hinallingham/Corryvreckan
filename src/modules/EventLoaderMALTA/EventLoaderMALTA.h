#ifndef CORRYVRECKAN_EVENTLOADERMALTA_H
#define CORRYVRECKAN_EVENTLOADERMALTA_H

#include <chrono>
#include <iostream>
#include <vector>
#include <string>

#include "TChain.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TProfile.h"

#include "core/module/Module.hpp"
#include "objects/Pixel.hpp"
#include "objects/Event.hpp"

namespace corryvreckan {

    struct HitData {
        UInt_t pixel, group, parity, dcolumn, bcid, winid, l1id, l1idC, phase, isDuplicate;
        float  timer;
        void setBranchAddresses(TChain* chain) {
            chain->SetBranchAddress("pixel",       &pixel);
            chain->SetBranchAddress("group",       &group);
            chain->SetBranchAddress("parity",      &parity);
            chain->SetBranchAddress("dcolumn",     &dcolumn);
            chain->SetBranchAddress("bcid",        &bcid);
            chain->SetBranchAddress("winid",       &winid);
            chain->SetBranchAddress("l1id",        &l1id);
            chain->SetBranchAddress("l1idC",       &l1idC);
            chain->SetBranchAddress("phase",       &phase);
            chain->SetBranchAddress("isDuplicate", &isDuplicate);
            chain->SetBranchAddress("timer",       &timer);
        }
    };

    class EventLoaderMALTA : public Module {
    public:
        EventLoaderMALTA(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors);
        ~EventLoaderMALTA() override {
            for(auto& chain : chains_) {
                if(chain) {
                    chain->ResetBranchAddresses();
                    chain.release();
                }
            }
        }

        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>&) override;

    private:
        void decodeAndStore(const HitData& data, PixelVector& hits, const std::string& det_name, size_t plane_idx);

        std::vector<std::unique_ptr<TChain>> chains_;
        std::vector<std::vector<std::string>> chain_file_paths_;
        std::vector<HitData> data_buffer_;
        std::vector<std::string> det_names_;
        std::vector<Long64_t> num_entries_;
        std::vector<Long64_t> current_indices_;

        // Coincidence requirement (run()): a candidate l1id is only accepted as a real event if
        // every plane with coincidence_required_[i]==true has a hit at that l1id. Non-DUT (regular)
        // planes only -- DUTs are exempt, since requiring the DUT to match too would systematically
        // discard genuine DUT-inefficiency events. See run()'s doc comment.
        std::vector<bool> coincidence_required_;
        size_t n_coincidence_planes_{0};

        TProfile* hCoincidenceRateTrend;
        std::vector<TProfile*> hHitsPerEventTrend_;
        std::vector<TH1F*> hHitsPerEventDist_;

        // Acceptance rate: fraction of scanned l1id candidates (both real coincidences and
        // discarded single-plane noise / ROI-violated ones) that became a real event. Filled once
        // per accepted event with 100/candidates_this_call, so a low value on the trend means many
        // candidates were discarded to find that one real event -- a live noise-rate proxy now that
        // discarded candidates are otherwise invisible downstream (see run()'s coincidence
        // requirement). total_l1id_scanned_/total_l1id_accepted_ are the matching cumulative
        // counters used for the periodic LOG(INFO) health check.
        TProfile* hL1idAcceptanceRateTrend_ = nullptr;
        long long total_l1id_scanned_ = 0;
        long long total_l1id_accepted_ = 0;

        TProfile* hL1idCVsEvent_    = nullptr;
        TH1F*     hL1idCPlaneDelta_ = nullptr;
        TProfile* hTimerVsEvent_    = nullptr;

        std::vector<TH1F*> hHitsPerL1DC_beforeROI_;
        std::vector<TH1F*> hHitsPerL1DC_afterROI_;

        // Per-plane in-time window on the RAW hit time since the L1A (bcid*25 + winid*3.125 + phase*0.39 ns,
        // before time_offset). Hits outside [hit_time_min_[i], hit_time_max_[i]] are dropped like masked pixels
        // (hit-level, before the ROI check and the coincidence requirement). Disabled when the config keys are absent.
        bool use_hit_time_window_{false};
        std::vector<double> hit_time_min_;
        std::vector<double> hit_time_max_;
        std::vector<long long> n_hits_time_checked_;  // hits that reached the window check (after column filter / mask)
        std::vector<long long> n_hits_time_removed_;  // of these, dropped by the window

        // ---- automatic in-time window and noise mask (hit_time_window = "auto"), from a pre-scan in initialize() ----
        // The whole input (all files of the chain) is read once before the event loop: per plane the raw hit time
        // since the L1A is histogrammed in 3.125 ns bins (0-500 ns), a flat background b is taken from the sidebands
        // (mean of the bins whose centre lies in [sb0, sb1) or [sb2, sb3)), and the window is the central
        // hit_time_window_contain of the background-subtracted signal n - b (not clipped), searched outwards from the
        // peak bin (edges are bin edges, i.e. multiples of 3.125 ns). With noise_mask = true, pixels whose expected
        // noise in the window N (sideband hits * window length / sideband length) is >= noise_mask_ratio * the
        // expected signal S and that have >= noise_mask_min_sideband_hits sideband hits are masked.
        // S = in-window hits - N of the same pixel, or (noise_mask_reference_run) the in-window hits of that run
        // scaled to the signal total of this input. Same algorithm as the Python macros plot_daq_timing_window.py /
        // make_malta4_noise_mask.py.
        struct WindowResult {
            double lo{0}, hi{0}, b{0}, db{0}, S{0}, Bw{0}, Stot{0}, peak{0};
            int nsb{0};
            bool ok{false};
        };
        struct PlaneTiming {
            std::vector<double> n;              // hits per 3.125 ns bin, 0-500 ns
            WindowResult win;                   // nominal window
            std::vector<WindowResult> sb_var;   // sideband variations: narrower, wider, left only, right only
            WindowResult c99, c999;             // contain 0.99 / 0.999 (same sidebands)
            double n_hits{0};
            int noise_mask_pixels{0};
            double noise_in_window{0}, signal_in_window{0}, noise_removed_frac{0}, signal_lost_frac{0};
            double ref_signal_lost_frac{0};
        };
        void prescanTiming(const std::vector<int>& run_numbers);
        static WindowResult sidebandWindow(const std::vector<double>& n, const std::vector<double>& sb, double contain);
        static constexpr double kScanBin = 3.125;
        static constexpr int kScanBins = 160;  // 0 - 500 ns

        bool auto_window_{false};
        double window_contain_{0.999};
        std::vector<double> window_sidebands_;
        bool noise_mask_{false};
        double noise_mask_ratio_{1.0};
        int noise_mask_min_sb_{3};
        int noise_mask_ref_run_{-1};
        bool window_hitmaps_{true};
        std::vector<PlaneTiming> plane_timing_;
        std::vector<std::vector<std::pair<int, int>>> noise_masked_pixels_;
        std::vector<TH1D*> hHitTimeWindowScan_;
        std::vector<TH1D*> hHitTimeSignal_;
        std::vector<TH2F*> hHitmapRemoved_;
        std::vector<TH2F*> hHitmapKept_;
        std::vector<TH2F*> hHitmapSideband_;
        std::vector<TH2F*> hNoiseMask_;
        std::vector<std::vector<double>> sideband_map_;  // per plane, col * nrow + row

        // raw time since the L1A of every decoded hit (before column filter, mask and window) / of the kept hits
        std::vector<TH1F*> hHitTimeRaw_;
        std::vector<TH1F*> hHitTimeKept_;
        // decoded hits per scanned l1id (before column filter, mask, window, ROI and coincidence; 0 if none)
        std::vector<TH1F*> hHitsPerL1A_raw_;
        std::vector<size_t> raw_hit_count_;

        // TEMPORARY investigation-only: raw-field diagnostics for the address-decode investigation (work order
        // v2). Observation only -- no cuts or corrections are derived from these, and only fields that cannot
        // be reconstructed downstream from (column, row) are captured here (isDuplicate, popcount(pixel)); the
        // rest of the diagnosis lives in the AnalysisMALTADecoding module. Filled/booked only when
        // enable_diagnostics_ is true. One histogram per plane in each vector, indexed by plane_idx.
        bool enable_diagnostics_{true};

        // word-level (one entry per decoded HitData word, before the isDuplicate check for hDuplicateFlag_,
        // after it for the rest)
        std::vector<TH1F*> hDuplicateFlag_;
        std::vector<TH1F*> hPixPopcount_;
        std::vector<TH1F*> hBcidRaw_;
        std::vector<TH1F*> hWinidRaw_;
        std::vector<TH1F*> hPhaseRaw_;

        // hit-level (one entry per set bit in the pixel one-hot word), filled after xpos/ypos are computed but
        // before column_filter_/masked() so cut hits are captured too
        std::vector<TH1F*> hGroupRaw_;
        std::vector<TH2F*> hHitmapRaw_;

        // counter for events processed, used for debugging and logging

        uint32_t ev_count;
        size_t skip_entries_{0};
        size_t max_events_{0};
        double total_ev_count = 0;
        double coincidence_ev_count = 0;

        enum class ColumnFilter { NONE, EVEN, ODD };
        ColumnFilter column_filter_{ColumnFilter::NONE};

        bool online_mode_{false};
        bool real_data_{false};
        bool use_l1id_{false};
        std::chrono::steady_clock::time_point last_refresh_time_;
    };
}
#endif