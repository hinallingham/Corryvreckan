#include "EventLoaderMALTA.h"
#include "core/utils/log.h"
#include <limits>
#include <algorithm>
#include <iomanip>
#include <thread>
#include <cmath>
#include <fstream>
#include <sstream>
#include "TTree.h"
#include "TChainElement.h"
#include "TSystem.h"

using namespace corryvreckan;

EventLoaderMALTA::EventLoaderMALTA(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors)
    : Module(config, std::move(detectors)) {
}

void EventLoaderMALTA::initialize() {
    
    det_names_ = config_.getArray<std::string>("detector_names");
    size_t n_planes = det_names_.size();

    size_t skip_entries = config_.get<size_t>("skip_entries", 0);
    max_events_ = config_.get<size_t>("number_of_events", 0);
    online_mode_ = config_.get<bool>("online_mode", false);
    real_data_   = config_.get<bool>("real_data", false);
    use_l1id_    = config_.get<bool>("use_l1id", false);
    enable_diagnostics_ = config_.get<bool>("enable_diagnostics", true);
    if(use_l1id_) {
        LOG(STATUS) << "Event grouping: using l1id (12-bit, wraps at 4096) instead of l1idC.";
    }

    // Automatic window / noise mask from a pre-scan of the input (see EventLoaderMALTA.h)
    std::string win_mode = config_.get<std::string>("hit_time_window", "");
    std::transform(win_mode.begin(), win_mode.end(), win_mode.begin(), ::tolower);
    if(!win_mode.empty() && win_mode != "auto" && win_mode != "none") {
        throw InvalidValueError(config_, "hit_time_window", "must be \"auto\" or \"none\" (fixed windows: hit_time_min / hit_time_max)");
    }
    auto_window_ = (win_mode == "auto");
    if(auto_window_ && (config_.has("hit_time_min") || config_.has("hit_time_max"))) {
        throw InvalidValueError(config_, "hit_time_window", "\"auto\" cannot be combined with hit_time_min / hit_time_max");
    }
    window_contain_ = config_.get<double>("hit_time_window_contain", 0.999);
    if(!(window_contain_ > 0. && window_contain_ < 1.)) {
        throw InvalidValueError(config_, "hit_time_window_contain", "must be between 0 and 1");
    }
    config_.setDefaultArray<double>("hit_time_window_sidebands",
                                    {Units::get<double>(0, "ns"), Units::get<double>(100, "ns"),
                                     Units::get<double>(350, "ns"), Units::get<double>(500, "ns")});
    window_sidebands_ = config_.getArray<double>("hit_time_window_sidebands");
    if(window_sidebands_.size() != 4 || window_sidebands_[1] < window_sidebands_[0] ||
       window_sidebands_[3] < window_sidebands_[2] || window_sidebands_[1] > window_sidebands_[2]) {
        throw InvalidValueError(config_, "hit_time_window_sidebands",
                                "needs 4 increasing times: start/end of the early and of the late sideband");
    }
    window_hitmaps_ = config_.get<bool>("hit_time_window_hitmaps", true);
    noise_mask_ = config_.get<bool>("noise_mask", false);
    if(noise_mask_ && !auto_window_) {
        throw InvalidValueError(config_, "noise_mask", "needs hit_time_window = \"auto\"");
    }
    noise_mask_ratio_ = config_.get<double>("noise_mask_ratio", 1.0);
    noise_mask_min_sb_ = config_.get<int>("noise_mask_min_sideband_hits", 3);
    noise_mask_ref_run_ = config_.has("noise_mask_reference_run") ? config_.get<int>("noise_mask_reference_run") : -1;
    if(noise_mask_ref_run_ >= 0 && config_.has("file_names")) {
        throw InvalidValueError(config_, "noise_mask_reference_run", "needs base_path / run_number input (not file_names)");
    }

    // Per-plane in-time window on the raw hit time since the L1A (before time_offset), see EventLoaderMALTA.h
    if(config_.has("hit_time_min") || config_.has("hit_time_max")) {
        if(!config_.has("hit_time_min") || !config_.has("hit_time_max")) {
            throw InvalidValueError(config_, config_.has("hit_time_min") ? "hit_time_max" : "hit_time_min",
                                    "hit_time_min and hit_time_max must be given together");
        }
        hit_time_min_ = config_.getArray<double>("hit_time_min");
        hit_time_max_ = config_.getArray<double>("hit_time_max");
        if(hit_time_min_.size() != n_planes) {
            throw InvalidValueError(config_, "hit_time_min", "needs one value per entry of detector_names");
        }
        if(hit_time_max_.size() != n_planes) {
            throw InvalidValueError(config_, "hit_time_max", "needs one value per entry of detector_names");
        }
        for(size_t i = 0; i < n_planes; ++i) {
            if(hit_time_max_[i] <= hit_time_min_[i]) {
                throw InvalidValueError(config_, "hit_time_max", "must be larger than hit_time_min for every plane");
            }
            LOG(STATUS) << "Plane " << i << " [" << det_names_[i] << "] hit time window (raw, since L1A): "
                        << Units::display(hit_time_min_[i], "ns") << " - " << Units::display(hit_time_max_[i], "ns");
        }
        use_hit_time_window_ = true;
    } else if(!auto_window_) {
        LOG(STATUS) << "Hit time window disabled (no hit_time_min / hit_time_max, hit_time_window not \"auto\").";
    }
    n_hits_time_checked_.assign(n_planes, 0);
    n_hits_time_removed_.assign(n_planes, 0);
    raw_hit_count_.assign(n_planes, 0);

    std::string filter_type = config_.get<std::string>("column_filter", "none");
    std::transform(filter_type.begin(), filter_type.end(), filter_type.begin(), ::tolower);

    if (filter_type == "even") {
        column_filter_ = ColumnFilter::EVEN;
        LOG(STATUS) << "Column filter enabled: ONLY EVEN columns will be processed.";
    } else if (filter_type == "odd") {
        column_filter_ = ColumnFilter::ODD;
        LOG(STATUS) << "Column filter enabled: ONLY ODD columns will be processed.";
    } else {
        column_filter_ = ColumnFilter::NONE;
        LOG(STATUS) << "Column filter disabled: All columns will be processed.";
    }

    LOG(STATUS) << "Near-Online Setup: Skip=" << skip_entries 
                << ", MaxEvents=" << (max_events_ > 0 ? std::to_string(max_events_) : "Unlimited");

    // Check for custom explicit file list
    std::vector<std::string> file_paths;
    if(config_.has("file_names")) {
        file_paths = config_.getArray<std::string>("file_names");
        LOG(STATUS) << "Custom file_names provided. Ignoring base_path and run_number multi-merge configuration.";
    }

    data_buffer_.resize(n_planes);
    num_entries_.resize(n_planes);
    current_indices_.assign(n_planes, 0);
    ev_count = 0;

    // Get list of runs to merge (supports single int or array of ints)
    std::vector<int> run_numbers;
    if (file_paths.empty()) {
        run_numbers = config_.getArray<int>("run_number");
        LOG(STATUS) << "Multi-Run Merger active. Merging " << run_numbers.size() << " run dataset(s).";
    }

    // Outer Loop: Process each tracking detector plane sequentially
    for (size_t i = 0; i < n_planes; ++i) {
        auto chain = std::make_unique<TChain>("MALTA");
        chain->ResetBit(TObject::kCanDelete);
        chain->SetDirectory(nullptr);

        if (!file_paths.empty()) {
            // Case A: User provided explicit file list via config
            if (i < file_paths.size()) {
                chain->Add(file_paths[i].c_str());
                LOG(STATUS) << "Plane " << i << " [" << det_names_[i] << "] Loaded explicit path: " << file_paths[i];
            } else {
                throw InvalidValueError(config_, "file_names", "Not enough file paths provided for all detectors!");
            }
        } else {
            // Case B: Automated Multi-Run Stream Stitching based on run_number array
            std::string base_path = config_.get<std::string>("base_path");
            
            for (size_t r = 0; r < run_numbers.size(); ++r) {
                std::ostringstream ss;
                ss << base_path << "/run_" 
                   << std::setw(6) << std::setfill('0') << run_numbers[r] 
                   << "_" << i << ".root";
                std::string file_path = ss.str();
                
                chain->Add(file_path.c_str());
                LOG(STATUS) << "Plane " << i << " [" << det_names_[i] << "] Appended Stream: " << file_path;
            }
        }

        // Store file paths for chain recreation in online mode
        std::vector<std::string> paths;
        TObjArray* file_list = chain->GetListOfFiles();
        for(int j = 0; j < file_list->GetEntries(); j++) {
            paths.push_back(static_cast<TChainElement*>(file_list->At(j))->GetTitle());
        }
        chain_file_paths_.push_back(paths);

        // Validate complete chained dataset allocation.
        // Zero entries is allowed: MaltaDAQ may not have called AutoSave yet.
        // run() will refresh the chain and pick up entries as they arrive.
        num_entries_[i] = chain->GetEntries();
        if (num_entries_[i] == 0) {
            LOG(WARNING) << "Plane " << i << " [" << det_names_[i] << "] has 0 entries at startup."
                         << " Waiting for MaltaDAQ to write data...";
        } else {
            LOG(INFO) << "Plane " << i << " [" << det_names_[i] << "] Total Chained Entries = " << num_entries_[i];
        }

        current_indices_[i] = static_cast<long long int>(std::min(skip_entries, static_cast<size_t>(num_entries_[i])));

        data_buffer_[i].setBranchAddresses(chain.get());
        chains_.push_back(std::move(chain));
    }

    // Automatic window (and noise mask) from a pre-scan of the whole input
    if(auto_window_) {
        prescanTiming(run_numbers);
    }

    // Coincidence requirement (see run()): only non-DUT, non-auxiliary, non-passive planes must
    // agree on an l1id for it to count as a real event -- mirrors Module::get_regular_detectors(false).
    coincidence_required_.assign(n_planes, false);
    // ===== TEMPORARY 2026-09-10: pre-2026-09-03 behaviour for a cross-check =====
    // Leaving every plane at "not required" makes n_coincidence_planes_ stay 0, which the
    // branch below already treats as the old, accept-every-l1id behaviour. Restore this loop
    // (or the whole directory) from /home/hinata/package/backup_20260910_EventLoaderMALTA.
    // for (size_t i = 0; i < n_planes; ++i) {
    //     auto detector = get_detector(det_names_[i]);
    //     coincidence_required_[i] = !detector->hasRole(DetectorRole::DUT) &&
    //                                !detector->hasRole(DetectorRole::AUXILIARY) &&
    //                                !detector->hasRole(DetectorRole::PASSIVE);
    //     if (coincidence_required_[i]) n_coincidence_planes_++;
    // }
    // ===========================================================================
    if (n_coincidence_planes_ == 0) {
        LOG(WARNING) << "No non-DUT reference planes found among detector_names -- coincidence "
                     << "requirement disabled, every l1id will be accepted as an event (old behaviour).";
    } else {
        LOG(STATUS) << "Coincidence requirement: " << n_coincidence_planes_ << " reference plane(s) "
                    << "must agree on l1idC for an event to be accepted; DUT planes are exempt.";
    }

    last_refresh_time_ = std::chrono::steady_clock::now();

    // Trend profiles start with a small initial range and grow dynamically.
    // SetCanExtend lets ROOT double the range when a fill falls outside;
    // run() then rebins back to kTrendNBins so the bin count stays constant.
    static constexpr int kTrendNBins = 200;
    double x_start = static_cast<double>(skip_entries);

    hCoincidenceRateTrend = new TProfile("hCoincidenceRateTrend",
                                         "Coincidence Rate Trend;Event Number;Coincidence Rate [%]",
                                         kTrendNBins, x_start, x_start + kTrendNBins);
    hCoincidenceRateTrend->SetCanExtend(TH1::kAllAxes);

    hL1idAcceptanceRateTrend_ = new TProfile("hL1idAcceptanceRateTrend",
                                             "l1id Acceptance Rate Trend (100/candidates scanned per accepted event);"
                                             "Event Number;Acceptance Rate [%]",
                                             kTrendNBins, x_start, x_start + kTrendNBins);
    hL1idAcceptanceRateTrend_->SetCanExtend(TH1::kAllAxes);

    hL1idCVsEvent_ = new TProfile("hL1idCVsEvent",
                                   "Hardware Trigger Count vs Corryvreckan Event;"
                                   "Corryvreckan Event;l1idC (hardware trigger)",
                                   kTrendNBins, x_start, x_start + kTrendNBins);
    hL1idCVsEvent_->SetCanExtend(TH1::kAllAxes);

    hL1idCPlaneDelta_ = new TH1F("hL1idCPlaneDelta",
                                  "l1idC Sync across planes;"
                                  "max(l1idC) - min(l1idC) [triggers];Events",
                                  20, -0.5, 19.5);

    hTimerVsEvent_ = new TProfile("hTimerVsEvent",
                                   "Wall-clock Time vs Corryvreckan Event;"
                                   "Corryvreckan Event;Elapsed time [s]",
                                   kTrendNBins, x_start, x_start + kTrendNBins);
    hTimerVsEvent_->SetCanExtend(TH1::kAllAxes);

    for (size_t i = 0; i < n_planes; ++i) {
        std::string name  = "hHitsPerEventTrend_" + det_names_[i];
        std::string title = "Hits per event trend [" + det_names_[i] + "]"
                            ";Event Number;Mean hits per event";
        auto* p = new TProfile(name.c_str(), title.c_str(),
                               kTrendNBins, x_start, x_start + kTrendNBins);
        p->SetCanExtend(TH1::kAllAxes);
        hHitsPerEventTrend_.push_back(p);

        name  = "hHitsPerEventDist_" + det_names_[i];
        title = "Hits per event distribution [" + det_names_[i] + "]"
                ";Hits per event;Events";
        hHitsPerEventDist_.push_back(new TH1F(name.c_str(), title.c_str(), 100, -0.5, 99.5));

        name  = "hHitsPerL1DC_beforeROI_" + det_names_[i];
        title = "Hit pixels per L1DC before ROI cut [" + det_names_[i] + "]"
                ";Hit pixels per L1DC;Entries";
        hHitsPerL1DC_beforeROI_.push_back(new TH1F(name.c_str(), title.c_str(), 200, -0.5, 199.5));

        name  = "hHitTimeRaw_" + det_names_[i];
        title = "Hit time since L1A, all decoded hits (before mask / time window) [" + det_names_[i] + "]"
                ";bcid*25 + winid*3.125 + phase*0.39 [ns];Hits";
        hHitTimeRaw_.push_back(new TH1F(name.c_str(), title.c_str(), 1280, 0., 500.));

        name  = "hHitTimeKept_" + det_names_[i];
        title = "Hit time since L1A, hits kept (after mask and time window) [" + det_names_[i] + "]"
                ";bcid*25 + winid*3.125 + phase*0.39 [ns];Hits";
        hHitTimeKept_.push_back(new TH1F(name.c_str(), title.c_str(), 1280, 0., 500.));

        name  = "hHitsPerL1A_raw_" + det_names_[i];
        title = "Decoded hits per L1A, before mask / time window / ROI / coincidence [" + det_names_[i] + "]"
                ";Hits per L1A;L1As";
        hHitsPerL1A_raw_.push_back(new TH1F(name.c_str(), title.c_str(), 200, -0.5, 199.5));

        if(auto_window_) {
            const auto& pt = plane_timing_[i];
            name = "hHitTimeWindowScan_" + det_names_[i];
            title = "Pre-scan: hit time since L1A, all decoded hits of the input [" + det_names_[i] +
                    "] (window determination);bcid*25 + winid*3.125 + phase*0.39 [ns];Hits / 3.125 ns";
            auto* hs = new TH1D(name.c_str(), title.c_str(), kScanBins, 0., kScanBins * kScanBin);
            name = "hHitTimeSignal_" + det_names_[i];
            title = "Pre-scan: background-subtracted hit time (n - b, not clipped) [" + det_names_[i] +
                    "];bcid*25 + winid*3.125 + phase*0.39 [ns];Hits / 3.125 ns";
            auto* hsig = new TH1D(name.c_str(), title.c_str(), kScanBins, 0., kScanBins * kScanBin);
            for(int k = 0; k < kScanBins; ++k) {
                hs->SetBinContent(k + 1, pt.n[static_cast<size_t>(k)]);
                hsig->SetBinContent(k + 1, pt.n[static_cast<size_t>(k)] - pt.win.b);
            }
            hs->SetEntries(pt.n_hits);
            hHitTimeWindowScan_.push_back(hs);
            hHitTimeSignal_.push_back(hsig);
        }
        if(window_hitmaps_ && (auto_window_ || use_hit_time_window_)) {
            auto det = get_detector(det_names_[i]);
            const int nc = det->nPixels().X(), nr = det->nPixels().Y();
            auto book2 = [&](const std::string& n, const std::string& t) {
                return new TH2F((n + "_" + det_names_[i]).c_str(),
                                (t + " [" + det_names_[i] + "];column;row").c_str(),
                                nc, -0.5, nc - 0.5, nr, -0.5, nr - 0.5);
            };
            hHitmapRemoved_.push_back(book2("hHitmapRemoved", "Hits removed by the time window (after mask)"));
            hHitmapKept_.push_back(book2("hHitmapKept", "Hits kept by the time window (after mask)"));
            if(auto_window_) {
                auto* hsb = book2("hHitmapSideband", "Pre-scan: sideband hits (noise only)");
                const auto& sbm = sideband_map_[i];
                for(int c = 0; c < nc; ++c) {
                    for(int r = 0; r < nr; ++r) {
                        const double v = sbm[static_cast<size_t>(c * nr + r)];
                        if(v > 0) hsb->SetBinContent(c + 1, r + 1, v);
                    }
                }
                hHitmapSideband_.push_back(hsb);
                auto* hm = book2("hNoiseMask", "Pixels masked by the noise mask (1 = masked)");
                for(const auto& [c, r] : noise_masked_pixels_[i]) {
                    hm->SetBinContent(c + 1, r + 1, 1.);
                }
                hNoiseMask_.push_back(hm);
            }
        }

        name  = "hHitsPerL1DC_afterROI_" + det_names_[i];
        title = "Hit pixels per L1DC after ROI cut [" + det_names_[i] + "]"
                ";Hit pixels per L1DC;Entries";
        hHitsPerL1DC_afterROI_.push_back(new TH1F(name.c_str(), title.c_str(), 200, -0.5, 199.5));

        // TEMPORARY investigation-only: address-decode diagnostic histograms (work order v2). Only fields that
        // cannot be reconstructed downstream from (column, row) are captured here -- the rest of the diagnosis
        // lives in the AnalysisMALTADecoding module. Booked only when enable_diagnostics_ is set (default true).
        if(enable_diagnostics_) {
            const std::string& det = det_names_[i];

            hDuplicateFlag_.push_back(new TH1F(
                ("hDuplicateFlag_" + det).c_str(), ("isDuplicate [" + det + "];isDuplicate;Words").c_str(), 2, -0.5, 1.5));
            hPixPopcount_.push_back(new TH1F(("hPixPopcount_" + det).c_str(),
                                             ("Bits set in pixel word [" + det + "];Bits set in pixel word;Words").c_str(),
                                             17,
                                             -0.5,
                                             16.5));
            hBcidRaw_.push_back(new TH1F(
                ("hBcidRaw_" + det).c_str(), ("bcid [" + det + "];bcid;Words").c_str(), 64, -0.5, 63.5));
            hWinidRaw_.push_back(new TH1F(
                ("hWinidRaw_" + det).c_str(), ("winid [" + det + "];winid;Words").c_str(), 256, -0.5, 255.5));
            hPhaseRaw_.push_back(new TH1F(
                ("hPhaseRaw_" + det).c_str(), ("phase [" + det + "];phase;Words").c_str(), 16, -0.5, 15.5));

            hGroupRaw_.push_back(new TH1F(
                ("hGroupRaw_" + det).c_str(), ("group [" + det + "];group;Hits").c_str(), 32, -0.5, 31.5));
            hHitmapRaw_.push_back(new TH2F(("hHitmapRaw_" + det).c_str(),
                                           ("Raw hitmap (no cuts) [" + det + "];column;row").c_str(),
                                           512,
                                           -0.5,
                                           511.5,
                                           800,
                                           -300.5,
                                           499.5));
        }
    }
}

void EventLoaderMALTA::decodeAndStore(const HitData& data, PixelVector& hits, const std::string& det_name, size_t plane_idx) {

    // TEMPORARY investigation-only: word-level diagnostics (see work order). Observation only.
    if (enable_diagnostics_) {
        hDuplicateFlag_[plane_idx]->Fill(static_cast<double>(data.isDuplicate));
    }

    if (data.isDuplicate == 1) return;

    if (enable_diagnostics_) {
        const int npix = __builtin_popcount(static_cast<unsigned int>(data.pixel) & 0xFFFFu);
        hPixPopcount_[plane_idx]->Fill(npix);
        hBcidRaw_[plane_idx]->Fill(static_cast<double>(data.bcid));
        hWinidRaw_[plane_idx]->Fill(static_cast<double>(data.winid));
        hPhaseRaw_[plane_idx]->Fill(static_cast<double>(data.phase));
    }

    // get detector information
    auto detector = get_detector(det_name);

    for (int pix = 0; pix < 16; pix++) {
        if (((data.pixel >> pix) & 1) == 0) continue;

        // TEMPORARY investigation-only: hit-level diagnostics (work order v2). Computed independently from the
        // real xpos/ypos below (identical formula) so they can be filled before column_filter_/masked(),
        // without touching the existing decode logic or its ordering at all.
        if (enable_diagnostics_) {
            int dxpos = static_cast<int>(data.dcolumn) * 2 + (pix > 7 ? 1 : 0);
            int dypos = static_cast<int>(data.group) * 16 + (data.parity == 1 ? 8 : 0) + (pix % 8);
            if (real_data_) dypos -= 288;

            hGroupRaw_[plane_idx]->Fill(static_cast<double>(data.group));
            hHitmapRaw_[plane_idx]->Fill(dxpos, dypos);
        }

        // raw hit time since the L1A (before time_offset): filled for every decoded hit
        const double time_raw = static_cast<double>(data.bcid) * 25.0 + static_cast<double>(data.winid) * 3.125 +
                                static_cast<double>(data.phase) * 0.39;
        hHitTimeRaw_[plane_idx]->Fill(time_raw);
        raw_hit_count_[plane_idx]++;

        int xpos = static_cast<int>(data.dcolumn) * 2;
        if (pix > 7) xpos += 1;

        if (column_filter_ == ColumnFilter::EVEN && xpos % 2 != 0) continue;
        if (column_filter_ == ColumnFilter::ODD && xpos % 2 == 0) continue;

        int ypos = static_cast<int>(data.group) * 16;
        if (data.parity == 1) ypos += 8;
        switch(pix) {
            case 0: case 8:  ypos += 0; break; case 1: case 9:  ypos += 1; break;
            case 2: case 10: ypos += 2; break; case 3: case 11: ypos += 3; break;
            case 4: case 12: ypos += 4; break; case 5: case 13: ypos += 5; break;
            case 6: case 14: ypos += 6; break; case 7: case 15: ypos += 7; break;
            default: break;
        }
        if (real_data_) ypos -= 288;

        // Masking step
        if (detector->masked(xpos, ypos)) {
            LOG(TRACE) << "Masking pixel (col, row) = (" << xpos << ", " << ypos << ")";
            continue;
        }

        // In-time window (hit-level, like the mask): on the raw time, before time_offset
        if(use_hit_time_window_) {
            n_hits_time_checked_[plane_idx]++;
            const bool outside = (time_raw < hit_time_min_[plane_idx] || time_raw > hit_time_max_[plane_idx]);
            if(!hHitmapRemoved_.empty()) {
                (outside ? hHitmapRemoved_ : hHitmapKept_)[plane_idx]->Fill(static_cast<double>(xpos), static_cast<double>(ypos));
            }
            if(outside) {
                n_hits_time_removed_[plane_idx]++;
                LOG(TRACE) << "Dropping hit (col, row) = (" << xpos << ", " << ypos << ") outside time window, t = "
                           << Units::display(time_raw, "ns");
                continue;
            }
        }
        hHitTimeKept_[plane_idx]->Fill(time_raw);

        double time_ns = time_raw;
        // Per-plane time offset from the geometry file (time_offset, default 0), as in the other event loaders:
        // timestamp = raw + time_offset. raw() still carries the original bcid.
        time_ns += detector->timeOffset();

        // MALTA hits carry no charge-equivalent (ToT/ADC) value, so the Pixel's raw() field, which would otherwise
        // hold that, is repurposed here to carry the original bcid instead (needed for debugging, e.g. ClusterDump).
        // winid/phase are not stored separately but can be recovered from (timestamp - bcid * 25ns), since they were
        // folded into time_ns using the same formula above.
        hits.push_back(std::make_shared<Pixel>(det_name, xpos, ypos, static_cast<int>(data.bcid), 1, time_ns));
    }
}

// Window from a 3.125 ns time histogram n (bins [k*3.125, (k+1)*3.125) ns, last bin closed at 500 ns), as
// plot_daq_timing_window.py: flat background b = mean of the bins whose centre is in [sb0, sb1) or [sb2, sb3);
// signal s = n - b (not clipped); lower edge = first bin edge going left from the peak bin with
// (signal below) <= (1 - contain)/2 * total signal, upper edge likewise going right.
EventLoaderMALTA::WindowResult
EventLoaderMALTA::sidebandWindow(const std::vector<double>& n, const std::vector<double>& sb, double contain) {
    WindowResult w;
    const size_t nb = n.size();
    std::vector<double> sbv;
    for(size_t k = 0; k < nb; ++k) {
        const double xc = (static_cast<double>(k) + 0.5) * kScanBin;
        if((xc >= sb[0] && xc < sb[1]) || (xc >= sb[2] && xc < sb[3])) {
            sbv.push_back(n[k]);
        }
    }
    w.nsb = static_cast<int>(sbv.size());
    if(sbv.empty()) {
        return w;
    }
    double mean = 0;
    for(auto v : sbv) mean += v;
    mean /= static_cast<double>(sbv.size());
    double var = 0;
    for(auto v : sbv) var += (v - mean) * (v - mean);
    w.b = mean;
    w.db = sbv.size() > 1 ? std::sqrt(var / static_cast<double>(sbv.size() - 1)) / std::sqrt(static_cast<double>(sbv.size())) : 0.;

    std::vector<double> below(nb + 1, 0.);
    for(size_t k = 0; k < nb; ++k) {
        below[k + 1] = below[k] + (n[k] - w.b);
    }
    const double tot = below[nb];
    const double q = (1. - contain) / 2.;
    const size_t k0 = static_cast<size_t>(std::distance(n.begin(), std::max_element(n.begin(), n.end())));
    size_t klo = 0, khi = nb;
    bool found_lo = false, found_hi = false;
    for(size_t k = k0 + 1; k-- > 0;) {
        if(below[k] <= q * tot) {
            klo = k;
            found_lo = true;
            break;
        }
    }
    for(size_t k = k0 + 1; k <= nb; ++k) {
        if(tot - below[k] <= q * tot) {
            khi = k;
            found_hi = true;
            break;
        }
    }
    w.lo = static_cast<double>(klo) * kScanBin;
    w.hi = static_cast<double>(khi) * kScanBin;
    w.Stot = tot;
    w.peak = (static_cast<double>(k0) + 0.5) * kScanBin;
    int nin = 0;
    for(size_t k = 0; k < nb; ++k) {
        const double xc = (static_cast<double>(k) + 0.5) * kScanBin;
        if(xc > w.lo && xc < w.hi) {
            w.S += n[k] - w.b;
            nin++;
        }
    }
    w.Bw = w.b * nin;
    w.ok = found_lo && found_hi && tot > 0;
    return w;
}

void EventLoaderMALTA::prescanTiming(const std::vector<int>& run_numbers) {
    const size_t n_planes = det_names_.size();
    plane_timing_.assign(n_planes, PlaneTiming());
    noise_masked_pixels_.assign(n_planes, {});
    sideband_map_.assign(n_planes, {});
    hit_time_min_.assign(n_planes, 0.);
    hit_time_max_.assign(n_planes, 0.);
    const auto& sb = window_sidebands_;
    const double sblen = (sb[1] - sb[0]) + (sb[3] - sb[2]);
    // sideband variations (systematic of the edges): narrower, wider, early sideband only, late sideband only
    const std::vector<std::vector<double>> sb_var = {{sb[0], sb[1] - 20., sb[2] + 30., sb[3]},
                                                     {sb[0], sb[1] + 20., sb[2] - 30., sb[3]},
                                                     {sb[0], sb[1], sb[3], sb[3]},
                                                     {sb[0], sb[0], sb[2], sb[3]}};
    LOG(STATUS) << "Pre-scan of the input for the hit time window (contain " << window_contain_ << ", sidebands "
                << Units::display(sb[0], "ns") << "-" << Units::display(sb[1], "ns") << " and "
                << Units::display(sb[2], "ns") << "-" << Units::display(sb[3], "ns") << ")"
                << (noise_mask_ ? " and the noise mask" : "") << " ...";

    struct Hit {
        double t;
        int col, row;
    };
    // all decoded hits (isDuplicate skipped, every set bit) of the given files, as decodeAndStore
    auto read_hits = [&](const std::vector<std::string>& paths) {
        std::vector<Hit> hits;
        TChain c("MALTA");
        c.SetDirectory(nullptr);
        for(const auto& p : paths) {
            c.Add(p.c_str());
        }
        UInt_t pixel = 0, group = 0, parity = 0, dcolumn = 0, bcid = 0, winid = 0, phase = 0, isDuplicate = 0;
        c.SetBranchStatus("*", false);
        for(const char* b : {"pixel", "group", "parity", "dcolumn", "bcid", "winid", "phase", "isDuplicate"}) {
            c.SetBranchStatus(b, true);
        }
        c.SetBranchAddress("pixel", &pixel);
        c.SetBranchAddress("group", &group);
        c.SetBranchAddress("parity", &parity);
        c.SetBranchAddress("dcolumn", &dcolumn);
        c.SetBranchAddress("bcid", &bcid);
        c.SetBranchAddress("winid", &winid);
        c.SetBranchAddress("phase", &phase);
        c.SetBranchAddress("isDuplicate", &isDuplicate);
        const Long64_t ne = c.GetEntries();
        for(Long64_t e = 0; e < ne; ++e) {
            c.GetEntry(e);
            if(isDuplicate == 1) continue;
            const double t =
                static_cast<double>(bcid) * 25.0 + static_cast<double>(winid) * 3.125 + static_cast<double>(phase) * 0.39;
            for(int pix = 0; pix < 16; ++pix) {
                if(((pixel >> pix) & 1) == 0) continue;
                const int col = static_cast<int>(dcolumn) * 2 + (pix > 7 ? 1 : 0);
                int row = static_cast<int>(group) * 16 + (parity == 1 ? 8 : 0) + (pix % 8);
                if(real_data_) row -= 288;
                hits.push_back({t, col, row});
            }
        }
        c.ResetBranchAddresses();
        return hits;
    };
    // bin of numpy.histogram(t, bins = arange(0, 500 + 3.125/2, 3.125)): [k, k+1) * 3.125, last bin closed; -1 = outside
    auto scan_bin = [](double t) -> int {
        const double top = kScanBins * kScanBin;
        if(t < 0. || t > top) return -1;
        if(t == top) return kScanBins - 1;
        int k = static_cast<int>(std::floor(t / kScanBin));
        if(k > 0 && t < k * kScanBin) k--;
        if(k < kScanBins - 1 && t >= (k + 1) * kScanBin) k++;
        return std::clamp(k, 0, kScanBins - 1);
    };

    for(size_t i = 0; i < n_planes; ++i) {
        auto& pt = plane_timing_[i];
        const auto hits = read_hits(chain_file_paths_[i]);
        pt.n.assign(kScanBins, 0.);
        for(const auto& h : hits) {
            const int k = scan_bin(h.t);
            if(k >= 0) pt.n[static_cast<size_t>(k)] += 1.;
        }
        for(auto v : pt.n) pt.n_hits += v;
        pt.win = sidebandWindow(pt.n, sb, window_contain_);
        for(const auto& v : sb_var) {
            pt.sb_var.push_back(sidebandWindow(pt.n, v, window_contain_));
        }
        pt.c99 = sidebandWindow(pt.n, sb, 0.99);
        pt.c999 = sidebandWindow(pt.n, sb, 0.999);
        if(!pt.win.ok) {
            throw ModuleError("Plane " + det_names_[i] + ": no hit time window found in the pre-scan (" +
                              std::to_string(static_cast<long long>(pt.n_hits)) + " hits)");
        }
        hit_time_min_[i] = pt.win.lo;
        hit_time_max_[i] = pt.win.hi;
        LOG(STATUS) << "Plane " << i << " [" << det_names_[i] << "] auto window " << Units::display(pt.win.lo, "ns") << " - "
                    << Units::display(pt.win.hi, "ns") << " (peak " << pt.win.peak << " ns, b = " << pt.win.b << " +- "
                    << pt.win.db << " hits/bin, contamination " << 100. * pt.win.Bw / pt.win.S << " %; sideband variations: lo "
                    << pt.sb_var[0].lo << "/" << pt.sb_var[1].lo << "/" << pt.sb_var[2].lo << "/" << pt.sb_var[3].lo << ", hi "
                    << pt.sb_var[0].hi << "/" << pt.sb_var[1].hi << "/" << pt.sb_var[2].hi << "/" << pt.sb_var[3].hi
                    << " ns)";

        // per-pixel sideband and in-window hits
        auto det = get_detector(det_names_[i]);
        const int nc = det->nPixels().X(), nr = det->nPixels().Y();
        const double lo = pt.win.lo, hi = pt.win.hi;
        auto pixel_maps = [&](const std::vector<Hit>& hv, std::vector<double>& sbm, std::vector<double>& inm) {
            sbm.assign(static_cast<size_t>(nc * nr), 0.);
            inm.assign(static_cast<size_t>(nc * nr), 0.);
            for(const auto& h : hv) {
                if(h.col < 0 || h.col >= nc || h.row < 0 || h.row >= nr) continue;
                const size_t idx = static_cast<size_t>(h.col * nr + h.row);
                if((h.t >= sb[0] && h.t < sb[1]) || (h.t >= sb[2] && h.t < sb[3])) sbm[idx] += 1.;
                if(h.t >= lo && h.t <= hi) inm[idx] += 1.;
            }
        };
        std::vector<double> inm;
        pixel_maps(hits, sideband_map_[i], inm);
        if(!noise_mask_) continue;

        const auto& sbm = sideband_map_[i];
        const size_t np = sbm.size();
        std::vector<double> N(np), S(np);
        double Ntot = 0, INtot = 0;
        for(size_t p = 0; p < np; ++p) {
            N[p] = sbm[p] * (hi - lo) / sblen;
            Ntot += N[p];
            INtot += inm[p];
        }
        std::vector<double> inr;
        if(noise_mask_ref_run_ >= 0) {
            std::ostringstream ss;
            ss << config_.get<std::string>("base_path") << "/run_" << std::setw(6) << std::setfill('0') << noise_mask_ref_run_
               << "_" << i << ".root";
            std::vector<double> sbr;
            pixel_maps(read_hits({ss.str()}), sbr, inr);
            double INrtot = 0;
            for(auto v : inr) INrtot += v;
            const double scale = std::max(INtot - Ntot, 1.) / std::max(INrtot, 1.);
            for(size_t p = 0; p < np; ++p) S[p] = inr[p] * scale;
        } else {
            for(size_t p = 0; p < np; ++p) S[p] = std::max(inm[p] - N[p], 0.);
        }
        double Stot = 0, Nm = 0, Sm = 0, INrtot = 0, INrm = 0;
        for(size_t p = 0; p < np; ++p) {
            Stot += S[p];
            if(!inr.empty()) INrtot += inr[p];
            if(N[p] >= noise_mask_ratio_ * S[p] && sbm[p] >= noise_mask_min_sb_) {
                const int c = static_cast<int>(p) / nr, r = static_cast<int>(p) % nr;
                noise_masked_pixels_[i].emplace_back(c, r);
                det->maskChannel(c, r);
                Nm += N[p];
                Sm += S[p];
                if(!inr.empty()) INrm += inr[p];
            }
        }
        pt.noise_mask_pixels = static_cast<int>(noise_masked_pixels_[i].size());
        pt.noise_in_window = Ntot;
        pt.signal_in_window = Stot;
        pt.noise_removed_frac = Ntot > 0 ? Nm / Ntot : 0.;
        pt.signal_lost_frac = Stot > 0 ? Sm / Stot : 0.;
        pt.ref_signal_lost_frac = INrtot > 0 ? INrm / INrtot : 0.;
        // the selected pixels in the corry mask format, in the module output directory
        const std::string mpath = createOutputFile("noise_mask_" + det_names_[i] + ".txt");
        std::ofstream mf(mpath);
        for(const auto& [c, r] : noise_masked_pixels_[i]) {
            mf << "p\t" << c << "\t" << r << "\n";
        }
        LOG(STATUS) << "Plane " << i << " [" << det_names_[i] << "] noise mask: " << pt.noise_mask_pixels
                    << " pixels (N >= " << noise_mask_ratio_ << " S, >= " << noise_mask_min_sb_ << " sideband hits, S from "
                    << (noise_mask_ref_run_ >= 0 ? "run " + std::to_string(noise_mask_ref_run_) : std::string("this input"))
                    << "): expected noise in the window " << Ntot << " hits (" << (Stot > 0 ? 100. * Ntot / Stot : 0.)
                    << " % of the signal), removes " << 100. * pt.noise_removed_frac << " % of it, loses "
                    << 100. * pt.signal_lost_frac << " % of the signal -> " << mpath;
    }
    use_hit_time_window_ = true;
    (void)run_numbers;
}

void EventLoaderMALTA::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    if(auto_window_ || use_hit_time_window_) {
        // one row per plane: the window and what it did
        auto* tree = new TTree("windowSummary", "hit time window (and noise mask) per plane");
        std::string t_plane;
        double t_lo = 0, t_hi = 0, t_b = 0, t_db = 0, t_S = 0, t_Bw = 0, t_contam = 0, t_Stot = 0, t_nhits = 0, t_peak = 0;
        double t_lo_var[4] = {0, 0, 0, 0}, t_hi_var[4] = {0, 0, 0, 0}, t_lo99 = 0, t_hi99 = 0, t_lo999 = 0, t_hi999 = 0;
        long long t_checked = 0, t_removed = 0;
        int t_auto = auto_window_ ? 1 : 0, t_nsb = 0, t_nmask = 0;
        double t_noise = 0, t_signal = 0, t_noise_removed = 0, t_signal_lost = 0, t_ref_signal_lost = 0;
        tree->Branch("plane", &t_plane);
        tree->Branch("auto", &t_auto);
        tree->Branch("lo", &t_lo);
        tree->Branch("hi", &t_hi);
        tree->Branch("b", &t_b);
        tree->Branch("db", &t_db);
        tree->Branch("nsb", &t_nsb);
        tree->Branch("S", &t_S);
        tree->Branch("Bw", &t_Bw);
        tree->Branch("contam", &t_contam);
        tree->Branch("Stot", &t_Stot);
        tree->Branch("n_hits", &t_nhits);
        tree->Branch("peak", &t_peak);
        tree->Branch("lo_var", t_lo_var, "lo_var[4]/D");
        tree->Branch("hi_var", t_hi_var, "hi_var[4]/D");
        tree->Branch("lo99", &t_lo99);
        tree->Branch("hi99", &t_hi99);
        tree->Branch("lo999", &t_lo999);
        tree->Branch("hi999", &t_hi999);
        tree->Branch("hits_checked", &t_checked);
        tree->Branch("hits_removed", &t_removed);
        tree->Branch("noise_mask_pixels", &t_nmask);
        tree->Branch("noise_in_window", &t_noise);
        tree->Branch("signal_in_window", &t_signal);
        tree->Branch("noise_removed_frac", &t_noise_removed);
        tree->Branch("signal_lost_frac", &t_signal_lost);
        tree->Branch("ref_signal_lost_frac", &t_ref_signal_lost);
        for(size_t i = 0; i < det_names_.size(); ++i) {
            t_plane = det_names_[i];
            t_lo = hit_time_min_[i];
            t_hi = hit_time_max_[i];
            t_checked = n_hits_time_checked_[i];
            t_removed = n_hits_time_removed_[i];
            if(auto_window_) {
                const auto& pt = plane_timing_[i];
                t_b = pt.win.b;
                t_db = pt.win.db;
                t_nsb = pt.win.nsb;
                t_S = pt.win.S;
                t_Bw = pt.win.Bw;
                t_contam = pt.win.S != 0 ? pt.win.Bw / pt.win.S : 0.;
                t_Stot = pt.win.Stot;
                t_nhits = pt.n_hits;
                t_peak = pt.win.peak;
                for(size_t v = 0; v < 4; ++v) {
                    t_lo_var[v] = pt.sb_var[v].lo;
                    t_hi_var[v] = pt.sb_var[v].hi;
                }
                t_lo99 = pt.c99.lo;
                t_hi99 = pt.c99.hi;
                t_lo999 = pt.c999.lo;
                t_hi999 = pt.c999.hi;
                t_nmask = pt.noise_mask_pixels;
                t_noise = pt.noise_in_window;
                t_signal = pt.signal_in_window;
                t_noise_removed = pt.noise_removed_frac;
                t_signal_lost = pt.signal_lost_frac;
                t_ref_signal_lost = pt.ref_signal_lost_frac;
            }
            tree->Fill();
        }
    }
    if(use_hit_time_window_) {
        for(size_t i = 0; i < det_names_.size(); ++i) {
            const auto chk = n_hits_time_checked_[i];
            LOG(STATUS) << "Plane " << i << " [" << det_names_[i] << "] hit time window "
                        << Units::display(hit_time_min_[i], "ns") << " - " << Units::display(hit_time_max_[i], "ns")
                        << ": removed " << n_hits_time_removed_[i] << " of " << chk << " hits ("
                        << (chk > 0 ? 100.0 * static_cast<double>(n_hits_time_removed_[i]) / static_cast<double>(chk) : 0.0)
                        << " %)";
        }
    }
    for(auto& chain : chains_) {
        if(chain) {
            chain->ResetBranchAddresses();
            // TChain::LoadTree() calls SetDirectory(fFile) internally, registering
            // the chain in the input file's directory. Without this call, when
            // TChain::~TChain() closes the file, TFile::Close() would find the
            // chain in the directory and try to delete it — causing a double-free.
            chain->SetDirectory(nullptr);
            if(TTree* tree = chain->GetTree()) {
                tree->SetDirectory(nullptr);
            }
            chain.reset();
        }
    }
    chains_.clear();
}

StatusCode EventLoaderMALTA::run(const std::shared_ptr<Clipboard>& clipboard) {

    if (max_events_ > 0 && ev_count >= max_events_) {
        LOG(STATUS) << "Reached max_events (" << max_events_ << "). Ending run.";

        auto dummy_event = std::make_shared<Event>(0, 0);
        clipboard->putEvent(dummy_event);

        return StatusCode::EndRun;
    }

    size_t n_planes = chains_.size();

    // Select which branch to use as the event-grouping trigger ID.
    // For real hardware, l1idC is the 32-bit non-wrapping counter (avoids 12-bit rollover).
    // For simulation data where l1idC is not written (always 0), set use_l1id=true to
    // use l1id instead.
    auto triggerID = [&](size_t i) -> uint32_t {
        return use_l1id_ ? data_buffer_[i].l1id : data_buffer_[i].l1idC;
    };

    uint32_t target_l1id = 0xFFFFFFFF;
    double wall_clock_time = 0.0;
    bool has_wall_clock_time = false;
    std::vector<PixelVector> all_hits_vec(n_planes);
    long long candidates_this_call = 0;

    // Scan forward through l1ids until a real coincident event is found (every
    // coincidence_required_ plane -- i.e. every non-DUT reference plane -- has a hit at that
    // l1id, and no hit falls outside ROI), or data runs out. Single-plane noise/dark-count hits
    // (an l1id only one plane happens to have) and ROI-violated l1ids are discarded here and
    // never become a corryvreckan Event: this is what makes ev_count -- and the framework's own
    // number_of_events -- mean "real coincident events" rather than "l1ids attempted", and keeps
    // per-plane cluster-count trend plots (e.g. OnlineMonitor's Timeline) from being dominated by
    // degenerate zero-hit points. DUT planes are always exempt from the coincidence requirement:
    // requiring the DUT to match too would systematically discard genuine DUT-inefficiency
    // events, destroying the ability to measure DUT efficiency downstream. A single run() call
    // can therefore silently consume many discarded l1ids before returning.
    while (true) {
        target_l1id = 0xFFFFFFFF;
        uint32_t max_l1idC_scan = 0;
        bool any_data_left = false;

        for (size_t i = 0; i < n_planes; ++i) {
            if (current_indices_[i] < num_entries_[i]) {
                any_data_left = true;
                chains_[i]->GetEntry(current_indices_[i]);
                uint32_t current_l1id = triggerID(i);

                if (current_l1id < target_l1id) target_l1id = current_l1id;
                if (current_l1id > max_l1idC_scan) max_l1idC_scan = current_l1id;
            }
        }

        has_wall_clock_time = false;
        if (any_data_left) {
            double ev_abs = static_cast<double>(ev_count + skip_entries_);
            if (hL1idCVsEvent_)    hL1idCVsEvent_->Fill(ev_abs, static_cast<double>(target_l1id));
            if (hL1idCPlaneDelta_) hL1idCPlaneDelta_->Fill(static_cast<double>(max_l1idC_scan - target_l1id));

            // timer: wall-clock seconds since run start (from MaltaDAQ).
            // Use the first plane that has an entry matching target_l1id.
            for (size_t i = 0; i < n_planes; ++i) {
                if (current_indices_[i] < num_entries_[i] &&
                    triggerID(i) == target_l1id) {
                    wall_clock_time = static_cast<double>(data_buffer_[i].timer);
                    has_wall_clock_time = true;
                    if (hTimerVsEvent_) hTimerVsEvent_->Fill(ev_abs, wall_clock_time);
                    break;
                }
            }
        }

        // If no data is currently available, try to refresh the chains to pick up
        // new entries written by MaltaDAQ (AutoSave flushes the TTree key ~1 s).
        // Refresh is throttled to at most once every 200 ms to avoid excessive I/O.
        if (!any_data_left) {
            auto now = std::chrono::steady_clock::now();
            double ms_elapsed = std::chrono::duration<double, std::milli>(now - last_refresh_time_).count();
            if (ms_elapsed >= 200.0) {
                bool any_new_entries = false;
                for (size_t i = 0; i < n_planes; ++i) {
                    Long64_t before = num_entries_[i];

                    // Recreate the chain from scratch so ROOT reads a fresh file header.
                    // TChain::Refresh() updates the entry count but leaves the internal
                    // TTree's fEntries stale, causing GetEntry() to silently skip new rows.
                    auto fresh = std::make_unique<TChain>("MALTA");
                    fresh->ResetBit(TObject::kCanDelete);
                    fresh->SetDirectory(nullptr);
                    for (const auto& path : chain_file_paths_[i]) {
                        fresh->Add(path.c_str());
                    }
                    Long64_t new_entries = fresh->GetEntries();

                    if (new_entries > before) {
                        chains_[i]->ResetBranchAddresses();
                        chains_[i] = std::move(fresh);
                        data_buffer_[i].setBranchAddresses(chains_[i].get());
                        num_entries_[i] = new_entries;
                        any_new_entries = true;
                        LOG(DEBUG) << "Plane " << i << " [" << det_names_[i] << "] chain refreshed: "
                                   << before << " -> " << new_entries << " entries";
                    }
                }
                last_refresh_time_ = now;
                // Re-scan for the minimum L1ID after refresh
                for (size_t i = 0; i < n_planes; ++i) {
                    if (current_indices_[i] < num_entries_[i]) {
                        any_data_left = true;
                        chains_[i]->GetEntry(current_indices_[i]);
                        uint32_t current_l1id = triggerID(i);
                        if (current_l1id < target_l1id) {
                            target_l1id = current_l1id;
                        }
                    }
                }
                if (!any_data_left && !any_new_entries && !online_mode_) {
                    LOG(STATUS) << "All data consumed. Ending run.";
                    clipboard->putEvent(std::make_shared<Event>(0, 0));
                    return StatusCode::EndRun;
                }
            }
            if (!any_data_left) {
                if(!online_mode_) {
                    clipboard->putEvent(std::make_shared<Event>(0, 0));
                    return StatusCode::EndRun;
                }
                // Wait for MaltaDAQ in short slices, letting ROOT handle GUI events in between.
                // A DeadTime return skips every module after this one -- OnlineMonitor included --
                // so without this its window would ignore clicks for as long as no data arrives
                // (most of the time between two DAQ flushes). No-op when there is no GUI.
                for (int slice = 0; slice < 5; ++slice) {
                    std::this_thread::sleep_for(std::chrono::milliseconds(10));
                    gSystem->ProcessEvents();
                }
                return StatusCode::DeadTime;
            }
        }

        // A genuine candidate l1id (some plane really had an entry for it) -- count it towards the
        // acceptance-rate diagnostic regardless of whether it survives the ROI/coincidence checks
        // below.
        candidates_this_call++;
        total_l1id_scanned_++;

        // Collect hits from all planes that match the target L1ID
        for (auto& hits : all_hits_vec) hits.clear();
        std::fill(raw_hit_count_.begin(), raw_hit_count_.end(), 0);
        for (size_t i = 0; i < n_planes; ++i) {
            if (current_indices_[i] >= num_entries_[i]) continue;

            // Compare the current entry's L1ID with the target L1ID
            if (triggerID(i) == target_l1id) {
                // get all hits for this L1ID in the current plane
                while (current_indices_[i] < num_entries_[i]) {
                    chains_[i]->GetEntry(current_indices_[i]);
                    if (triggerID(i) == target_l1id) {
                        decodeAndStore(data_buffer_[i], all_hits_vec[i], det_names_[i], i);
                        current_indices_[i]++;
                    } else {
                        break;
                    }
                }
            }
        }

        // Decoded hits per L1A before any cut (one entry per plane per scanned l1id, 0 if the plane has none)
        for (size_t i = 0; i < n_planes; ++i) {
            hHitsPerL1A_raw_[i]->Fill(static_cast<double>(raw_hit_count_[i]));
        }

        // Fill before-ROI histograms
        for (size_t i = 0; i < n_planes; ++i) {
            hHitsPerL1DC_beforeROI_[i]->Fill(static_cast<double>(all_hits_vec[i].size()));
        }

        // ROI filter: any hit outside ROI in any plane -> discard this l1id entirely (not just
        // clear its hits -- see run()'s doc comment above)
        bool roi_violation = false;
        for (size_t i = 0; i < n_planes && !roi_violation; ++i) {
            auto det = get_detector(det_names_[i]);
            for (const auto& pixel : all_hits_vec[i]) {
                if (!det->isWithinROI(pixel->column(), pixel->row())) {
                    roi_violation = true;
                    break;
                }
            }
        }
        if (roi_violation) {
            LOG(TRACE) << "L1ID " << target_l1id << ": hit outside ROI, discarding (not a real event)";
            continue;
        }

        // Coincidence requirement: every non-DUT reference plane must have a hit at target_l1id.
        bool coincident = true;
        if (n_coincidence_planes_ > 0) {
            for (size_t i = 0; i < n_planes; ++i) {
                if (coincidence_required_[i] && all_hits_vec[i].empty()) {
                    coincident = false;
                    break;
                }
            }
        }
        if (!coincident) {
            LOG(TRACE) << "L1ID " << target_l1id << ": not all reference planes coincide, discarding (noise)";
            continue;
        }

        // Fill after-ROI histograms (only for l1ids that passed both the ROI cut and the
        // coincidence requirement, i.e. that are about to become a real event)
        for (size_t i = 0; i < n_planes; ++i) {
            hHitsPerL1DC_afterROI_[i]->Fill(static_cast<double>(all_hits_vec[i].size()));
        }

        break; // found a real event
    }

   // Set the event time window based on the earliest and latest timestamps among the collected hits
    double actual_min = std::numeric_limits<double>::max();
    double actual_max = std::numeric_limits<double>::lowest();
    bool has_any_hits = false;

    for (const auto& hits : all_hits_vec) {
        for (const auto& p : hits) {
            actual_min = std::min(actual_min, p->timestamp());
            actual_max = std::max(actual_max, p->timestamp());
            has_any_hits = true;
        }
    }

    // time window is set to [min-10ns, max+10ns] to allow for some timing uncertainty and ensure all hits are included in the event
    double min_t = has_any_hits ? actual_min : 0;
    double max_t = has_any_hits ? actual_max : 100;

    // Clipboard requires an event object, we create one with the time window covering all hits and add the target L1ID as a trigger
    auto event = std::make_shared<Event>(min_t - 10.0, max_t + 10.0);
    event->addTrigger(target_l1id, min_t);
    if (has_wall_clock_time) {
        // Wall-clock seconds since run start, for run-long trend plots (e.g. TopupSearch).
        // Distinct from the event's own time window above, which is local to this L1ID.
        event->addTag("wall_clock_time", std::to_string(wall_clock_time));
    }
    clipboard->putEvent(event);

    // Update the clipboard with the collected hits for this event. Non-DUT planes are now
    // guaranteed non-empty by the coincidence requirement in the scan loop above, so
    // all_plane_have_hits effectively tracks DUT participation (with 0 configured DUTs, or a DUT
    // that happened to also register a hit, this is always true) -- i.e. hCoincidenceRateTrend
    // below is now closer to a live DUT-efficiency proxy than a reference-plane sync-health check.
    bool all_plane_have_hits = true;
    for (size_t i = 0; i < n_planes; ++i) {
        if (!all_hits_vec[i].empty()) {
            clipboard->putData(all_hits_vec[i], det_names_[i]);
        } else {
            all_plane_have_hits = false;
        }
    }

    total_ev_count++;
    if (all_plane_have_hits) coincidence_ev_count++;
    ev_count++;
    total_l1id_accepted_++;

    // Output the coincidence rate trend for monitoring synchronization health. The rate is calculated as the percentage of events where all planes have hits (coincidence) out of the total events processed.
    hCoincidenceRateTrend->Fill(static_cast<double>(ev_count + skip_entries_), (all_plane_have_hits ? 100.0 : 0.0));

    // l1id acceptance rate: how many candidates (real coincidences + discarded noise/ROI
    // violations) it took to find this one accepted event. 100% = every candidate scanned this
    // round was accepted immediately (no noise); a low value means many candidates were discarded
    // first -- see the member declaration in EventLoaderMALTA.h.
    hL1idAcceptanceRateTrend_->Fill(static_cast<double>(ev_count + skip_entries_),
                                    100.0 / static_cast<double>(candidates_this_call));

    for (size_t i = 0; i < n_planes; ++i) {
        double nhits = static_cast<double>(all_hits_vec[i].size());
        hHitsPerEventTrend_[i]->Fill(static_cast<double>(ev_count + skip_entries_), nhits);
        hHitsPerEventDist_[i]->Fill(nhits);
    }

    // Rebin trend profiles to maintain ~200 bins regardless of total event count.
    // SetCanExtend doubles the bin count when a fill falls outside the range;
    // this lambda merges them back down so the display stays readable.
    auto rebinTrend = [](TProfile* p) {
        if (!p) return;
        int n = p->GetNbinsX();
        if (n > 400) p->RebinX(n / 200);
    };
    rebinTrend(hCoincidenceRateTrend);
    rebinTrend(hL1idAcceptanceRateTrend_);
    rebinTrend(hL1idCVsEvent_);
    rebinTrend(hTimerVsEvent_);
    for (auto* p : hHitsPerEventTrend_) rebinTrend(p);

    if (ev_count % 1000 == 0 && ev_count > 0) {
        double rate = static_cast<double>(coincidence_ev_count) / total_ev_count * 100.0;
        double acceptance_rate = (total_l1id_scanned_ > 0)
                                      ? static_cast<double>(total_l1id_accepted_) / static_cast<double>(total_l1id_scanned_) * 100.0
                                      : 100.0;
        // Reference-plane sync is guaranteed by the coincidence requirement above (every accepted
        // event already has hits on every non-DUT plane), so this rate now reflects DUT
        // participation only: with n_coincidence_planes_ == n_planes (no DUT configured) it is
        // always 100%.
        LOG(INFO) << "Health Check: Run progress = " << ev_count << " events, DUT participation rate = "
                  << std::fixed << std::setprecision(2) << rate
                  << "%, l1id acceptance rate = " << acceptance_rate << "% ("
                  << total_l1id_accepted_ << "/" << total_l1id_scanned_ << " candidates)";

        if (n_coincidence_planes_ < n_planes && rate < 10.0) {
            LOG(WARNING) << "!!! WARNING: DUT participation rate is very low (" << rate
                         << "%). Check DUT connection, threshold, or alignment!";
        }
        if (n_coincidence_planes_ > 0 && acceptance_rate < 10.0) {
            LOG(WARNING) << "!!! WARNING: l1id acceptance rate is very low (" << acceptance_rate
                         << "%, " << total_l1id_scanned_ - total_l1id_accepted_
                         << " candidates discarded so far). Check per-plane noise rate or thresholds!";
        }
    }

    return StatusCode::Success;
}