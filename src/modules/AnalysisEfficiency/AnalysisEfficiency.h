/**
 * @file
 * @brief Definition of [AnalysisEfficiency] module
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 *
 * Contains minimal dummy module to use as a start for the development of your own module
 *
 * Refer to the User's Manual for more details.
 */

#include <iostream>

#include "core/module/Module.hpp"

#include <TDirectory.h>
#include "TEfficiency.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH2D.h"
#include "TNamed.h"
#include "TProfile2D.h"

namespace corryvreckan {
    /** @ingroup Modules
     * @brief Module to do function
     *
     * More detailed explanation of module
     */
    class AnalysisEfficiency : public Module {

    public:
        /**
         * @brief Constructor for this unique module
         * @param config Configuration object for this module as retrieved from the steering file
         * @param detector Pointer to the detector for this module instance
         */
        AnalysisEfficiency(Configuration& config, std::shared_ptr<Detector> detector);
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        std::shared_ptr<Detector> m_detector;

        TH1D* hPixelEfficiency;
        TH1D* hPixelEfficiencyMatrix;

        // Profile version
        TProfile2D* hPixelEfficiencyMap_trackPos_TProfile;
        TProfile2D* hPixelEfficiencyMap_inPixelROI_trackPos_TProfile;
        TProfile2D* hPixelEfficiencyMap_effROI_trackPos_TProfile;
        TProfile2D* hChipEfficiencyMap_trackPos_TProfile;
        TProfile2D* hPixelEfficiencyMatrix_TProfile;
        TProfile2D* hGlobalEfficiencyMap_trackPos_TProfile;

        // TEfficiency version
        TEfficiency* hPixelEfficiencyMap_trackPos;
        TEfficiency* hPixelEfficiencyMap_effROI_trackPos;
        TEfficiency* hChipEfficiencyMap_trackPos;
        TEfficiency* hGlobalEfficiencyMap_trackPos;

        TEfficiency* eTotalEfficiency;
        TEfficiency* eTotalEfficiency_inPixelROI;
        TEfficiency* efficiencyColumns;
        TEfficiency* efficiencyRows;
        TEfficiency* efficiencyVsTime;
        TEfficiency* efficiencyVsTimeLong;

        TH1D* hDistanceCluster;
        TH1D* hTimeDiffPrevTrack_assocCluster;
        TH1D* hTimeDiffPrevTrack_noAssocCluster;
        TH1D* hRowDiffPrevTrack_assocCluster;
        TH1D* hColDiffPrevTrack_assocCluster;
        TH1D* hRowDiffPrevTrack_noAssocCluster;
        TH1D* hColDiffPrevTrack_noAssocCluster;
        TH1D* hTrackTimeToPrevHit_matched;
        TH1D* hTrackTimeToPrevHit_notmatched;

        TH2D* hPosDiffPrevTrack_assocCluster;
        TH2D* hPosDiffPrevTrack_noAssocCluster;
        TH2D* hDistanceCluster_track;
        // Zoomed-in version of hDistanceCluster_track around +-0.4mm, mirroring hDist_trackCluster_2D_fine in
        // DUTAssociation. Independent of the accidental-rate feature.
        TH2D* hDistanceCluster_track_fine;
        TH2D* htimeRes_cluster_size;

        // fake rate plots
        TH1D* hFakePixelPerEvent;
        TH2D* fakePixelPerEventMap;
        TProfile* fakePixelPerEventVsTime;
        TProfile* fakePixelPerEventVsTimeLong;
        TH1D* hFakePixelCharge;
        TH1D* hFakeClusterPerEvent;
        TH1D* hFakeClusterCharge;
        TH1D* hFakeClusterSize;

        enum class FakeRateMethod {
            RADIUS,
            EDGE,
        } m_fake_rate_method;

        double m_chi2ndofCut, m_timeCutFrameEdge, spatial_cut_sensoredge, m_fake_rate_distance, m_charge_histo_range;
        int m_n_charge_bins, m_fake_rate_histo_range;
        ROOT::Math::XYPoint m_inpixelEdgeCut, m_inpixelBinSize;
        int m_maskedPixelDistanceCut = 1;
        int total_tracks = 0;
        int matched_tracks = 0;

        double last_track_timestamp = 0;
        double last_track_col = 0.;
        double last_track_row = 0.;
        double n_track = 0, n_chi2 = 0, n_dut = 0, n_roi = 0, n_masked = 0, n_frameedge = 0, n_requirecluster = 0;
        std::vector<std::string> require_associated_cluster_on_;
        std::optional<std::pair<int,int>> m_efficiency_roi_col_{};
        std::optional<std::pair<int,int>> m_efficiency_roi_row_{};

        Matrix<double> prev_hit_ts; // matrix containing previous hit timestamp for every pixel

        // accidental association rate (f_acc): shifted-window method
        bool m_calculate_accidental_rate = false;
        bool m_accidental_elliptic_cut = true;
        double m_accidental_time_cut = 0.;
        double m_accidental_time_mean = 0.;
        std::vector<double> m_accidental_window_n_sigma;
        std::vector<ROOT::Math::XYVector> m_accidental_shifts;
        ROOT::Math::XYVector m_accidental_spatial_res;

        // counts[direction][n_sigma_index]
        std::vector<std::vector<long>> m_accidental_total;
        std::vector<std::vector<long>> m_accidental_matched;
        std::vector<TH2D*> hAccidentalClusterDistance; // diagnostic: dx,dy of clusters within largest window, per shift direction

        void createFakeRatePlots();
        void createInPixelRoiPlots();
        void createTrackTimePlots();
        void createAccidentalRatePlots();
    };

} // namespace corryvreckan
