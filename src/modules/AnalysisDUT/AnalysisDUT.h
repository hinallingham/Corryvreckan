/**
 * @file
 * @brief Definition of module AnalysisDUT
 *
 * @copyright Copyright (c) 2018-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef CORRYVRECKAN_DUT_ANALYSIS_H
#define CORRYVRECKAN_DUT_ANALYSIS_H

#include <TCanvas.h>
#include <TDirectory.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TH3F.h>
#include <TProfile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile2D.h>
#include <TTree.h>
#include <algorithm>
#include <cmath>
#include <functional>

#include <iostream>

#include "core/module/Module.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     */
    class AnalysisDUT : public Module {

    public:
        // Constructors and destructors
        AnalysisDUT(Configuration& config, std::shared_ptr<Detector> detector);
        ~AnalysisDUT() {}

        // Functions
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    protected:
        virtual void fillClusterHistograms(const std::shared_ptr<Cluster>& cluster);
        virtual bool acceptTrackDUT(const std::shared_ptr<Track>& track);

        /**
         * @brief Exploit the square pixel's 8-fold (D4) symmetry to boost the statistics of
         * clusterSizeDistvsxmym: every in-pixel bin's cluster-size distribution is summed with
         * those of its symmetry-equivalent bins (up to 8, or 4 for bins on a diagonal or on the
         * line connecting two opposite edge midpoints) and the result written into one TH1F per
         * bin (clusterSizeDistFolded/clusterSizeDist_ix<I>_iy<J>). Skipped (with a warning) if the
         * pixel pitch is not square, since the diagonal reflections are only physically meaningful
         * for square pixels.
         */
        void foldClusterSizeDistBySymmetry();

    public:
        enum ETrackSelection {
            kAllTrack,
            kHighChi2Ndf,
            kOutsideDUT,
            kOutsideROI,
            kCloseToMask,
            kTimeLimit,
            kPass,
            kAssociated,
            kNSelection
        };

    private:
        std::shared_ptr<Detector> m_detector;

        bool disable_chi2_cut_;

        // Histograms
        TH1F *trackCorrelationX_beforeCuts, *trackCorrelationY_beforeCuts, *trackCorrelationTime_beforeCuts;
        TH1F *trackCorrelationX_afterCuts, *trackCorrelationY_afterCuts, *trackCorrelationTime_afterCuts;

        TH2F *hClusterMapAssoc, *hHitMapAssoc;
        TH2F *hClusterMapAssoc_residualCut, *hHitMapAssoc_residualCut;
        TProfile2D *hClusterSizeMapAssoc, *hClusterChargeMapAssoc;
        TProfile *hClusterSizeVsColAssoc, *hClusterSizeVsRowAssoc;
        TProfile *hClusterWidthColVsRowAssoc, *hClusterWidthRowVsRowAssoc;
        TProfile *hClusterChargeVsColAssoc, *hClusterChargeVsRowAssoc;
        TProfile *hSeedChargeVsColAssoc, *hSeedChargeVsRowAssoc;

        TH2F *hClusterChargeVsRowAssoc_2D, *hSeedChargeVsRowAssoc_2D;

        TH1F* hPixelRawValueAssoc;
        TProfile2D* hPixelRawValueMapAssoc;

        TH1F* associatedTracksVersusTime;

        // local
        TH2F *residualsPosVsresidualsTime_local, *resX_vs_col, *resY_vs_col, *resX_vs_row, *resY_vs_row;
        TH1F *residualsX_local, *residualsY_local, *residualsPos_local;
        TProfile* residualsRVsTime_local;
        TProfile* residualsXVsTime_local;
        TProfile* residualsYVsTime_local;
        std::vector<TH1F*> residualsXclusterColLocal, residualsYclusterRowLocal;

        // global
        TH2F* residualsPosVsresidualsTime_global;
        TH1F *residualsX_global, *residualsY_global, *residualsPos_global;
        std::vector<TH1F*> residualsXclusterColGlobal, residualsYclusterRowGlobal;
        std::vector<TH1F*> residualsYclusterColGlobal, residualsXclusterRowGlobal;

        TH1F* clusterChargeAssoc;
        TH1F* seedChargeAssoc;
        TH1F* clusterSizeAssoc;
        TH1F* clusterSizeAssocNorm;
        TH1F* clusterWidthRowAssoc;
        TH1F* clusterWidthColAssoc;

        TH1F* hCutHisto;

        TProfile2D *rmsxvsxmym, *rmsyvsxmym, *rmsxyvsxmym;
        TProfile2D *qvsxmym, *qMoyalvsxmym, *pxqvsxmym;
        TProfile2D *qvsxmym_1px, *qvsxmym_2px, *qvsxmym_3px, *qvsxmym_4px;
        TProfile2D* npxvsxmym;
        TH2F *npx1vsxmym, *npx2vsxmym, *npx3vsxmym, *npx4vsxmym;
        // Full cluster-size distribution per in-pixel bin (X: in-pixel x, Y: in-pixel y, Z: cluster size),
        // independent resolution from the other in-pixel maps above, set via inpixel_clustersize_bins.
        TH3F* clusterSizeDistvsxmym;

        TH1F* hTrackZPosDUT;
        TH1F* residualsTime;
        TH2F* residualsTimeVsTot;
        TH2F* residualsTimeVsCol;
        TH2F* residualsTimeVsRow;
        TH2F* residualsTimeVsTime;
        TH2F* residualsTimeVsSignal;
        TH2F* hAssociatedTracksGlobalPosition;
        TH2F* hAssociatedTracksLocalPosition;
        TH2F* hUnassociatedTracksLocalPosition;
        TH2F* hUnassociatedTracksGlobalPosition;

        TH1F* pxTimeMinusSeedTime;
        TH2F* pxTimeMinusSeedTime_vs_pxCharge;
        TH2F* pxTimeMinusSeedTime_vs_pxCharge_2px;
        TH2F* pxTimeMinusSeedTime_vs_pxCharge_3px;
        TH2F* pxTimeMinusSeedTime_vs_pxCharge_4px;

        TH2F* track_trackDistance;

        TProfile2D* htimeDelay_trackPos_TProfile;
        TH2D* htimeRes_trackPos_TProfile;
        TProfile2D* hclusterSize_trackPos_TProfile;

        // residual Profiles as function of col and row
        TProfile *profile_dY_X_local, *profile_dY_Y_local, *profile_dX_X_local, *profile_dX_Y_local;

        // Member variables
        ROOT::Math::XYPoint inpixelBinSize_;
        int inpixel_clustersize_bins_;
        double time_cut_frameedge_;
        double spatial_cut_sensoredge_;
        bool ignore_neighbors_masked_;
        double chi2_ndof_cut_;
        bool use_closest_cluster_;
        int n_timebins_;
        double time_binning_;
        int n_chargebins_;
        double charge_histo_range_;
        int n_rawbins_;
        double raw_histo_range_;
        bool correlations_;
        int num_tracks_;
        int n_residual_bins_;

        std::optional<std::pair<double, double>> residual_x_range_;
        std::optional<std::pair<double, double>> residual_y_range_;
        bool residual_cut_enabled_;

        void createGlobalResidualPlots();
        void createLocalResidualPlots();

        // Box (x) Gauss fit of the DUT residuals (step function of width w convolved with a Gaussian of sigma s), as in
        // the MALTA telescope paper: DUT position = centre of the earliest ("fastest") pixel of the cluster (all
        // cluster sizes), and, for comparison, the cluster centre of size-1 clusters. Entries are kept per associated
        // track and histogrammed / fitted in finalize, before and after subtracting the mean residual per chip region.
        struct BoxFitEntry {
            float rx_fast, ry_fast;   // track - centre of the earliest pixel [um] (global)
            float rx_centre, ry_centre; // track - cluster centre [um] (global)
            int col, row;             // earliest pixel (chip region)
            int size;                 // cluster size
            bool tie;                 // another pixel of the cluster has the same (earliest) timestamp
        };
        std::vector<BoxFitEntry> boxfit_entries_;
        bool boxfit_;
        double boxfit_width_;         // [um], <= 0: free (x; also y if only one value is given)
        double boxfit_width_y_;       // [um], <= 0: free (y)
        // box (x) (core + tail Gauss) fit, binned Poisson likelihood (CoreTailFit.hpp)
        bool boxfit_coretail_;
        double boxfit_coretail_range_;                 // [um]
        std::vector<double> boxfit_coretail_range_var_; // [um]
        std::vector<double> boxfit_coretail_width_syst_; // [um], x (, y)
        std::vector<int> boxfit_coretail_ntail_;
        bool boxfit_coretail_free_width_;
        std::vector<double> boxfit_coretail_range_scan_; // [um]
        std::vector<int> boxfit_regions_;
        double boxfit_mean_window_;   // [um]
        int boxfit_min_region_entries_;
        double boxfit_range_min_, boxfit_range_max_, boxfit_nsigma_; // [um], [um], [-]
        void boxFitFinalize();

        // s of the box (x) Gauss fit vs the PERPENDICULAR in-pixel position of the track (dut_s_vs_inpixel.py):
        // s_x in bins of |v| (track y from the pixel centre), only DUT clusters 1 column wide; s_y vs |u|, 1 row wide.
        // Residual = track - cluster centre (local), |r| < boxfit_inpixel_range, chip-region mean subtracted (as boxfit).
        // Fit per bin: B + A/2 [erf((r-mu+w/2)/(sqrt2 s)) - erf((r-mu-w/2)/(sqrt2 s))], chi2 with sqrt(max(N, 1)),
        // 1 um bins starting at mu - R, R = w/2 + 4 s, 3 iterations from the median; w fixed to the all-track free fit
        // and free.
        struct InPixelEntry {
            float rx, ry;   // track - cluster centre, local [um]
            float u, v;     // track in-pixel position (local, relative to the pixel centre) [um]
            int col, row;   // cluster centre pixel (chip region)
            int wcol, wrow; // cluster column / row width
        };
        std::vector<InPixelEntry> inpixel_entries_;
        bool boxfit_inpixel_;
        int boxfit_inpixel_bins_;
        double boxfit_inpixel_range_; // [um]
        void boxFitInPixelFinalize(TDirectory* bdir);

        // ---- z offset of the DUT from two beam components (diagonal band and horizontal band) at the same x0 ----
        // r = x_cluster - x_track(z_used) = theta_x dz + const; per x0 slice dz = (<r>_diag - <r>_band) /
        // (<theta_x>_diag - <theta_x>_band) (dut_z_from_beam_components.py). Windows in the format of FilterBeamComponent.
        struct TwoBeamEntry {
            double x0;  // track x at the z of the DUT cluster [mm]
            double th;  // track theta_x [mrad]
            double r;   // x residual cluster - track, global [um] (at the z of the DUT cluster)
            int comp;   // 1 diagonal, 2 band, 0 neither
        };
        std::vector<TwoBeamEntry> twobeam_entries_;
        bool two_beam_{false};
        std::array<double, 2> tb_diag_line_{};    // a [rad], b [rad/mm]
        double tb_diag_width_{}, tb_mid_offset_{}, tb_band_veto_{};
        bool tb_use_mid_offset_{false};
        std::vector<std::array<double, 3>> tb_bands_; // A [rad], B [rad/mm], H [rad]
        std::vector<double> tb_band_side_;
        size_t tb_band_index_{0};
        double tb_slice_{}, tb_x0_min_{}, tb_trunc_{};
        int tb_min_tracks_{};
        std::vector<double> tb_shifts_;               // mm
        void twoBeamFinalize();
    };
} // namespace corryvreckan

#endif // CORRYVRECKAN_DUT_ANALYSIS_H
