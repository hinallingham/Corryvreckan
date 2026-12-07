/**
 * @file
 * @brief Definition of module AnalysisTelescopeResolution
 *
 * @copyright Copyright (c) 2017-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef ANALYSISTELESCOPERESOLUTION_H
#define ANALYSISTELESCOPERESOLUTION_H

#include <TH1D.h>
#include <TTree.h>
#include <array>
#include <map>
#include <string>
#include <vector>

#include "core/module/Module.hpp"
#include "objects/Cluster.hpp"
#include "objects/MCParticle.hpp"
#include "objects/Track.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     * @brief Per-plane intrinsic resolution of all planes and the pointing resolution at the DUT, from unbiased residuals
     *
     * Extension of the "slide method" (one common resolution for all planes) to one resolution per plane and cluster-size
     * class: for every measured plane i (telescope planes and the DUT) and every set F of reference planes (never the
     * DUT, never i), the residual of i to the unweighted straight line through F is histogrammed per cluster-size class s
     * of i and per axis. Its variance (RMS inside a window around the median) is modelled as
     *   V_i(s;F) = sigma_int,i(s)^2 + sum_{j in F} w_j(z_i;F)^2 sum_c f_j(c) sigma_int,j(c)^2 [+ k^2 S_i(F)]
     * (w_j: weights of the straight-line prediction, f_j(c): cluster-size fractions of plane j in the events of the
     * histogram, S: Highland multiple scattering of all planes and the air, k = scattering_scale). This is linear in the
     * unknowns sigma_int,j(c)^2 and solved by weighted least squares (negative solutions fixed to 0). The pointing
     * resolution at the DUT for a plane set F is sum_j w_j(z_DUT;F)^2 sigma_j^2 [+ k^2 S]. Solved with and without the
     * scattering term.
     */
    class AnalysisTelescopeResolution : public Module {

    public:
        AnalysisTelescopeResolution(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors);

        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        // one (measured plane, plane set) combination
        struct Combo {
            size_t i{};                  // measured plane (index into planes_)
            std::vector<size_t> F;       // planes of the straight line
            unsigned mask{};             // bit j set if plane j in F
            std::vector<double> w_nom{}; // weights at the nominal z (for the scattering lever arms)
            double S_nom{};              // sum_m theta0_m^2 c_m^2 [um^2] at k = 1
        };
        // accumulators of one histogram (combo, axis, size class)
        struct Acc {
            TH1D* hist{};
            double n{};
            std::vector<double> sum_w{};               // per plane in F
            std::vector<std::vector<double>> n_size{}; // [plane][class] counts of the planes' size classes
            double st{}, stt{}, sr{}, srt{}, ns{};     // residual vs theta (inside the window around 0)
        };

        std::string combo_name(const Combo& c) const;
        double scattering_S(size_t i, const std::vector<size_t>& F, const std::vector<double>& w) const;
        static std::vector<double> line_weights(const std::vector<double>& zf, double zi);

        // configuration
        double momentum_{};
        double scattering_scale_{};
        double window_{};               // nominal residual window [um] (first value of residual_window)
        std::vector<double> windows_{}; // all residual windows [um]; the others are evaluated in window_scan
        double hist_range_{};
        double bin_width_{};
        size_t nclass_{};
        size_t min_planes_{};
        double min_entries_{};
        double max_outside_{};
        double slope_warn_{};
        double chi2ndof_cut_{};
        double x0_air_{};
        double air_slab_{};
        bool local_frame_{false};
        std::vector<std::vector<std::string>> pointing_sets_cfg_;
        std::vector<std::vector<std::string>> plane_sets_cfg_;
        std::vector<std::vector<std::string>> hat_splits_cfg_;

        // scan of the scattering scale k: (kmin, kmax, n); empty = off. DUT slope fit only for pointing below the cut [um]
        std::vector<double> kscan_{};
        double kscan_max_pointing_{};

        // analytic pointing (MALTA telescope paper): every plane sigma = analytic_sigma_int [um], <= 0: off
        double analytic_sigma_int_{};

        // per-track "Linear Fit": sigma_DUT^2 = sum_j w_j^2 sigma_int,j(size class of plane j)^2, sigma_int from the
        // configuration (linear_fit_sigma_int_x / _y: rows "plane, sigma(class 1), ..., sigma(class nclass)" [um]);
        // tracks with all reference planes and a DUT cluster, weights of the full reference set at the nominal DUT z
        bool linear_fit_on_{false};
        std::array<std::vector<std::vector<double>>, 2> lf_sigma_{}; // [axis][plane][class] um (0 for the DUT)
        std::vector<double> lf_w_{};                                  // per plane (0 for the DUT)
        std::array<TH1D*, 2> lf_hist_{};
        std::array<double, 2> lf_s1_{}, lf_s2_{}; // per axis: sum over tracks of sigma_DUT and of sigma_DUT^2
        double lf_n_{0};

        // geometry
        std::vector<std::shared_ptr<Detector>> planes_; // sorted in z: references and the DUT
        size_t dut_{};
        std::vector<size_t> refs_;
        std::vector<double> z_nom_;
        std::vector<double> scat_z_, scat_theta0_; // scatterers: position [mm], Highland theta0 at k = 1 [rad]

        std::vector<Combo> combos_;
        std::vector<std::array<std::vector<Acc>, 2>> acc_; // [combo][axis][class]
        std::vector<std::vector<size_t>> pointing_sets_;

        // three-cornered hat: two disjoint reference-plane sets A, B and the DUT cluster C, all at the DUT cluster z.
        // h[axis][size class of the DUT][0: A - C, 1: B - C, 2: A - B], filled from the same tracks (with a DUT cluster)
        struct HatSplit {
            std::vector<size_t> A, B;
            std::array<std::vector<std::array<TH1D*, 3>>, 2> h{};
        };
        std::vector<HatSplit> hats_;

        // kink angles: slope of the unweighted line through B minus slope of the line through A (global x-z, y-z) [urad].
        // kink = sum_j a_j x_j; variance = sum_j a_j^2 sigma_j^2 + sum_m theta0_m^2 c_m^2, c_m = sum_j a_j (z_j - z_m)_+.
        // Variant 0: all tracks; variant 1: all planes of A and B with cluster size 1.
        struct KinkSet {
            std::vector<size_t> A, B;
            std::string name;
            std::array<std::array<TH1D*, 2>, 2> h{};               // [variant][axis]
            std::array<std::vector<std::vector<double>>, 2> nsz{}; // [variant][plane][class] size counts
            std::array<double, 2> n{};                             // [variant] tracks
            std::vector<double> a_nom;                             // coefficients at the nominal z [1/mm], per plane
            double S_nom{};                                        // scattering variance at k = 1 [urad^2]
        };
        std::vector<KinkSet> kinks_;
        std::vector<std::vector<std::string>> kink_sets_cfg_;
        double kink_range_{};     // urad
        double kink_bin_width_{}; // urad
        double kink_core_nsigma_{};
        double kink_window_nsigma_{};
        static std::vector<double> slope_coefficients(const std::vector<double>& zf);

        // optional per-track tree with the Monte-Carlo truth (simulation): clusters and true crossing points, global
        bool truth_tree_on_{false};
        TTree* truth_tree_{};
        std::vector<double> t_cx_, t_cy_, t_cz_, t_tx_, t_ty_, t_tz_;
        std::vector<int> t_cs_, t_ntruth_;
        long unsigned n_truth_missing_{0};
        long unsigned n_tracks_{0}, n_used_{0}, n_dut_{0};
    };
} // namespace corryvreckan

#endif // ANALYSISTELESCOPERESOLUTION_H
