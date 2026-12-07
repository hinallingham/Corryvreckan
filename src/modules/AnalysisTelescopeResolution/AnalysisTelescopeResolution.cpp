/**
 * @file
 * @brief Implementation of module AnalysisTelescopeResolution
 *
 * @copyright Copyright (c) 2017-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "AnalysisTelescopeResolution.h"

#include <TDirectory.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>

#include "Eigen/Dense"

using namespace corryvreckan;

namespace {
    // create (or get) the nested directory "a/b/c" below top and return the deepest one
    TDirectory* make_dir(TDirectory* top, const std::string& path) {
        TDirectory* d = top;
        std::stringstream ss(path);
        std::string part;
        while(std::getline(ss, part, '/')) {
            auto* sub = d->GetDirectory(part.c_str());
            d = (sub != nullptr) ? sub : d->mkdir(part.c_str());
        }
        return d;
    }
    // store an explicit y range and the drawing frame with a graph, so that every viewer shows it without options
    void set_frame(TGraphErrors* g, double margin) {
        double lo = 0, hi = 1;
        for(int i = 0; i < g->GetN(); i++) {
            hi = std::max(hi, g->GetPointY(i) + g->GetErrorY(i));
        }
        g->SetMinimum(lo);
        g->SetMaximum(hi * margin);
        auto* h = g->GetHistogram(); // creates the frame (axis titles from the graph title), written with the graph
        h->SetMinimum(lo);
        h->SetMaximum(hi * margin);
    }
} // namespace

AnalysisTelescopeResolution::AnalysisTelescopeResolution(Configuration& config,
                                                         std::vector<std::shared_ptr<Detector>> detectors)
    : Module(config, std::move(detectors)) {

    config_.setDefault<double>("momentum", Units::get<double>(3, "GeV"));
    config_.setDefault<double>("scattering_scale", 1.0);
    config_.setDefault<double>("residual_window", Units::get<double>(60, "um"));
    config_.setDefault<double>("histogram_range", Units::get<double>(1, "mm"));
    config_.setDefault<double>("histogram_bin_width", Units::get<double>(1, "um"));
    config_.setDefault<size_t>("max_cluster_size_class", 4);
    config_.setDefault<size_t>("min_planes_in_fit", 2);
    config_.setDefault<double>("min_entries", 300);
    config_.setDefault<double>("max_outside_fraction", 0.05);
    config_.setDefault<double>("slope_warning", Units::get<double>(0.3, "mm"));
    config_.setDefault<double>("chi2ndof_cut", -1.);
    config_.setDefault<double>("volume_radiation_length", Units::get<double>(303.9, "m"));
    config_.setDefault<double>("air_slab", Units::get<double>(5, "mm"));
    config_.setDefault<std::string>("residual_frame", "global");
    config_.setDefault<bool>("truth_tree", false);
    config_.setDefault<double>("kink_range", Units::get<double>(10, "mrad"));
    config_.setDefault<double>("kink_bin_width", Units::get<double>(5, "urad"));
    config_.setDefault<double>("kink_core_nsigma", 2.);
    config_.setDefault<double>("kink_window_nsigma", 3.);

    momentum_ = config_.get<double>("momentum");
    scattering_scale_ = config_.get<double>("scattering_scale");
    for(auto wv : config_.getArray<double>("residual_window")) {
        windows_.push_back(wv * 1e3); // um
    }
    window_ = windows_.empty() ? 0. : windows_.front();
    config_.setDefault<double>("scattering_scale_scan_max_pointing", Units::get<double>(15, "um"));
    config_.setDefault<double>("analytic_sigma_int", Units::get<double>(10.5, "um"));
    kscan_ = config_.getArray<double>("scattering_scale_scan", std::vector<double>{});
    if(!kscan_.empty() && (kscan_.size() != 3 || kscan_[2] < 1 || kscan_[1] < kscan_[0])) {
        throw InvalidValueError(config_, "scattering_scale_scan", "needs three values: kmin, kmax (>= kmin), number of points");
    }
    kscan_max_pointing_ = config_.get<double>("scattering_scale_scan_max_pointing") * 1e3;
    analytic_sigma_int_ = config_.get<double>("analytic_sigma_int") * 1e3;
    hist_range_ = config_.get<double>("histogram_range") * 1e3; // um
    bin_width_ = config_.get<double>("histogram_bin_width") * 1e3;
    nclass_ = config_.get<size_t>("max_cluster_size_class");
    min_planes_ = config_.get<size_t>("min_planes_in_fit");
    min_entries_ = config_.get<double>("min_entries");
    max_outside_ = config_.get<double>("max_outside_fraction");
    slope_warn_ = config_.get<double>("slope_warning");
    chi2ndof_cut_ = config_.get<double>("chi2ndof_cut");
    x0_air_ = config_.get<double>("volume_radiation_length");
    air_slab_ = config_.get<double>("air_slab");
    auto frame = config_.get<std::string>("residual_frame");
    if(frame == "local") {
        local_frame_ = true;
    } else if(frame != "global") {
        throw InvalidValueError(config_, "residual_frame", "has to be \"global\" or \"local\"");
    }
    bool win_ok = !windows_.empty();
    for(auto wv : windows_) {
        win_ok &= (wv > 0 && wv <= hist_range_);
    }
    if(nclass_ < 1 || min_planes_ < 2 || !win_ok || hist_range_ <= window_) {
        throw InvalidValueError(config_,
                                "residual_window",
                                "needs max_cluster_size_class >= 1, min_planes_in_fit >= 2, 0 < window < histogram_range");
    }
    pointing_sets_cfg_ = config_.getMatrix<std::string>("pointing_sets", Matrix<std::string>{});
    plane_sets_cfg_ = config_.getMatrix<std::string>("plane_sets", Matrix<std::string>{});
    hat_splits_cfg_ = config_.getMatrix<std::string>("hat_splits", Matrix<std::string>{});
    truth_tree_on_ = config_.get<bool>("truth_tree");
    kink_sets_cfg_ = config_.getMatrix<std::string>("kink_sets", Matrix<std::string>{});
    kink_range_ = config_.get<double>("kink_range") * 1e6;         // urad
    kink_bin_width_ = config_.get<double>("kink_bin_width") * 1e6; // urad
    kink_core_nsigma_ = config_.get<double>("kink_core_nsigma");
    kink_window_nsigma_ = config_.get<double>("kink_window_nsigma");
    if(kink_range_ <= 0 || kink_bin_width_ <= 0 || kink_core_nsigma_ <= 0 || kink_window_nsigma_ <= 0) {
        throw InvalidValueError(config_, "kink_range", "kink_range, kink_bin_width and the n-sigma values must be > 0");
    }
}

std::vector<double> AnalysisTelescopeResolution::slope_coefficients(const std::vector<double>& zf) {
    // slope of the unweighted least-squares line through (z_j, x_j) = sum_j b_j x_j, b_j = (z_j - zbar) / Szz
    const double n = static_cast<double>(zf.size());
    const double zb = std::accumulate(zf.begin(), zf.end(), 0.) / n;
    double S = 0;
    for(auto z : zf) {
        S += (z - zb) * (z - zb);
    }
    std::vector<double> b(zf.size());
    for(size_t j = 0; j < zf.size(); j++) {
        b[j] = (zf[j] - zb) / S;
    }
    return b;
}

std::vector<double> AnalysisTelescopeResolution::line_weights(const std::vector<double>& zf, double zi) {
    // unweighted least-squares straight line through the points (z_j, x_j): prediction at zi = sum_j w_j x_j
    const double n = static_cast<double>(zf.size());
    const double zb = std::accumulate(zf.begin(), zf.end(), 0.) / n;
    double S = 0;
    for(auto z : zf) {
        S += (z - zb) * (z - zb);
    }
    std::vector<double> w(zf.size());
    for(size_t j = 0; j < zf.size(); j++) {
        w[j] = 1. / n + (zi - zb) * (zf[j] - zb) / S;
    }
    return w;
}

double AnalysisTelescopeResolution::scattering_S(size_t i, const std::vector<size_t>& F, const std::vector<double>& w) const {
    // sum over scatterers m of (theta0_m * c_m)^2 with the lever arm c_m = (z_i - z_m)_+ - sum_j w_j (z_j - z_m)_+
    double S = 0;
    for(size_t m = 0; m < scat_z_.size(); m++) {
        double c = std::max(z_nom_[i] - scat_z_[m], 0.);
        for(size_t jj = 0; jj < F.size(); jj++) {
            c -= w[jj] * std::max(z_nom_[F[jj]] - scat_z_[m], 0.);
        }
        const double d = scat_theta0_[m] * c * 1e3; // um
        S += d * d;
    }
    return S;
}

std::string AnalysisTelescopeResolution::combo_name(const Combo& c) const {
    std::string s = "F_";
    for(auto j : c.F) {
        s += std::to_string(j);
    }
    return s;
}

void AnalysisTelescopeResolution::initialize() {
    // planes: all regular detectors (references and the DUT), sorted in z
    planes_ = get_regular_detectors(true);
    std::sort(planes_.begin(), planes_.end(), [](const auto& a, const auto& b) {
        return a->displacement().Z() < b->displacement().Z();
    });
    if(planes_.size() > 31) {
        throw ModuleError("more than 31 planes are not supported");
    }
    size_t ndut = 0;
    for(size_t j = 0; j < planes_.size(); j++) {
        z_nom_.push_back(planes_[j]->displacement().Z());
        if(planes_[j]->isDUT()) {
            dut_ = j;
            ndut++;
        } else {
            refs_.push_back(j);
        }
    }
    if(ndut != 1) {
        throw ModuleError("exactly one DUT is required, found " + std::to_string(ndut));
    }
    if(refs_.size() < min_planes_ + 1) {
        throw ModuleError("not enough reference planes");
    }

    // scatterers: every plane (material_budget) and the air between the first and the last plane in slabs
    auto highland = [&](double xx0) { return 13.6 / momentum_ * std::sqrt(xx0) * (1 + 0.038 * std::log(xx0)); };
    for(size_t j = 0; j < planes_.size(); j++) {
        if(planes_[j]->materialBudget() > 0) {
            scat_z_.push_back(z_nom_[j]);
            scat_theta0_.push_back(highland(planes_[j]->materialBudget()));
        }
    }
    const double span = z_nom_.back() - z_nom_.front();
    const auto nsl = static_cast<size_t>(std::ceil(span / air_slab_));
    for(size_t q = 0; q < nsl; q++) {
        const double L = span / static_cast<double>(nsl);
        scat_z_.push_back(z_nom_.front() + (static_cast<double>(q) + 0.5) * L);
        scat_theta0_.push_back(highland(L / x0_air_));
    }

    // plane sets F (never the DUT)
    auto index_of = [&](const std::string& name) {
        for(size_t j = 0; j < planes_.size(); j++) {
            if(planes_[j]->getName() == name) {
                return j;
            }
        }
        throw InvalidValueError(config_, "plane_sets", "unknown detector " + name);
    };
    std::vector<std::vector<size_t>> cfg_sets;
    for(const auto& row : plane_sets_cfg_) {
        std::vector<size_t> F;
        for(const auto& n : row) {
            F.push_back(index_of(n));
        }
        std::sort(F.begin(), F.end());
        if(std::find(F.begin(), F.end(), dut_) != F.end() || F.size() < min_planes_) {
            throw InvalidValueError(config_, "plane_sets", "a set must not contain the DUT and needs >= min_planes_in_fit planes");
        }
        cfg_sets.push_back(F);
    }
    for(size_t i = 0; i < planes_.size(); i++) {
        std::vector<std::vector<size_t>> sets;
        if(cfg_sets.empty()) {
            std::vector<size_t> cand;
            for(auto j : refs_) {
                if(j != i) {
                    cand.push_back(j);
                }
            }
            for(unsigned m = 1; m < (1u << cand.size()); m++) {
                std::vector<size_t> F;
                for(size_t b = 0; b < cand.size(); b++) {
                    if(m & (1u << b)) {
                        F.push_back(cand[b]);
                    }
                }
                if(F.size() >= min_planes_) {
                    sets.push_back(F);
                }
            }
        } else {
            for(const auto& F : cfg_sets) {
                if(std::find(F.begin(), F.end(), i) == F.end()) {
                    sets.push_back(F);
                }
            }
        }
        for(const auto& F : sets) {
            Combo c;
            c.i = i;
            c.F = F;
            for(auto j : F) {
                c.mask |= (1u << j);
            }
            std::vector<double> zf;
            for(auto j : F) {
                zf.push_back(z_nom_[j]);
            }
            c.w_nom = line_weights(zf, z_nom_[i]);
            c.S_nom = scattering_S(i, F, c.w_nom);
            combos_.push_back(c);
        }
    }

    // pointing sets: configured, or the N reference planes closest to the DUT (ties: downstream first), N = min..all
    if(pointing_sets_cfg_.empty()) {
        std::vector<size_t> order = refs_;
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            const double da = std::fabs(z_nom_[a] - z_nom_[dut_]), db = std::fabs(z_nom_[b] - z_nom_[dut_]);
            if(std::fabs(da - db) > 1e-3) {
                return da < db;
            }
            return z_nom_[a] > z_nom_[b];
        });
        for(size_t n = min_planes_; n <= order.size(); n++) {
            std::vector<size_t> F(order.begin(), order.begin() + static_cast<long>(n));
            std::sort(F.begin(), F.end());
            pointing_sets_.push_back(F);
        }
    } else {
        for(const auto& row : pointing_sets_cfg_) {
            std::vector<size_t> F;
            for(const auto& n : row) {
                F.push_back(index_of(n));
            }
            std::sort(F.begin(), F.end());
            pointing_sets_.push_back(F);
        }
    }

    // per-track Linear Fit: sigma_int per plane and size class from the configuration
    for(size_t ax = 0; ax < 2; ax++) {
        const std::string key = std::string("linear_fit_sigma_int_") + (ax == 0 ? "x" : "y");
        if(!config_.has(key)) {
            continue;
        }
        linear_fit_on_ = true;
        lf_sigma_[ax].assign(planes_.size(), std::vector<double>(nclass_, -1.));
        for(const auto& row : config_.getMatrix<std::string>(key)) {
            if(row.size() != nclass_ + 1) {
                throw InvalidValueError(config_, key, "every row needs the plane name and " + std::to_string(nclass_) +
                                                          " values in um (one per cluster size class)");
            }
            const auto j = index_of(row[0]);
            for(size_t cc = 0; cc < nclass_; cc++) {
                lf_sigma_[ax][j][cc] = std::stod(row[cc + 1]);
            }
        }
        for(auto j : refs_) {
            if(lf_sigma_[ax][j][0] < 0) {
                throw InvalidValueError(config_, key, "missing reference plane " + planes_[j]->getName());
            }
        }
    }
    if(linear_fit_on_) {
        if(lf_sigma_[0].empty() || lf_sigma_[1].empty()) {
            throw InvalidValueError(config_, "linear_fit_sigma_int_x", "give both linear_fit_sigma_int_x and _y");
        }
        std::vector<double> zf;
        for(auto j : refs_) {
            zf.push_back(z_nom_[j]);
        }
        const auto w = line_weights(zf, z_nom_[dut_]);
        lf_w_.assign(planes_.size(), 0.);
        for(size_t jj = 0; jj < refs_.size(); jj++) {
            lf_w_[refs_[jj]] = w[jj];
        }
        auto* d = make_dir(getROOTDirectory(), "linear_fit");
        d->cd();
        for(size_t ax = 0; ax < 2; ax++) {
            const std::string axn = ax == 0 ? "x" : "y";
            lf_hist_[ax] = new TH1D(("sigma_dut_" + axn).c_str(),
                                    ("per-track Linear Fit at the DUT, " + axn +
                                     ": #sqrt{#Sigma_{j} w_{j}^{2} #sigma_{int,j}(size)^{2}};#sigma_{DUT} [#mum];tracks")
                                        .c_str(),
                                    4000,
                                    0.,
                                    40.);
        }
    }

    // histograms: residuals/<plane>/F_<planes>/{x,y}_size<c>
    const int nbins = static_cast<int>(std::lround(2 * hist_range_ / bin_width_));
    auto* top = getROOTDirectory();
    acc_.resize(combos_.size());
    for(size_t k = 0; k < combos_.size(); k++) {
        const auto& c = combos_[k];
        auto* dir = make_dir(top, "residuals/" + planes_[c.i]->getName() + "/" + combo_name(c));
        dir->cd();
        for(size_t ax = 0; ax < 2; ax++) {
            acc_[k][ax].resize(nclass_);
            for(size_t s = 0; s < nclass_; s++) {
                std::string cls = (s + 1 == nclass_) ? std::to_string(s + 1) + "+" : std::to_string(s + 1);
                std::string name = std::string(ax == 0 ? "x" : "y") + "_size" + std::to_string(s + 1);
                std::string title = planes_[c.i]->getName() + " (cluster size " + cls + ") - line through " + combo_name(c) +
                                    ";" + (ax == 0 ? "x" : "y") + " residual (cluster - line) [#mum];events";
                auto& a = acc_[k][ax][s];
                a.hist = new TH1D(name.c_str(), title.c_str(), nbins, -hist_range_, hist_range_);
                a.sum_w.assign(c.F.size(), 0.);
                a.n_size.assign(c.F.size(), std::vector<double>(nclass_, 0.));
            }
        }
    }
    // three-cornered hat splits: A = configured row, B = the other reference planes;
    // default: every split of the reference planes into two halves (A holds the first reference plane)
    {
        std::vector<std::vector<size_t>> As;
        if(hat_splits_cfg_.empty()) {
            const size_t na = refs_.size() / 2;
            for(unsigned m = 1; m < (1u << refs_.size()); m++) {
                if((m & 1u) == 0 || static_cast<size_t>(__builtin_popcount(m)) != na) {
                    continue;
                }
                std::vector<size_t> A;
                for(size_t b = 0; b < refs_.size(); b++) {
                    if(m & (1u << b)) {
                        A.push_back(refs_[b]);
                    }
                }
                As.push_back(A);
            }
        } else {
            for(const auto& row : hat_splits_cfg_) {
                std::vector<size_t> A;
                for(const auto& n : row) {
                    A.push_back(index_of(n));
                }
                std::sort(A.begin(), A.end());
                As.push_back(A);
            }
        }
        for(const auto& A : As) {
            HatSplit hs;
            hs.A = A;
            for(auto j : refs_) {
                if(std::find(A.begin(), A.end(), j) == A.end()) {
                    hs.B.push_back(j);
                }
            }
            if(std::find(A.begin(), A.end(), dut_) != A.end() || A.size() < 2 || hs.B.size() < 2) {
                throw InvalidValueError(config_, "hat_splits", "A must not contain the DUT, and A and B need >= 2 planes");
            }
            std::string an, bn;
            for(auto j : hs.A) {
                an += std::to_string(j);
            }
            for(auto j : hs.B) {
                bn += std::to_string(j);
            }
            auto* dir = make_dir(top, "hat/A_" + an + "_B_" + bn);
            dir->cd();
            const char* what[3] = {"CA", "CB", "AB"};
            const std::string desc[3] = {"DUT - line A(" + an + ")", "DUT - line B(" + bn + ")",
                                         "line A(" + an + ") - line B(" + bn + ")"};
            for(size_t ax = 0; ax < 2; ax++) {
                hs.h[ax].resize(nclass_);
                for(size_t c = 0; c < nclass_; c++) {
                    std::string cls = (c + 1 == nclass_) ? std::to_string(c + 1) + "+" : std::to_string(c + 1);
                    for(size_t q = 0; q < 3; q++) {
                        std::string name = std::string(ax == 0 ? "x" : "y") + "_size" + std::to_string(c + 1) + "_" + what[q];
                        std::string title = desc[q] + " at the DUT (DUT cluster size " + cls + ");" + (ax == 0 ? "x" : "y") +
                                            " [#mum];events";
                        hs.h[ax][c][q] = new TH1D(name.c_str(), title.c_str(), nbins, -hist_range_, hist_range_);
                    }
                }
            }
            hats_.push_back(hs);
        }
    }

    // kink sets: configured rows "A... | B...", or by default (reference planes in z order r_0..r_n-1):
    // the planes upstream of the DUT | the planes downstream of the DUT, and r_(k-1) r_k | r_k r_(k+1) for every inner r_k
    {
        std::vector<std::pair<std::vector<size_t>, std::vector<size_t>>> sets;
        if(kink_sets_cfg_.empty()) {
            std::vector<size_t> up, down;
            for(auto j : refs_) {
                (z_nom_[j] < z_nom_[dut_] ? up : down).push_back(j);
            }
            if(up.size() >= 2 && down.size() >= 2) {
                sets.emplace_back(up, down);
            }
            for(size_t k = 1; k + 1 < refs_.size(); k++) {
                sets.push_back({{refs_[k - 1], refs_[k]}, {refs_[k], refs_[k + 1]}});
            }
        } else {
            for(const auto& row : kink_sets_cfg_) {
                std::vector<size_t> A, B;
                bool second = false;
                for(const auto& n : row) {
                    if(n == "|") {
                        second = true;
                        continue;
                    }
                    (second ? B : A).push_back(index_of(n));
                }
                std::sort(A.begin(), A.end());
                std::sort(B.begin(), B.end());
                if(!second || A.size() < 2 || B.size() < 2 || std::find(A.begin(), A.end(), dut_) != A.end() ||
                   std::find(B.begin(), B.end(), dut_) != B.end()) {
                    throw InvalidValueError(
                        config_, "kink_sets", "each row is \"A... | B...\" with >= 2 reference planes on each side, no DUT");
                }
                sets.emplace_back(A, B);
            }
        }
        const int nkb = static_cast<int>(std::lround(2 * kink_range_ / kink_bin_width_));
        for(const auto& [A, B] : sets) {
            KinkSet ks;
            ks.A = A;
            ks.B = B;
            std::string an, bn;
            for(auto j : A) {
                an += std::to_string(j);
            }
            for(auto j : B) {
                bn += std::to_string(j);
            }
            ks.name = "A_" + an + "_B_" + bn;
            // coefficients at the nominal z and the scattering variance at k = 1
            ks.a_nom.assign(planes_.size(), 0.);
            std::vector<double> za, zb;
            for(auto j : A) {
                za.push_back(z_nom_[j]);
            }
            for(auto j : B) {
                zb.push_back(z_nom_[j]);
            }
            const auto ba = slope_coefficients(za);
            const auto bb = slope_coefficients(zb);
            for(size_t q = 0; q < A.size(); q++) {
                ks.a_nom[A[q]] -= ba[q];
            }
            for(size_t q = 0; q < B.size(); q++) {
                ks.a_nom[B[q]] += bb[q];
            }
            for(size_t m = 0; m < scat_z_.size(); m++) {
                double c = 0;
                for(size_t j = 0; j < planes_.size(); j++) {
                    c += ks.a_nom[j] * std::max(z_nom_[j] - scat_z_[m], 0.);
                }
                const double d = scat_theta0_[m] * c * 1e6; // urad
                ks.S_nom += d * d;
            }
            auto* dir = make_dir(top, "kinks/" + ks.name);
            dir->cd();
            const char* vn[2] = {"", "_size1"};
            const char* vt[2] = {"all tracks", "all planes of A and B with cluster size 1"};
            for(size_t v = 0; v < 2; v++) {
                ks.nsz[v].assign(planes_.size(), std::vector<double>(nclass_, 0.));
                for(size_t ax = 0; ax < 2; ax++) {
                    const std::string axn = ax == 0 ? "x" : "y";
                    std::string title = "kink " + axn + ": slope(" + bn + ") - slope(" + an + "), " + vt[v] + ";kink angle " +
                                        axn + " [#murad];events";
                    ks.h[v][ax] = new TH1D((axn + vn[v]).c_str(), title.c_str(), nkb, -kink_range_, kink_range_);
                }
            }
            kinks_.push_back(ks);
        }
    }

    top->cd();
    if(truth_tree_on_) {
        truth_tree_ = new TTree("truth",
                                "one entry per used track: per plane (z order) cluster and true crossing point (global, mm), "
                                "cluster size (0: none), number of MC particles on the plane; true point = middle of the "
                                "MC particle (lowest track ID) in the sensor");
        truth_tree_->Branch("cx", &t_cx_);
        truth_tree_->Branch("cy", &t_cy_);
        truth_tree_->Branch("cz", &t_cz_);
        truth_tree_->Branch("tx", &t_tx_);
        truth_tree_->Branch("ty", &t_ty_);
        truth_tree_->Branch("tz", &t_tz_);
        truth_tree_->Branch("size", &t_cs_);
        truth_tree_->Branch("ntruth", &t_ntruth_);
    }
    LOG(STATUS) << hats_.size() << " three-cornered-hat splits, " << kinks_.size() << " kink sets";
    LOG(STATUS) << planes_.size() << " planes (DUT " << planes_[dut_]->getName() << "), " << combos_.size()
                << " (plane, plane set) combinations, " << scat_z_.size() << " scatterers, " << pointing_sets_.size()
                << " pointing sets";
}

StatusCode AnalysisTelescopeResolution::run(const std::shared_ptr<Clipboard>& clipboard) {
    const auto tracks = clipboard->getData<Track>();
    const size_t np = planes_.size();
    for(const auto& track : tracks) {
        n_tracks_++;
        if(chi2ndof_cut_ > 0 && track->getChi2ndof() > chi2ndof_cut_) {
            continue;
        }
        std::vector<Cluster*> cl(np, nullptr);
        bool bad = false;
        for(auto* c : track->getClusters()) {
            for(size_t j = 0; j < np; j++) {
                if(planes_[j]->getName() == c->detectorID()) {
                    if(cl[j] != nullptr) {
                        bad = true;
                    }
                    cl[j] = c;
                }
            }
        }
        for(auto j : refs_) {
            bad |= (cl[j] == nullptr);
        }
        if(bad) {
            continue;
        }
        cl[dut_] = nullptr; // the DUT only from the association
        const auto dut_name = planes_[dut_]->getName();
        if(track->hasClosestCluster(dut_name)) {
            cl[dut_] = track->getClosestCluster(dut_name);
        }
        n_used_++;
        n_dut_ += (cl[dut_] != nullptr);

        std::vector<size_t> cls(np, 0);
        for(size_t j = 0; j < np; j++) {
            if(cl[j] != nullptr) {
                cls[j] = std::min(cl[j]->size(), nclass_) - 1;
            }
        }

        if(linear_fit_on_ && cl[dut_] != nullptr) {
            lf_n_ += 1;
            for(size_t ax = 0; ax < 2; ax++) {
                double v = 0;
                for(auto j : refs_) {
                    const double sg = lf_sigma_[ax][j][cls[j]];
                    v += lf_w_[j] * lf_w_[j] * sg * sg;
                }
                lf_hist_[ax]->Fill(std::sqrt(v));
                lf_s1_[ax] += std::sqrt(v);
                lf_s2_[ax] += v;
            }
        }

        if(truth_tree_on_) {
            t_cx_.assign(np, 0.);
            t_cy_.assign(np, 0.);
            t_cz_.assign(np, 0.);
            t_tx_.assign(np, 0.);
            t_ty_.assign(np, 0.);
            t_tz_.assign(np, 0.);
            t_cs_.assign(np, 0);
            t_ntruth_.assign(np, 0);
            bool ok = true;
            for(size_t j = 0; j < np; j++) {
                if(cl[j] != nullptr) {
                    const auto g = cl[j]->global();
                    t_cx_[j] = g.X();
                    t_cy_[j] = g.Y();
                    t_cz_[j] = g.Z();
                    t_cs_[j] = static_cast<int>(cl[j]->size());
                }
                const auto mcp = clipboard->getData<MCParticle>(planes_[j]->getName());
                t_ntruth_[j] = static_cast<int>(mcp.size());
                const MCParticle* best = nullptr;
                for(const auto& m : mcp) {
                    if(best == nullptr || (m->getTrackID() >= 0 && (best->getTrackID() < 0 || m->getTrackID() < best->getTrackID()))) {
                        best = m.get();
                    }
                }
                if(best == nullptr) {
                    ok = false;
                    continue;
                }
                const auto mid = ROOT::Math::XYZPoint(0.5 * (best->getLocalStart().X() + best->getLocalEnd().X()),
                                                      0.5 * (best->getLocalStart().Y() + best->getLocalEnd().Y()),
                                                      0.5 * (best->getLocalStart().Z() + best->getLocalEnd().Z()));
                const auto gm = planes_[j]->localToGlobal(mid);
                t_tx_[j] = gm.X();
                t_ty_[j] = gm.Y();
                t_tz_[j] = gm.Z();
            }
            if(ok) {
                truth_tree_->Fill();
            } else {
                n_truth_missing_++;
            }
        }

        // three-cornered hat: predictions of the lines A and B at the z of the DUT cluster
        if(cl[dut_] != nullptr) {
            const auto gd = cl[dut_]->global();
            auto predict = [&](const std::vector<size_t>& F) {
                std::vector<double> zf;
                for(auto j : F) {
                    zf.push_back(cl[j]->global().Z());
                }
                const auto w = line_weights(zf, gd.Z());
                std::array<double, 2> p{0., 0.};
                for(size_t jj = 0; jj < F.size(); jj++) {
                    p[0] += w[jj] * cl[F[jj]]->global().X();
                    p[1] += w[jj] * cl[F[jj]]->global().Y();
                }
                return p;
            };
            const std::array<double, 2> c{gd.X(), gd.Y()};
            for(auto& hs : hats_) {
                const auto pa = predict(hs.A);
                const auto pb = predict(hs.B);
                for(size_t ax = 0; ax < 2; ax++) {
                    auto& h = hs.h[ax][cls[dut_]];
                    h[0]->Fill((c[ax] - pa[ax]) * 1e3);
                    h[1]->Fill((c[ax] - pb[ax]) * 1e3);
                    h[2]->Fill((pa[ax] - pb[ax]) * 1e3);
                }
            }
        }

        // kink angles (urad), with the measured z of the clusters
        for(auto& ks : kinks_) {
            auto slope = [&](const std::vector<size_t>& F) {
                std::vector<double> zf;
                for(auto j : F) {
                    zf.push_back(cl[j]->global().Z());
                }
                const auto b = slope_coefficients(zf);
                std::array<double, 2> t{0., 0.};
                for(size_t q = 0; q < F.size(); q++) {
                    t[0] += b[q] * cl[F[q]]->global().X();
                    t[1] += b[q] * cl[F[q]]->global().Y();
                }
                return t;
            };
            const auto ta = slope(ks.A);
            const auto tb = slope(ks.B);
            bool all1 = true;
            for(const auto* F : {&ks.A, &ks.B}) {
                for(auto j : *F) {
                    all1 &= (cl[j]->size() == 1);
                }
            }
            for(size_t v = 0; v < 2; v++) {
                if(v == 1 && !all1) {
                    continue;
                }
                ks.n[v] += 1;
                for(size_t j = 0; j < np; j++) {
                    if(ks.a_nom[j] != 0. && cl[j] != nullptr) {
                        ks.nsz[v][j][cls[j]] += 1;
                    }
                }
                for(size_t ax = 0; ax < 2; ax++) {
                    ks.h[v][ax]->Fill((tb[ax] - ta[ax]) * 1e6);
                }
            }
        }

        for(size_t k = 0; k < combos_.size(); k++) {
            const auto& c = combos_[k];
            if(cl[c.i] == nullptr) {
                continue;
            }
            const auto gi = cl[c.i]->global();
            std::vector<double> zf;
            for(auto j : c.F) {
                zf.push_back(cl[j]->global().Z());
            }
            const auto w = line_weights(zf, gi.Z());
            double px = 0, py = 0;
            for(size_t jj = 0; jj < c.F.size(); jj++) {
                px += w[jj] * cl[c.F[jj]]->global().X();
                py += w[jj] * cl[c.F[jj]]->global().Y();
            }
            std::array<double, 2> r{};
            if(local_frame_) {
                auto lp = planes_[c.i]->globalToLocal(ROOT::Math::XYZPoint(px, py, gi.Z()));
                r = {(cl[c.i]->local().X() - lp.X()) * 1e3, (cl[c.i]->local().Y() - lp.Y()) * 1e3};
            } else {
                r = {(gi.X() - px) * 1e3, (gi.Y() - py) * 1e3};
            }
            // slopes of the line through F (mrad)
            const double zb = std::accumulate(zf.begin(), zf.end(), 0.) / static_cast<double>(zf.size());
            double szz = 0, szx = 0, szy = 0, xb = 0, yb = 0;
            for(size_t jj = 0; jj < c.F.size(); jj++) {
                xb += cl[c.F[jj]]->global().X();
                yb += cl[c.F[jj]]->global().Y();
            }
            xb /= static_cast<double>(zf.size());
            yb /= static_cast<double>(zf.size());
            for(size_t jj = 0; jj < c.F.size(); jj++) {
                szz += (zf[jj] - zb) * (zf[jj] - zb);
                szx += (zf[jj] - zb) * (cl[c.F[jj]]->global().X() - xb);
                szy += (zf[jj] - zb) * (cl[c.F[jj]]->global().Y() - yb);
            }
            const std::array<double, 2> th = {szx / szz * 1e3, szy / szz * 1e3};

            for(size_t ax = 0; ax < 2; ax++) {
                auto& a = acc_[k][ax][cls[c.i]];
                a.hist->Fill(r[ax]);
                a.n += 1;
                for(size_t jj = 0; jj < c.F.size(); jj++) {
                    a.sum_w[jj] += w[jj];
                    a.n_size[jj][cls[c.F[jj]]] += 1;
                }
                if(std::fabs(r[ax]) < window_) {
                    a.st += th[ax];
                    a.stt += th[ax] * th[ax];
                    a.sr += r[ax];
                    a.srt += r[ax] * th[ax];
                    a.ns += 1;
                }
            }
        }
    }
    return StatusCode::Success;
}

void AnalysisTelescopeResolution::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    const size_t np = planes_.size();
    const size_t nu = np * nclass_;
    auto U = [&](size_t j, size_t c) { return j * nclass_ + c; };
    LOG(STATUS) << "Tracks: " << n_tracks_ << ", used (all reference planes on the track): " << n_used_
                << ", with a DUT cluster: " << n_dut_;
    if(truth_tree_on_) {
        LOG(STATUS) << "Truth tree: " << truth_tree_->GetEntries() << " tracks, " << n_truth_missing_
                    << " skipped (a plane without an MC particle)";
        getROOTDirectory()->cd();
        truth_tree_->Write();
    }

    // ---------------------------------------------------------------- measurements
    struct Meas {
        size_t k, ax, s;
        double n, V, dV, outside, slope, eslope;
        bool used;
        std::vector<double> wm;              // mean weights (F order)
        std::vector<std::vector<double>> f;  // fractions (F order, class)
        double S;                            // scattering at k = 1 [um^2]
        std::vector<double> Vw, dVw, outw;   // V, dV, outside fraction for every residual window
    };
    std::vector<Meas> meas;
    for(size_t k = 0; k < combos_.size(); k++) {
        const auto& c = combos_[k];
        for(size_t ax = 0; ax < 2; ax++) {
            for(size_t s = 0; s < nclass_; s++) {
                const auto& a = acc_[k][ax][s];
                if(a.n < 1) {
                    continue;
                }
                Meas m{k, ax, s, a.n, 0, 0, 1, 0, 0, false, {}, {}, 0, {}, {}, {}};
                // median, then moments inside median +- window, for every residual window (the first is the nominal)
                auto* h = a.hist;
                const int nb = h->GetNbinsX();
                const double tot = h->Integral(0, nb + 1);
                double cum = h->GetBinContent(0), med = h->GetXaxis()->GetXmin();
                for(int b = 1; b <= nb; b++) {
                    cum += h->GetBinContent(b);
                    if(cum >= 0.5 * tot) {
                        med = h->GetBinCenter(b);
                        break;
                    }
                }
                for(auto win : windows_) {
                    double s0 = 0, s1 = 0, V = 0, dV = 0, out = 1;
                    for(int b = 1; b <= nb; b++) {
                        const double x = h->GetBinCenter(b);
                        if(std::fabs(x - med) < win) {
                            s0 += h->GetBinContent(b);
                            s1 += h->GetBinContent(b) * x;
                        }
                    }
                    if(s0 > 1) {
                        const double mean = s1 / s0;
                        double m2 = 0, m4 = 0;
                        for(int b = 1; b <= nb; b++) {
                            const double x = h->GetBinCenter(b);
                            if(std::fabs(x - med) < win) {
                                const double d2 = (x - mean) * (x - mean);
                                m2 += h->GetBinContent(b) * d2;
                                m4 += h->GetBinContent(b) * d2 * d2;
                            }
                        }
                        V = m2 / s0;
                        m4 /= s0;
                        dV = std::sqrt(std::max(m4 - V * V, 1e-6) / s0);
                        out = 1. - s0 / tot;
                    }
                    m.Vw.push_back(V);
                    m.dVw.push_back(dV);
                    m.outw.push_back(out);
                }
                m.V = m.Vw[0];
                m.dV = m.dVw[0];
                m.outside = m.outw[0];
                m.used = (a.n >= min_entries_ && m.outside <= max_outside_ && m.dV > 0);
                const double den = a.ns * a.stt - a.st * a.st;
                if(a.ns > 10 && den > 0) {
                    m.slope = (a.ns * a.srt - a.st * a.sr) / den; // um/mrad = mm
                    m.eslope = std::sqrt(m.V * a.ns / den);
                }
                for(size_t jj = 0; jj < c.F.size(); jj++) {
                    m.wm.push_back(a.sum_w[jj] / a.n);
                    std::vector<double> fr(nclass_);
                    for(size_t cc = 0; cc < nclass_; cc++) {
                        fr[cc] = a.n_size[jj][cc] / a.n;
                    }
                    m.f.push_back(fr);
                }
                m.S = scattering_S(c.i, c.F, m.wm);
                meas.push_back(m);
            }
        }
    }

    // ---------------------------------------------------------------- solve, per axis, with and without scattering
    struct Sol {
        Eigen::VectorXd u;
        Eigen::MatrixXd cov;
        std::vector<bool> fixed;
        double chi2{}, ndf{};
    };
    auto design = [&](const Meas& m) {
        Eigen::VectorXd row = Eigen::VectorXd::Zero(static_cast<long>(nu));
        const auto& c = combos_[m.k];
        row(static_cast<long>(U(c.i, m.s))) += 1.;
        for(size_t jj = 0; jj < c.F.size(); jj++) {
            for(size_t cc = 0; cc < nclass_; cc++) {
                row(static_cast<long>(U(c.F[jj], cc))) += m.wm[jj] * m.wm[jj] * m.f[jj][cc];
            }
        }
        return row;
    };
    auto solve = [&](size_t ax, double kscat, const std::vector<Meas>& M) {
        std::vector<const Meas*> rows;
        for(const auto& m : M) {
            if(m.ax == ax && m.used) {
                rows.push_back(&m);
            }
        }
        const auto nr = static_cast<long>(rows.size());
        Eigen::MatrixXd A(nr, static_cast<long>(nu));
        Eigen::VectorXd b(nr), W(nr);
        for(long r = 0; r < nr; r++) {
            A.row(r) = design(*rows[static_cast<size_t>(r)]).transpose();
            b(r) = rows[static_cast<size_t>(r)]->V - kscat * kscat * rows[static_cast<size_t>(r)]->S;
            W(r) = 1. / (rows[static_cast<size_t>(r)]->dV * rows[static_cast<size_t>(r)]->dV);
        }
        Sol sol;
        sol.u = Eigen::VectorXd::Zero(static_cast<long>(nu));
        sol.cov = Eigen::MatrixXd::Zero(static_cast<long>(nu), static_cast<long>(nu));
        sol.fixed.assign(nu, false);
        for(size_t q = 0; q < nu; q++) {
            sol.fixed[q] = (A.col(static_cast<long>(q)).cwiseAbs().maxCoeff() < 1e-12); // not measured at all
        }
        for(int iter = 0; iter < 50; iter++) {
            std::vector<long> fr;
            for(size_t q = 0; q < nu; q++) {
                if(!sol.fixed[q]) {
                    fr.push_back(static_cast<long>(q));
                }
            }
            Eigen::MatrixXd Af(nr, static_cast<long>(fr.size()));
            for(size_t q = 0; q < fr.size(); q++) {
                Af.col(static_cast<long>(q)) = A.col(fr[q]);
            }
            Eigen::MatrixXd N = Af.transpose() * W.asDiagonal() * Af;
            Eigen::VectorXd uf = N.ldlt().solve(Af.transpose() * W.asDiagonal() * b);
            bool neg = false;
            for(size_t q = 0; q < fr.size(); q++) {
                if(uf(static_cast<long>(q)) < 0) {
                    sol.fixed[static_cast<size_t>(fr[q])] = true;
                    neg = true;
                }
            }
            if(neg) {
                continue;
            }
            sol.u.setZero();
            for(size_t q = 0; q < fr.size(); q++) {
                sol.u(fr[q]) = uf(static_cast<long>(q));
            }
            const Eigen::VectorXd res = A * sol.u - b;
            sol.chi2 = res.cwiseProduct(res).cwiseProduct(W).sum();
            sol.ndf = static_cast<double>(nr) - static_cast<double>(fr.size());
            const Eigen::MatrixXd C = N.inverse() * std::max(1., sol.ndf > 0 ? sol.chi2 / sol.ndf : 1.);
            for(size_t p = 0; p < fr.size(); p++) {
                for(size_t q = 0; q < fr.size(); q++) {
                    sol.cov(fr[p], fr[q]) = C(static_cast<long>(p), static_cast<long>(q));
                }
            }
            break;
        }
        return sol;
    };

    // ---------------------------------------------------------------- outputs
    auto* top = getROOTDirectory();
    top->cd();
    // planes
    auto* tp = new TTree("planes", "planes in z order: index, name, z [mm], x/X0, DUT");
    int p_idx = 0, p_dut = 0;
    double p_z = 0, p_xx0 = 0;
    std::string p_name;
    tp->Branch("index", &p_idx);
    tp->Branch("name", &p_name);
    tp->Branch("z", &p_z);
    tp->Branch("xx0", &p_xx0);
    tp->Branch("dut", &p_dut);
    for(size_t j = 0; j < np; j++) {
        p_idx = static_cast<int>(j);
        p_name = planes_[j]->getName();
        p_z = z_nom_[j];
        p_xx0 = planes_[j]->materialBudget();
        p_dut = (j == dut_);
        tp->Fill();
    }

    const std::array<double, 2> kvals = {scattering_scale_, 0.};
    const std::array<std::string, 2> vname = {"scattering", "noscattering"};
    std::array<std::array<Sol, 2>, 2> sols; // [variant][axis]
    for(size_t v = 0; v < 2; v++) {
        for(size_t ax = 0; ax < 2; ax++) {
            sols[v][ax] = solve(ax, kvals[v], meas);
        }
    }

    // measurements tree
    auto* tm = new TTree("measurements", "one entry per residual histogram (measured plane, plane set, axis, size class)");
    int t_ax = 0, t_i = 0, t_mask = 0, t_s = 0, t_used = 0;
    double t_n = 0, t_V = 0, t_dV = 0, t_out = 0, t_S = 0, t_slope = 0, t_eslope = 0, t_pred_s = 0, t_pred_n = 0;
    std::vector<double> t_w, t_f, t_Vw, t_dVw, t_outw;
    tm->Branch("axis", &t_ax);
    tm->Branch("plane", &t_i);
    tm->Branch("mask", &t_mask);
    tm->Branch("size_class", &t_s);
    tm->Branch("used", &t_used);
    tm->Branch("n", &t_n);
    tm->Branch("V", &t_V);
    tm->Branch("dV", &t_dV);
    tm->Branch("outside", &t_out);
    tm->Branch("S", &t_S);
    tm->Branch("slope", &t_slope);
    tm->Branch("eslope", &t_eslope);
    tm->Branch("Vpred_scattering", &t_pred_s);
    tm->Branch("Vpred_noscattering", &t_pred_n);
    tm->Branch("w", &t_w);
    tm->Branch("f", &t_f);
    tm->Branch("V_windows", &t_Vw);
    tm->Branch("dV_windows", &t_dVw);
    tm->Branch("outside_windows", &t_outw);
    size_t n_warn = 0;
    for(const auto& m : meas) {
        const auto& c = combos_[m.k];
        t_ax = static_cast<int>(m.ax);
        t_i = static_cast<int>(c.i);
        t_mask = static_cast<int>(c.mask);
        t_s = static_cast<int>(m.s);
        t_used = m.used;
        t_n = m.n;
        t_V = m.V;
        t_dV = m.dV;
        t_out = m.outside;
        t_S = m.S;
        t_slope = m.slope;
        t_eslope = m.eslope;
        t_Vw = m.Vw;
        t_dVw = m.dVw;
        t_outw = m.outw;
        t_w.assign(np, 0.);
        t_f.assign(np * nclass_, 0.);
        for(size_t jj = 0; jj < c.F.size(); jj++) {
            t_w[c.F[jj]] = m.wm[jj];
            for(size_t cc = 0; cc < nclass_; cc++) {
                t_f[c.F[jj] * nclass_ + cc] = m.f[jj][cc];
            }
        }
        const auto row = design(m);
        t_pred_s = row.dot(sols[0][m.ax].u) + scattering_scale_ * scattering_scale_ * m.S;
        t_pred_n = row.dot(sols[1][m.ax].u);
        tm->Fill();
        if(m.used && std::fabs(m.slope) > slope_warn_ && std::fabs(m.slope) > 3 * m.eslope) {
            n_warn++;
            if(n_warn <= 10) {
                LOG(WARNING) << planes_[c.i]->getName() << " " << combo_name(c) << " " << (m.ax == 0 ? "x" : "y") << " size "
                             << m.s + 1 << ": residual vs track angle slope " << std::setprecision(3) << m.slope
                             << " um/mrad (= -dz [mm]) -> check the z of the planes";
            }
        }
    }
    if(n_warn > 10) {
        LOG(WARNING) << n_warn << " histograms in total with |residual vs angle slope| > " << slope_warn_ << " mm";
    }

    // pointing of a plane set F at the DUT: weights and size fractions from the DUT histograms of F (all DUT classes)
    auto pointing_k = [&](const std::vector<size_t>& F, size_t ax, const Sol& sol, double kscat, double& err) {
        unsigned mask = 0;
        for(auto j : F) {
            mask |= (1u << j);
        }
        std::vector<double> wsum(F.size(), 0.);
        std::vector<std::vector<double>> nsz(F.size(), std::vector<double>(nclass_, 0.));
        double ntot = 0;
        for(size_t k = 0; k < combos_.size(); k++) {
            if(combos_[k].i != dut_ || combos_[k].mask != mask) {
                continue;
            }
            for(size_t s = 0; s < nclass_; s++) {
                const auto& a = acc_[k][ax][s];
                ntot += a.n;
                for(size_t jj = 0; jj < F.size(); jj++) {
                    wsum[jj] += a.sum_w[jj];
                    for(size_t cc = 0; cc < nclass_; cc++) {
                        nsz[jj][cc] += a.n_size[jj][cc];
                    }
                }
            }
        }
        std::vector<double> wm(F.size());
        Eigen::VectorXd g = Eigen::VectorXd::Zero(static_cast<long>(nu));
        if(ntot < 1) {
            std::vector<double> zf;
            for(auto j : F) {
                zf.push_back(z_nom_[j]);
            }
            wm = line_weights(zf, z_nom_[dut_]);
            for(size_t jj = 0; jj < F.size(); jj++) {
                for(size_t cc = 0; cc < nclass_; cc++) {
                    g(static_cast<long>(U(F[jj], cc))) = wm[jj] * wm[jj] / static_cast<double>(nclass_);
                }
            }
        } else {
            for(size_t jj = 0; jj < F.size(); jj++) {
                wm[jj] = wsum[jj] / ntot;
                for(size_t cc = 0; cc < nclass_; cc++) {
                    g(static_cast<long>(U(F[jj], cc))) = wm[jj] * wm[jj] * nsz[jj][cc] / ntot;
                }
            }
        }
        const double P = g.dot(sol.u) + kscat * kscat * scattering_S(dut_, F, wm);
        err = std::sqrt(std::max(g.dot(sol.cov * g), 0.));
        return P;
    };
    auto pointing = [&](const std::vector<size_t>& F, size_t ax, size_t v, double& err) {
        return pointing_k(F, ax, sols[v][ax], kvals[v], err);
    };

    for(size_t v = 0; v < 2; v++) {
        for(size_t ax = 0; ax < 2; ax++) {
            const auto& sol = sols[v][ax];
            const std::string axn = ax == 0 ? "x" : "y";
            auto* dir = make_dir(top, "results/" + vname[v] + "/" + axn);
            dir->cd();
            auto* hs = new TH2D("sigma_int",
                                ("#sigma_{int}(plane, cluster size class) [#mum], " + vname[v] + ", " + axn +
                                 ";plane;cluster size class")
                                    .c_str(),
                                static_cast<int>(np),
                                -0.5,
                                static_cast<double>(np) - 0.5,
                                static_cast<int>(nclass_),
                                0.5,
                                static_cast<double>(nclass_) + 0.5);
            for(size_t j = 0; j < np; j++) {
                hs->GetXaxis()->SetBinLabel(static_cast<int>(j + 1), planes_[j]->getName().c_str());
                for(size_t cc = 0; cc < nclass_; cc++) {
                    const double u = sol.u(static_cast<long>(U(j, cc)));
                    const double du = std::sqrt(std::max(sol.cov(static_cast<long>(U(j, cc)), static_cast<long>(U(j, cc))), 0.));
                    const double sg = std::sqrt(std::max(u, 0.));
                    hs->SetBinContent(static_cast<int>(j + 1), static_cast<int>(cc + 1), sg);
                    hs->SetBinError(static_cast<int>(j + 1), static_cast<int>(cc + 1), sg > 0 ? du / (2 * sg) : std::sqrt(du));
                }
            }
            hs->SetOption("COLZ TEXTE"); // default draw option in TBrowser / viewers
            hs->SetStats(false);
            // hs is attached to dir and written with it

            // pointing vs N
            auto* gp = new TGraphErrors();
            gp->SetName("pointing_vs_nplanes");
            gp->SetTitle(("pointing resolution at the DUT, " + vname[v] + ", " + axn +
                          ";number of planes in the track;pointing resolution [#mum]")
                             .c_str());
            std::ostringstream logp;
            for(const auto& F : pointing_sets_) {
                double e = 0;
                const double P = pointing(F, ax, v, e);
                const double sp = std::sqrt(std::max(P, 0.));
                const int ip = gp->GetN();
                gp->SetPoint(ip, static_cast<double>(F.size()), sp);
                gp->SetPointError(ip, 0, sp > 0 ? e / (2 * sp) : 0);
                logp << "  {";
                for(auto j : F) {
                    logp << j;
                }
                logp << "} " << std::fixed << std::setprecision(2) << sp;
            }
            gp->SetMarkerStyle(20);
            gp->SetMarkerSize(1.2f);
            gp->SetLineWidth(2);
            set_frame(gp, 1.25);
            gp->Write();
            // the same as a histogram (bin = number of planes), shown by any viewer without a draw option
            auto* hp = new TH1D("pointing_vs_nplanes_hist",
                                ("pointing resolution at the DUT, " + vname[v] + ", " + axn +
                                 ";number of planes in the track;pointing resolution [#mum]")
                                    .c_str(),
                                static_cast<int>(refs_.size()) + 1,
                                0.5,
                                static_cast<double>(refs_.size()) + 1.5);
            for(int ip = 0; ip < gp->GetN(); ip++) {
                const int b = hp->FindBin(gp->GetPointX(ip));
                hp->SetBinContent(b, gp->GetPointY(ip));
                hp->SetBinError(b, gp->GetErrorY(ip));
            }
            hp->SetOption("E1 TEXT0");
            hp->SetMarkerStyle(20);
            hp->SetMarkerSize(1.2f);
            hp->SetStats(false);
            hp->SetMinimum(0);
            hp->SetMaximum(gp->GetMaximum());

            // DUT sigma_int(s) = V_DUT(s;F) - pointing(F), vs the pointing, for every plane set F
            for(size_t s = 0; s < nclass_; s++) {
                auto* gd = new TGraphErrors();
                gd->SetName(("dut_sigma_int_vs_pointing_size" + std::to_string(s + 1)).c_str());
                gd->SetTitle(("DUT #sigma_{int}(size class " + std::to_string(s + 1) + ") = #sqrt{V_{DUT} - pointing^{2}}, " +
                              vname[v] + ", " + axn + ";pointing resolution (plane set F) [#mum];DUT #sigma_{int} [#mum]")
                                 .c_str());
                for(const auto& m : meas) {
                    const auto& c = combos_[m.k];
                    if(c.i != dut_ || m.ax != ax || m.s != s || !m.used) {
                        continue;
                    }
                    double e = 0;
                    const double P = pointing(c.F, ax, v, e);
                    const double d2 = m.V - P;
                    if(d2 <= 0 || P <= 0) {
                        continue;
                    }
                    const int ip = gd->GetN();
                    gd->SetPoint(ip, std::sqrt(P), std::sqrt(d2));
                    gd->SetPointError(ip, e / (2 * std::sqrt(P)), std::sqrt(m.dV * m.dV + e * e) / (2 * std::sqrt(d2)));
                }
                gd->SetMarkerStyle(20);
                gd->SetMarkerSize(0.8f);
                set_frame(gd, 1.15);
                gd->Write();
            }

            // log
            std::ostringstream lg;
            lg << "[" << vname[v] << (v == 0 ? " k=" + std::to_string(scattering_scale_) : std::string()) << ", " << axn
               << "] chi2/ndf = " << std::fixed << std::setprecision(1) << sol.chi2 << "/" << sol.ndf << "\n";
            for(size_t j = 0; j < np; j++) {
                lg << "    " << std::setw(10) << planes_[j]->getName() << " sigma_int(size class):";
                for(size_t cc = 0; cc < nclass_; cc++) {
                    const double u = sol.u(static_cast<long>(U(j, cc)));
                    lg << " " << std::setw(6) << std::setprecision(2) << std::sqrt(std::max(u, 0.))
                       << (sol.fixed[U(j, cc)] ? "*" : " ");
                }
                lg << "\n";
            }
            lg << "    pointing at the DUT:" << logp.str();
            LOG(STATUS) << lg.str();
        }
    }

    // ---------------------------------------------------------------- scan of the scattering scale k
    auto sigma_vec = [&](const Sol& sol) {
        std::vector<double> v(nu);
        for(size_t q = 0; q < nu; q++) {
            v[q] = std::sqrt(std::max(sol.u(static_cast<long>(q)), 0.));
        }
        return v;
    };
    auto pointing_vec = [&](size_t ax, const Sol& sol, double kscat) {
        std::vector<double> v;
        for(const auto& F : pointing_sets_) {
            double e = 0;
            v.push_back(std::sqrt(std::max(pointing_k(F, ax, sol, kscat, e), 0.)));
        }
        return v;
    };
    std::vector<int> p_n;
    for(const auto& F : pointing_sets_) {
        p_n.push_back(static_cast<int>(F.size()));
    }
    if(!kscan_.empty()) {
        top->cd();
        auto* tks = new TTree("kscan",
                              "linear model re-solved for a scan of the scattering scale k: chi2/ndf of the telescope rows "
                              "(measured plane != DUT, ndf = rows - free telescope parameters) and of all rows, slope of the "
                              "DUT sigma_int (size class 1, 2) = sqrt(V - pointing^2) vs the pointing of the plane set (sets "
                              "with pointing < scattering_scale_scan_max_pointing), pointing at the DUT per pointing set [um], "
                              "sigma_int [um] (plane x class)");
        int q_ax = 0;
        double q_k = 0, q_ct = 0, q_ca = 0, q_s1 = 0, q_s2 = 0, q_chi2 = 0, q_ndf = 0;
        std::vector<double> q_P, q_sig;
        std::vector<int> q_n = p_n;
        tks->Branch("axis", &q_ax);
        tks->Branch("k", &q_k);
        tks->Branch("chi2ndf_tel", &q_ct);
        tks->Branch("chi2ndf_all", &q_ca);
        tks->Branch("chi2", &q_chi2);
        tks->Branch("ndf", &q_ndf);
        tks->Branch("dut_slope_size1", &q_s1);
        tks->Branch("dut_slope_size2", &q_s2);
        tks->Branch("pointing", &q_P);
        tks->Branch("pointing_nplanes", &q_n);
        tks->Branch("sigma_int", &q_sig);
        const auto nk = static_cast<size_t>(std::lround(kscan_[2]));
        std::ostringstream lk;
        lk << "scattering scale scan:";
        for(size_t ax = 0; ax < 2; ax++) {
            double best_k = 0, best_c = std::numeric_limits<double>::max();
            for(size_t ik = 0; ik < nk; ik++) {
                const double kk =
                    nk > 1 ? kscan_[0] + (kscan_[1] - kscan_[0]) * static_cast<double>(ik) / static_cast<double>(nk - 1)
                           : kscan_[0];
                const auto sol = solve(ax, kk, meas);
                double ct = 0, ca = 0, ntel = 0, nall = 0;
                for(const auto& m : meas) {
                    if(m.ax != ax || !m.used) {
                        continue;
                    }
                    const double r = design(m).dot(sol.u) - (m.V - kk * kk * m.S);
                    const double c2 = r * r / (m.dV * m.dV);
                    ca += c2;
                    nall += 1;
                    if(combos_[m.k].i != dut_) {
                        ct += c2;
                        ntel += 1;
                    }
                }
                double nfree = 0, nfree_tel = 0;
                for(size_t q = 0; q < nu; q++) {
                    if(!sol.fixed[q]) {
                        nfree += 1;
                        nfree_tel += (q / nclass_ != dut_) ? 1 : 0;
                    }
                }
                q_ax = static_cast<int>(ax);
                q_k = kk;
                q_chi2 = ca;
                q_ndf = nall - nfree;
                q_ct = ct / std::max(ntel - nfree_tel, 1.);
                q_ca = ca / std::max(nall - nfree, 1.);
                // DUT sigma_int vs pointing: least-squares slope of sqrt(V - P) vs sqrt(P), unweighted
                for(size_t s = 0; s < 2; s++) {
                    double n = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
                    for(const auto& m : meas) {
                        const auto& c = combos_[m.k];
                        if(c.i != dut_ || m.ax != ax || m.s != s || !m.used) {
                            continue;
                        }
                        double e = 0;
                        const double P = pointing_k(c.F, ax, sol, kk, e);
                        if(P > 0 && P < kscan_max_pointing_ * kscan_max_pointing_ && m.V > P) {
                            const double x = std::sqrt(P), y = std::sqrt(m.V - P);
                            n += 1;
                            sx += x;
                            sy += y;
                            sxx += x * x;
                            sxy += x * y;
                        }
                    }
                    const double den = n * sxx - sx * sx;
                    const double sl = (n > 3 && den > 0) ? (n * sxy - sx * sy) / den : std::numeric_limits<double>::quiet_NaN();
                    (s == 0 ? q_s1 : q_s2) = sl;
                }
                q_P = pointing_vec(ax, sol, kk);
                q_sig = sigma_vec(sol);
                tks->Fill();
                if(q_ct < best_c) {
                    best_c = q_ct;
                    best_k = kk;
                }
            }
            lk << "  " << (ax == 0 ? "x" : "y") << ": telescope chi2/ndf minimal at k = " << std::fixed << std::setprecision(2)
               << best_k << " (" << std::setprecision(1) << best_c << ")";
        }
        tks->Write();
        LOG(STATUS) << lk.str();
    }

    // ---------------------------------------------------------------- the linear model for every residual window
    if(windows_.size() > 1) {
        top->cd();
        auto* tws = new TTree("window_scan",
                              "linear model solved with the V of every residual window (window [um], variant 0: scattering "
                              "(k = scattering_scale), 1: no scattering): chi2, ndf, used rows, sigma_int [um] (plane x "
                              "class), pointing at the DUT per pointing set [um]");
        int w_ax = 0, w_var = 0;
        double w_win = 0, w_chi2 = 0, w_ndf = 0, w_nused = 0;
        std::vector<double> w_sig, w_P;
        std::vector<int> w_n = p_n;
        tws->Branch("window", &w_win);
        tws->Branch("variant", &w_var);
        tws->Branch("axis", &w_ax);
        tws->Branch("chi2", &w_chi2);
        tws->Branch("ndf", &w_ndf);
        tws->Branch("n_used", &w_nused);
        tws->Branch("sigma_int", &w_sig);
        tws->Branch("pointing", &w_P);
        tws->Branch("pointing_nplanes", &w_n);
        for(size_t wi = 0; wi < windows_.size(); wi++) {
            auto M = meas;
            double nused = 0;
            for(auto& m : M) {
                m.V = m.Vw[wi];
                m.dV = m.dVw[wi];
                m.outside = m.outw[wi];
                m.used = (m.n >= min_entries_ && m.outside <= max_outside_ && m.dV > 0);
            }
            for(size_t v = 0; v < 2; v++) {
                for(size_t ax = 0; ax < 2; ax++) {
                    nused = 0;
                    for(const auto& m : M) {
                        nused += (m.ax == ax && m.used) ? 1 : 0;
                    }
                    const auto sol = solve(ax, kvals[v], M);
                    w_win = windows_[wi];
                    w_var = static_cast<int>(v);
                    w_ax = static_cast<int>(ax);
                    w_chi2 = sol.chi2;
                    w_ndf = sol.ndf;
                    w_nused = nused;
                    w_sig = sigma_vec(sol);
                    w_P = pointing_vec(ax, sol, kvals[v]);
                    tws->Fill();
                }
            }
        }
        tws->Write();
    }

    // ---------------------------------------------------------------- analytic pointing (MALTA telescope paper)
    if(analytic_sigma_int_ > 0) {
        top->cd();
        auto* ta = new TTree("analytic_pointing",
                             "analytic pointing at the DUT for every pointing set: all planes sigma = analytic_sigma_int, "
                             "unweighted straight line, nominal z; without scattering, with Highland scattering (k = 1) and "
                             "with k = scattering_scale [um]");
        std::string a_set;
        int a_n = 0, a_mask = 0;
        double a_sig = analytic_sigma_int_, a_p0 = 0, a_p1 = 0, a_pk = 0;
        ta->Branch("set", &a_set);
        ta->Branch("nplanes", &a_n);
        ta->Branch("mask", &a_mask);
        ta->Branch("sigma_int", &a_sig);
        ta->Branch("no_scattering", &a_p0);
        ta->Branch("with_scattering", &a_p1);
        ta->Branch("with_scattering_k", &a_pk);
        std::ostringstream la;
        la << "analytic pointing (sigma_int " << analytic_sigma_int_ << " um), no scattering / Highland:";
        for(const auto& F : pointing_sets_) {
            std::vector<double> zf;
            a_set.clear();
            a_mask = 0;
            for(auto j : F) {
                zf.push_back(z_nom_[j]);
                a_set += std::to_string(j);
                a_mask |= (1 << j);
            }
            const auto w = line_weights(zf, z_nom_[dut_]);
            double v0 = 0;
            for(auto wj : w) {
                v0 += wj * wj * analytic_sigma_int_ * analytic_sigma_int_;
            }
            const double S = scattering_S(dut_, F, w);
            a_n = static_cast<int>(F.size());
            a_p0 = std::sqrt(v0);
            a_p1 = std::sqrt(v0 + S);
            a_pk = std::sqrt(v0 + scattering_scale_ * scattering_scale_ * S);
            ta->Fill();
            la << "  {" << a_set << "} " << std::fixed << std::setprecision(2) << a_p0 << " / " << a_p1;
        }
        ta->Write();
        LOG(STATUS) << la.str();
    }

    // ---------------------------------------------------------------- per-track Linear Fit
    if(linear_fit_on_) {
        auto* d = make_dir(top, "linear_fit");
        d->cd();
        auto* tl = new TTree("results",
                             "per-track Linear Fit at the DUT (sigma_int from linear_fit_sigma_int_x/_y): tracks, mean and RMS "
                             "over tracks of sigma_DUT, sqrt(mean sigma_DUT^2), weights of the reference planes [um]");
        int l_ax = 0;
        double l_n = lf_n_, l_mean = 0, l_rms = 0, l_rsq = 0;
        std::vector<double> l_w = lf_w_;
        tl->Branch("axis", &l_ax);
        tl->Branch("n", &l_n);
        tl->Branch("mean", &l_mean);
        tl->Branch("rms", &l_rms);
        tl->Branch("rms_of_sq", &l_rsq);
        tl->Branch("w", &l_w);
        std::ostringstream ll;
        ll << "per-track Linear Fit (" << lf_n_ << " tracks):";
        for(size_t ax = 0; ax < 2; ax++) {
            l_ax = static_cast<int>(ax);
            l_mean = lf_n_ > 0 ? lf_s1_[ax] / lf_n_ : 0.;
            l_rms = lf_n_ > 0 ? std::sqrt(std::max(lf_s2_[ax] / lf_n_ - l_mean * l_mean, 0.)) : 0.;
            l_rsq = lf_n_ > 0 ? std::sqrt(lf_s2_[ax] / lf_n_) : 0.;
            tl->Fill();
            ll << "  " << (ax == 0 ? "x " : "y ") << std::fixed << std::setprecision(3) << l_mean << " +- " << l_rms;
        }
        tl->Write();
        LOG(STATUS) << ll.str();
        top->cd();
    }

    // ---------------------------------------------------------------- kinks: Gaussian core and window RMS
    top->cd();
    auto* tk = new TTree("kinks",
                         "one entry per kink histogram (set, variant, axis), angles in urad: Gaussian core fit (iterated in "
                         "mean +- kink_core_nsigma sigma), RMS^2 inside mean +- kink_window_nsigma sigma_core, S = Highland "
                         "scattering variance at k = 1, a2_j = (1e3 a_j)^2 [urad^2/um^2] so that resolution term = "
                         "sum_j a2_j sigma_j^2, f = size fractions (plane x class)");
    std::string k_name;
    int k_maskA = 0, k_maskB = 0, k_var = 0, k_ax = 0, k_ok = 0;
    double k_n = 0, k_mean = 0, k_sig = 0, k_dsig = 0, k_chi2 = 0, k_ndf = 0, k_V = 0, k_dV = 0, k_win = 0, k_out = 0,
           k_S = 0, k_p = momentum_ / 1e3;
    std::vector<double> k_a2, k_f;
    tk->Branch("name", &k_name);
    tk->Branch("maskA", &k_maskA);
    tk->Branch("maskB", &k_maskB);
    tk->Branch("variant", &k_var);
    tk->Branch("axis", &k_ax);
    tk->Branch("ok", &k_ok);
    tk->Branch("n", &k_n);
    tk->Branch("mean", &k_mean);
    tk->Branch("sigma_core", &k_sig);
    tk->Branch("dsigma_core", &k_dsig);
    tk->Branch("chi2_core", &k_chi2);
    tk->Branch("ndf_core", &k_ndf);
    tk->Branch("V_window", &k_V);
    tk->Branch("dV_window", &k_dV);
    tk->Branch("window", &k_win);
    tk->Branch("outside", &k_out);
    tk->Branch("S", &k_S);
    tk->Branch("momentum_GeV", &k_p);
    tk->Branch("a2", &k_a2);
    tk->Branch("f", &k_f);
    std::ostringstream lk;
    lk << "Kink angles [urad] (sigma_core / sqrt(V_window); Highland at k = 1: sqrt(S)):\n";
    for(auto& ks : kinks_) {
        k_name = ks.name;
        k_maskA = 0;
        k_maskB = 0;
        for(auto j : ks.A) {
            k_maskA |= (1 << j);
        }
        for(auto j : ks.B) {
            k_maskB |= (1 << j);
        }
        k_S = ks.S_nom;
        k_a2.assign(np, 0.);
        for(size_t j = 0; j < np; j++) {
            k_a2[j] = (1e3 * ks.a_nom[j]) * (1e3 * ks.a_nom[j]);
        }
        lk << "    " << std::setw(16) << ks.name << "  sqrt(S) " << std::fixed << std::setprecision(0) << std::sqrt(ks.S_nom);
        for(size_t v = 0; v < 2; v++) {
            k_var = static_cast<int>(v);
            k_n = ks.n[v];
            k_f.assign(np * nclass_, 0.);
            for(size_t j = 0; j < np; j++) {
                for(size_t cc = 0; cc < nclass_; cc++) {
                    k_f[j * nclass_ + cc] = ks.n[v] > 0 ? ks.nsz[v][j][cc] / ks.n[v] : 0.;
                }
            }
            for(size_t ax = 0; ax < 2; ax++) {
                k_ax = static_cast<int>(ax);
                auto* h = ks.h[v][ax];
                k_ok = 0;
                k_mean = k_sig = k_dsig = k_chi2 = k_ndf = k_V = k_dV = k_win = 0;
                k_out = 1;
                const double tot = h->Integral(0, h->GetNbinsX() + 1);
                if(tot >= min_entries_) {
                    // start: median and 1.4826 MAD
                    const int nb = h->GetNbinsX();
                    auto quantile = [&](double q) {
                        double cum = h->GetBinContent(0);
                        for(int b = 1; b <= nb; b++) {
                            cum += h->GetBinContent(b);
                            if(cum >= q * tot) {
                                return h->GetBinCenter(b);
                            }
                        }
                        return h->GetXaxis()->GetXmax();
                    };
                    double mu = quantile(0.5);
                    double sg = 0.5 * (quantile(0.8413) - quantile(0.1587));
                    sg = std::max(sg, 2 * kink_bin_width_);
                    TF1 g("kink_core", "gaus", -kink_range_, kink_range_);
                    bool fit_ok = false;
                    for(int it = 0; it < 6; it++) {
                        const double lo = mu - kink_core_nsigma_ * sg, hi = mu + kink_core_nsigma_ * sg;
                        g.SetParameters(h->GetMaximum(), mu, sg);
                        g.SetRange(lo, hi);
                        auto r = h->Fit(&g, "QNSR0");
                        if(!r.Get() || r->Status() != 0) {
                            fit_ok = false;
                            break;
                        }
                        fit_ok = true;
                        mu = g.GetParameter(1);
                        sg = std::fabs(g.GetParameter(2));
                        k_dsig = g.GetParError(2);
                        k_chi2 = r->Chi2();
                        k_ndf = r->Ndf();
                    }
                    if(fit_ok) {
                        k_ok = 1;
                        k_mean = mu;
                        k_sig = sg;
                        // RMS^2 inside mean +- kink_window_nsigma * sigma_core
                        k_win = kink_window_nsigma_ * sg;
                        double s0 = 0, s1 = 0;
                        for(int b = 1; b <= nb; b++) {
                            const double x = h->GetBinCenter(b);
                            if(std::fabs(x - mu) < k_win) {
                                s0 += h->GetBinContent(b);
                                s1 += h->GetBinContent(b) * x;
                            }
                        }
                        if(s0 > 1) {
                            const double mean = s1 / s0;
                            double m2 = 0, m4 = 0;
                            for(int b = 1; b <= nb; b++) {
                                const double x = h->GetBinCenter(b);
                                if(std::fabs(x - mu) < k_win) {
                                    const double d2 = (x - mean) * (x - mean);
                                    m2 += h->GetBinContent(b) * d2;
                                    m4 += h->GetBinContent(b) * d2 * d2;
                                }
                            }
                            k_V = m2 / s0;
                            k_dV = std::sqrt(std::max(m4 / s0 - k_V * k_V, 1e-6) / s0);
                            k_out = 1. - s0 / tot;
                        }
                    }
                }
                if(v == 0) {
                    lk << "  " << (ax == 0 ? "x " : "y ") << std::setprecision(0) << k_sig << " / " << std::sqrt(k_V);
                }
                tk->Fill();
            }
        }
        lk << "\n";
    }
    tk->Write();
    if(!kinks_.empty()) {
        LOG(STATUS) << lk.str();
    }
    top->cd();
}
