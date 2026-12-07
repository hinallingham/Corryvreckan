/**
 * @file
 * @brief Box (x) (core + tail Gauss) fit of the DUT residuals with a binned Poisson likelihood, as the Python macros
 *        coretail_common.py / dut_residual_tail_motivation.py / dut_residual_w_determination.py (MALTA2 telescope).
 *
 *  F(r) = A_core B(r; mu, s_core, w) + sum_i A_tail,i B(r; mu, s_tail,i, w)
 *  B(r; mu, s, w) = 1/2 [erf((r - mu + w/2)/(sqrt2 s)) - erf((r - mu - w/2)/(sqrt2 s))]
 *  ntail = 0: one Gauss (A, mu, s); ntail = 1: (A_core, mu, s_core, s_tail, A_tail); ntail = 2: + (s_tail2, A_tail2);
 *  w fixed, or (wfree) an extra last parameter.
 *  Range |x - mu0| < R around the median bin mu0 (first bin whose cumulative content reaches half of the total),
 *  bin centres x. The Baker-Cousins chi2 (sum of squared signed Poisson deviance residuals, empty bins included) is
 *  minimised (Minuit2, bounded parameters) from every start value; the lowest wins. Covariance = pinv(J^T J) with J
 *  the Jacobian of the deviance residuals; the core is the narrowest Gaussian (parameters permuted).
 *  Goodness of fit: Pearson chi2 after merging neighbouring bins until the expected count >= 5, ndf = groups - npar;
 *  errors scaled by sqrt(max(1, chi2/ndf)) (scale_errors).
 */
#ifndef CORRYVRECKAN_ANALYSISDUT_CORETAILFIT_H
#define CORRYVRECKAN_ANALYSISDUT_CORETAILFIT_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <vector>

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <Math/ProbFuncMathCore.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>

namespace corryvreckan {
    namespace coretail {

        struct Result {
            bool ok{false};
            int ntail{1};
            bool wfree{false};
            std::vector<double> q, e;            // parameters and errors (after the core permutation)
            std::vector<std::vector<double>> cov;  // (scaled) covariance
            double mu{0}, s_core{0}, ds_core{0}, s_tail{0}, ds_tail{0}, f{0}, df{0}, w{0}, dw{0};
            double A_core{0}, A_tail{0};
            double chi2_bc{0}, chi2{0}, pval{0};
            int ndf{0};
            double range{0}, mu0{0}, frac_out{0}, n{0};
        };

        inline double box(double r, double mu, double s, double w) {
            return 0.5 * (std::erf((r - mu + w / 2.) / (std::sqrt(2.) * s)) - std::erf((r - mu - w / 2.) / (std::sqrt(2.) * s)));
        }
        // d box / d mu and d box / d s
        inline void dbox(double r, double mu, double s, double w, double& dmu, double& ds) {
            const double c = std::sqrt(2.) * s;
            const double a = (r - mu + w / 2.) / c, b = (r - mu - w / 2.) / c;
            const double ga = std::exp(-a * a), gb = std::exp(-b * b);
            const double k = 1. / std::sqrt(M_PI);  // 0.5 * 2/sqrt(pi)
            dmu = k * (-ga + gb) / c;
            ds = k * (-ga * a + gb * b) / s;
        }

        struct Model {
            int ntail;
            bool wfree;
            double wfix;
            int npar() const { return 3 + 2 * ntail + (wfree ? 1 : 0); }
            double w(const double* q) const { return wfree ? q[npar() - 1] : wfix; }
            double value(double r, const double* q) const {
                const double ww = w(q);
                double v = q[0] * box(r, q[1], q[2], ww);
                for(int i = 0; i < ntail; ++i) {
                    v += q[4 + 2 * i] * box(r, q[1], q[3 + 2 * i], ww);
                }
                return v;
            }
            // gradient of the model value w.r.t. the parameters
            void grad(double r, const double* q, std::vector<double>& g) const {
                const int np = npar();
                g.assign(static_cast<size_t>(np), 0.);
                const double ww = w(q);
                auto comp = [&](int ia, int is) {
                    double dmu = 0, ds = 0;
                    dbox(r, q[1], q[is], ww, dmu, ds);
                    g[static_cast<size_t>(ia)] += box(r, q[1], q[is], ww);
                    g[1] += q[ia] * dmu;
                    g[static_cast<size_t>(is)] += q[ia] * ds;
                    if(wfree) {
                        // d box / d w = 1/2 * 2/sqrt(pi) * [exp(-a^2) + exp(-b^2)] / (2 sqrt2 s)
                        const double c = std::sqrt(2.) * q[is];
                        const double a = (r - q[1] + ww / 2.) / c, b = (r - q[1] - ww / 2.) / c;
                        g[static_cast<size_t>(np - 1)] += q[ia] * (std::exp(-a * a) + std::exp(-b * b)) / (2. * c * std::sqrt(M_PI));
                    }
                };
                comp(0, 2);
                for(int i = 0; i < ntail; ++i) {
                    comp(4 + 2 * i, 3 + 2 * i);
                }
            }
        };

        // signed Poisson deviance residual (sum of squares = Baker-Cousins chi2), as coretail_common.dev
        inline double dev(double m, double n) {
            m = std::max(m, 1e-12);
            const double t = 2. * (m - n + (n > 0 ? n * std::log(n / m) : 0.));
            const double s = (n - m) > 0 ? 1. : ((n - m) < 0 ? -1. : 0.);
            return s * std::sqrt(std::max(t, 0.));
        }
        // d dev / d m
        inline double ddev(double m, double n) {
            m = std::max(m, 1e-12);
            const double t = 2. * (m - n + (n > 0 ? n * std::log(n / m) : 0.));
            if(t < 1e-10) {
                return -1. / std::sqrt(m);
            }
            return -std::fabs(m - n) / (m * std::sqrt(t));
        }

        // Pearson chi2 after merging neighbouring bins until the expected count >= mmin (coretail_common.gof)
        inline void gof(const std::vector<double>& n, const std::vector<double>& m, int npar, double& chi2, int& ndf, double& pval,
                        double mmin = 5.) {
            std::vector<double> gn, gm;
            double an = 0, am = 0;
            for(size_t i = 0; i < n.size(); ++i) {
                an += n[i];
                am += m[i];
                if(am >= mmin) {
                    gn.push_back(an);
                    gm.push_back(am);
                    an = am = 0;
                }
            }
            if(am > 0 && !gm.empty()) {
                gn.back() += an;
                gm.back() += am;
            }
            chi2 = 0;
            for(size_t i = 0; i < gn.size(); ++i) {
                chi2 += (gn[i] - gm[i]) * (gn[i] - gm[i]) / gm[i];
            }
            ndf = static_cast<int>(gn.size()) - npar;
            pval = ndf > 0 ? ROOT::Math::chisquared_cdf_c(chi2, ndf) : 0.;
        }

        /**
         * @param x, y bin centres and contents (1 um bins in practice)
         * @param ntail 0, 1 or 2
         * @param w box width (ignored when wfree)
         * @param R range around the median bin
         * @param scale_errors scale the covariance by max(1, chi2/ndf)
         */
        inline Result fit(const std::vector<double>& x, const std::vector<double>& y, int ntail, double w, double R, bool wfree = false,
                          bool scale_errors = true) {
            Result res;
            res.ntail = ntail;
            res.wfree = wfree;
            res.range = R;
            const double tot = std::accumulate(y.begin(), y.end(), 0.);
            res.n = tot;
            if(tot <= 0 || x.empty()) {
                return res;
            }
            // mu0 = x[searchsorted(cumsum(y), tot / 2)] (side "left": first index with cumsum >= tot / 2)
            double cum = 0, mu0 = x.back();
            for(size_t i = 0; i < y.size(); ++i) {
                cum += y[i];
                if(cum >= 0.5 * tot) {
                    mu0 = x[i];
                    break;
                }
            }
            res.mu0 = mu0;
            std::vector<double> xm, ym;
            double out = 0;
            for(size_t i = 0; i < x.size(); ++i) {
                if(std::fabs(x[i] - mu0) < R) {
                    xm.push_back(x[i]);
                    ym.push_back(y[i]);
                }
                if(std::fabs(x[i] - mu0) >= R) {
                    out += y[i];
                }
            }
            res.frac_out = out / tot;
            if(xm.size() < 10) {
                return res;
            }
            const double ymax = *std::max_element(ym.begin(), ym.end());
            const double inf = std::numeric_limits<double>::infinity();
            Model mod{ntail, wfree, w};
            const int np = mod.npar();
            std::vector<std::vector<double>> starts;
            std::vector<double> lo, hi;
            if(wfree) {
                // dut_residual_w_determination.py (ntail = 1)
                for(double sc0 : {4., 8., 14.}) {
                    for(auto [st0, f0] : {std::pair<double, double>{15, 0.1}, {25, 0.05}, {12, 0.3}}) {
                        starts.push_back({ymax * (1 - f0), mu0, sc0, st0, ymax * f0, 36.0});
                    }
                }
                lo = {0, mu0 - 10, 1, 3, 0, 25};
                hi = {inf, mu0 + 10, 40, 100, inf, 45};
            } else if(ntail == 0) {
                // dut_residual_tail_motivation.py, one box (x) one Gauss
                starts.push_back({ymax, mu0, 7.0});
                lo = {0, mu0 - 10, 0.5};
                hi = {inf, mu0 + 10, 60};
            } else if(ntail == 1) {
                for(double sc0 : {4., 8., 14.}) {
                    for(auto [st0, f0] : {std::pair<double, double>{15, 0.1}, {25, 0.05}, {40, 0.05}, {12, 0.3}}) {
                        starts.push_back({ymax * (1 - f0), mu0, sc0, st0, ymax * f0});
                    }
                }
                lo = {0, mu0 - 10, 1, 3, 0};
                hi = {inf, mu0 + 10, 40, 100, inf};
            } else {
                for(double sc0 : {4., 8.}) {
                    starts.push_back({ymax * 0.85, mu0, sc0, 12.0, ymax * 0.12, 30.0, ymax * 0.01});
                }
                for(double sc0 : {4., 8.}) {
                    starts.push_back({ymax * 0.85, mu0, sc0, 18.0, ymax * 0.1, 40.0, ymax * 0.005});
                }
                lo = {0, mu0 - 10, 1, 3, 0, 3, 0};
                hi = {inf, mu0 + 10, 40, 100, inf, 150, inf};
            }
            auto bc = [&](const double* q) {
                double c = 0;
                for(size_t i = 0; i < xm.size(); ++i) {
                    const double d = dev(mod.value(xm[i], q), ym[i]);
                    c += d * d;
                }
                return c;
            };
            ROOT::Math::Functor fcn(bc, static_cast<unsigned int>(np));
            std::vector<double> best;
            double best_c = inf;
            for(const auto& q0 : starts) {
                std::unique_ptr<ROOT::Math::Minimizer> mn(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
                mn->SetFunction(fcn);
                mn->SetPrintLevel(-1);
                mn->SetStrategy(2);
                mn->SetTolerance(1e-6);
                mn->SetMaxFunctionCalls(100000);
                mn->SetErrorDef(1.0);
                for(int k = 0; k < np; ++k) {
                    const auto uk = static_cast<size_t>(k);
                    const double step = std::max(std::fabs(q0[uk]) * 0.05, 0.1);
                    if(std::isinf(hi[uk])) {
                        mn->SetLowerLimitedVariable(static_cast<unsigned int>(k), "p" + std::to_string(k), q0[uk], step, lo[uk]);
                    } else {
                        mn->SetLimitedVariable(static_cast<unsigned int>(k), "p" + std::to_string(k), q0[uk], step, lo[uk], hi[uk]);
                    }
                }
                mn->Minimize();
                mn->Minimize();
                const double c = mn->MinValue();
                if(c < best_c) {
                    best_c = c;
                    best.assign(mn->X(), mn->X() + np);
                }
            }
            if(best.empty()) {
                return res;
            }
            // J^T J of the deviance residuals
            TMatrixDSym JTJ(np);
            std::vector<double> g;
            std::vector<double> mvec(xm.size());
            for(size_t i = 0; i < xm.size(); ++i) {
                const double m = mod.value(xm[i], best.data());
                mvec[i] = m;
                mod.grad(xm[i], best.data(), g);
                const double dd = (m > 1e-12) ? ddev(m, ym[i]) : 0.;
                for(int a = 0; a < np; ++a) {
                    for(int b = 0; b <= a; ++b) {
                        JTJ(a, b) += dd * g[static_cast<size_t>(a)] * dd * g[static_cast<size_t>(b)];
                    }
                }
            }
            for(int a = 0; a < np; ++a) {
                for(int b = 0; b < a; ++b) {
                    JTJ(b, a) = JTJ(a, b);
                }
            }
            // pseudo-inverse (numpy.linalg.pinv, rcond 1e-15)
            TMatrixDSymEigen eig(JTJ);
            const auto& ev = eig.GetEigenValues();
            const auto& V = eig.GetEigenVectors();
            double evmax = 0;
            for(int k = 0; k < np; ++k) {
                evmax = std::max(evmax, std::fabs(ev[k]));
            }
            std::vector<std::vector<double>> cov(static_cast<size_t>(np), std::vector<double>(static_cast<size_t>(np), 0.));
            for(int k = 0; k < np; ++k) {
                if(std::fabs(ev[k]) <= 1e-15 * evmax) {
                    continue;
                }
                for(int a = 0; a < np; ++a) {
                    for(int b = 0; b < np; ++b) {
                        cov[static_cast<size_t>(a)][static_cast<size_t>(b)] += V(a, k) * V(b, k) / ev[k];
                    }
                }
            }
            // core = the narrowest Gaussian
            std::vector<double> q = best;
            if(ntail > 0) {
                int kmin = 0;
                double wmin = q[2];
                for(int i = 0; i < ntail; ++i) {
                    if(q[static_cast<size_t>(3 + 2 * i)] < wmin) {
                        wmin = q[static_cast<size_t>(3 + 2 * i)];
                        kmin = i + 1;
                    }
                }
                if(kmin != 0) {
                    std::vector<int> perm(static_cast<size_t>(np));
                    std::iota(perm.begin(), perm.end(), 0);
                    const int ia = 3 + 2 * (kmin - 1), ih = 4 + 2 * (kmin - 1);
                    std::swap(perm[0], perm[static_cast<size_t>(ih)]);
                    std::swap(perm[2], perm[static_cast<size_t>(ia)]);
                    std::vector<double> q2(static_cast<size_t>(np));
                    auto cov2 = cov;
                    for(int a = 0; a < np; ++a) {
                        q2[static_cast<size_t>(a)] = q[static_cast<size_t>(perm[static_cast<size_t>(a)])];
                        for(int b = 0; b < np; ++b) {
                            cov2[static_cast<size_t>(a)][static_cast<size_t>(b)] =
                                cov[static_cast<size_t>(perm[static_cast<size_t>(a)])][static_cast<size_t>(perm[static_cast<size_t>(b)])];
                        }
                    }
                    q = q2;
                    cov = cov2;
                }
            }
            // two tails: the narrower one first (s_tail), the wider second (s_tail2)
            if(ntail == 2 && q[5] < q[3]) {
                std::vector<int> perm(static_cast<size_t>(np));
                std::iota(perm.begin(), perm.end(), 0);
                std::swap(perm[3], perm[5]);
                std::swap(perm[4], perm[6]);
                std::vector<double> q2(static_cast<size_t>(np));
                auto cov2 = cov;
                for(int a = 0; a < np; ++a) {
                    q2[static_cast<size_t>(a)] = q[static_cast<size_t>(perm[static_cast<size_t>(a)])];
                    for(int b = 0; b < np; ++b) {
                        cov2[static_cast<size_t>(a)][static_cast<size_t>(b)] =
                            cov[static_cast<size_t>(perm[static_cast<size_t>(a)])][static_cast<size_t>(perm[static_cast<size_t>(b)])];
                    }
                }
                q = q2;
                cov = cov2;
            }
            std::vector<double> mfin(xm.size());
            for(size_t i = 0; i < xm.size(); ++i) {
                mfin[i] = mod.value(xm[i], q.data());
            }
            gof(ym, mfin, np, res.chi2, res.ndf, res.pval);
            res.chi2_bc = best_c;
            if(scale_errors && res.ndf > 0) {
                const double sc = std::max(1., res.chi2 / res.ndf);
                for(auto& row : cov) {
                    for(auto& v : row) v *= sc;
                }
            }
            res.q = q;
            res.cov = cov;
            res.e.resize(static_cast<size_t>(np));
            for(int k = 0; k < np; ++k) {
                res.e[static_cast<size_t>(k)] = std::sqrt(std::max(cov[static_cast<size_t>(k)][static_cast<size_t>(k)], 0.));
            }
            res.mu = q[1];
            res.s_core = q[2];
            res.ds_core = res.e[2];
            res.A_core = q[0];
            res.w = wfree ? q[static_cast<size_t>(np - 1)] : w;
            res.dw = wfree ? res.e[static_cast<size_t>(np - 1)] : 0.;
            if(ntail > 0) {
                res.s_tail = q[3];
                res.ds_tail = res.e[3];
                double At = 0;
                for(int i = 0; i < ntail; ++i) At += q[static_cast<size_t>(4 + 2 * i)];
                res.A_tail = At;
                const double Ac = q[0];
                res.f = At / (Ac + At);
                std::vector<double> gr(static_cast<size_t>(np), 0.);
                gr[0] = -At / ((Ac + At) * (Ac + At));
                for(int i = 0; i < ntail; ++i) gr[static_cast<size_t>(4 + 2 * i)] = Ac / ((Ac + At) * (Ac + At));
                double v = 0;
                for(int a = 0; a < np; ++a) {
                    for(int b = 0; b < np; ++b) {
                        v += gr[static_cast<size_t>(a)] * cov[static_cast<size_t>(a)][static_cast<size_t>(b)] * gr[static_cast<size_t>(b)];
                    }
                }
                res.df = std::sqrt(std::max(v, 0.));
            }
            res.ok = true;
            return res;
        }
        // ---- B + box (x) Gauss, chi2 with sqrt(max(N, 1)) on 1 um bins starting at mu - R (dut_s_vs_inpixel.boxfit) ----
        struct BoxChi2Result {
            bool ok{false};
            double B{0}, A{0}, mu{0}, s{0}, ds{0}, w{0}, dw{0}, chi2{0}, n{0};
            int ndf{0};
        };
        /**
         * @param r unbinned residuals [um]
         * @param wfix box width; <= 0: free (start 34 um)
         * 3 iterations: R = w/2 + 4 s around mu0 (median of r, then the fitted mu), bins numpy.arange(mu0 - R, mu0 + R +
         * 1e-9, 1) (numpy.histogram: last bin closed), start (min, max, mu0, s[, w]); errors from (J^T J)^-1.
         */
        inline BoxChi2Result boxChi2Fit(std::vector<double> r, double wfix) {
            BoxChi2Result res;
            res.n = static_cast<double>(r.size());
            if(r.size() < 50) {
                return res;
            }
            std::sort(r.begin(), r.end());
            const size_t nr = r.size();
            double mu0 = (nr % 2 == 1) ? r[nr / 2] : 0.5 * (r[nr / 2 - 1] + r[nr / 2]);
            const bool wfree = !(wfix > 0);
            double s = 7.0, w = wfree ? 34.0 : wfix;
            const int np = wfree ? 5 : 4;
            std::vector<double> c, h, err, p(5, 0.);
            auto model = [&](double x, const double* q) {
                const double ww = wfree ? q[4] : wfix;
                return q[0] + q[1] * box(x, q[2], q[3], ww);
            };
            for(int it = 0; it < 3; ++it) {
                const double R = w / 2. + 4. * s;
                const double start = mu0 - R, stop = mu0 + R + 1e-9;
                const auto ne = static_cast<size_t>(std::ceil((stop - start) / 1.0));
                std::vector<double> edges(ne);
                for(size_t k = 0; k < ne; ++k) edges[k] = start + static_cast<double>(k) * 1.0;
                if(edges.size() < 2) return res;
                h.assign(edges.size() - 1, 0.);
                for(double x : r) {
                    if(x < edges.front() || x > edges.back()) continue;
                    auto k = static_cast<size_t>(std::upper_bound(edges.begin(), edges.end(), x) - edges.begin());
                    k = (k == edges.size()) ? edges.size() - 2 : k - 1;
                    h[k] += 1.;
                }
                c.resize(h.size());
                err.resize(h.size());
                for(size_t k = 0; k < h.size(); ++k) {
                    c[k] = 0.5 * (edges[k] + edges[k + 1]);
                    err[k] = std::sqrt(std::max(h[k], 1.));
                }
                const double hmin = *std::min_element(h.begin(), h.end()), hmax = *std::max_element(h.begin(), h.end());
                std::vector<double> q0 = {hmin, hmax, mu0, s, w};
                auto chi2f = [&](const double* q) {
                    double v = 0;
                    for(size_t k = 0; k < h.size(); ++k) {
                        const double d = (h[k] - model(c[k], q)) / err[k];
                        v += d * d;
                    }
                    return v;
                };
                ROOT::Math::Functor fcn(chi2f, static_cast<unsigned int>(np));
                std::unique_ptr<ROOT::Math::Minimizer> mn(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
                mn->SetFunction(fcn);
                mn->SetPrintLevel(-1);
                mn->SetStrategy(2);
                mn->SetTolerance(1e-8);
                mn->SetMaxFunctionCalls(200000);
                for(int k = 0; k < np; ++k) {
                    const auto uk = static_cast<size_t>(k);
                    mn->SetVariable(static_cast<unsigned int>(k), "p" + std::to_string(k), q0[uk], std::max(std::fabs(q0[uk]) * 0.05, 0.1));
                }
                mn->Minimize();
                mn->Minimize();
                for(int k = 0; k < np; ++k) p[static_cast<size_t>(k)] = mn->X()[k];
                if(!wfree) p[4] = wfix;
                mu0 = p[2];
                s = std::fabs(p[3]);
                w = p[4];
            }
            // (J^T J)^-1 of the weighted residuals (h - f)/err (curve_fit, absolute_sigma)
            TMatrixDSym JTJ(np);
            for(size_t k = 0; k < h.size(); ++k) {
                const double ww = p[4];
                double dmu = 0, dsg = 0;
                dbox(c[k], p[2], p[3], ww, dmu, dsg);
                const double cc = std::sqrt(2.) * p[3];
                const double a = (c[k] - p[2] + ww / 2.) / cc, b = (c[k] - p[2] - ww / 2.) / cc;
                std::vector<double> g = {1., box(c[k], p[2], p[3], ww), p[1] * dmu, p[1] * dsg,
                                         p[1] * (std::exp(-a * a) + std::exp(-b * b)) / (2. * cc * std::sqrt(M_PI))};
                for(int i = 0; i < np; ++i) {
                    for(int j = 0; j < np; ++j) {
                        JTJ(i, j) += g[static_cast<size_t>(i)] * g[static_cast<size_t>(j)] / (err[k] * err[k]);
                    }
                }
            }
            double det = 0;
            JTJ.Invert(&det);
            res.B = p[0];
            res.A = p[1];
            res.mu = p[2];
            res.s = std::fabs(p[3]);
            res.ds = std::sqrt(std::max(JTJ(3, 3), 0.));
            res.w = p[4];
            res.dw = wfree ? std::sqrt(std::max(JTJ(4, 4), 0.)) : 0.;
            double chi2 = 0;
            for(size_t k = 0; k < h.size(); ++k) {
                const double d = (h[k] - model(c[k], p.data())) / err[k];
                chi2 += d * d;
            }
            res.chi2 = chi2;
            res.ndf = static_cast<int>(h.size()) - np;
            res.ok = det != 0;
            return res;
        }
    } // namespace coretail
} // namespace corryvreckan

#endif
