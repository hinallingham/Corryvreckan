#include "AnalysisFocusPoint.h"

#include <cmath>

using namespace corryvreckan;

AnalysisFocusPoint::AnalysisFocusPoint(Configuration& config,
                                        std::vector<std::shared_ptr<Detector>> detectors)
    : Module(config, std::move(detectors)) {
    config_.setDefault<double>("chi2ndof_cut",       3.0);
    config_.setDefault<double>("angle_range",        0.01);
    config_.setDefault<double>("position_range",     10.0);
    config_.setDefault<double>("x_focus",            0.0);
    config_.setDefault<double>("y_focus",            0.0);
    config_.setDefault<double>("z_min",             -100.0);
    config_.setDefault<double>("z_max",              100.0);
    config_.setDefault<int>   ("z_steps",            200);
    config_.setDefault<double>("focus_exclusion_mm", 50.0);
    config_.setDefault<double>("sigma_max_mm",        0.0);
    config_.setDefault<int>   ("n_display_tracks",   200);
    config_.setDefault<int>   ("max_tracks",        5000);
    config_.setDefault<double>("intercept_z",         0.0);

    chi2ndof_cut_       = config_.get<double>("chi2ndof_cut");
    angle_range_        = config_.get<double>("angle_range");
    position_range_     = config_.get<double>("position_range");
    z_focus_x_          = config_.get<double>("z_focus_x");
    z_focus_y_          = config_.get<double>("z_focus_y");
    x_focus_            = config_.get<double>("x_focus");
    y_focus_            = config_.get<double>("y_focus");
    z_min_              = config_.get<double>("z_min");
    z_max_              = config_.get<double>("z_max");
    z_steps_            = config_.get<int>   ("z_steps");
    focus_exclusion_mm_ = config_.get<double>("focus_exclusion_mm");
    sigma_max_mm_       = config_.get<double>("sigma_max_mm");
    n_display_tracks_   = config_.get<int>   ("n_display_tracks");
    max_tracks_         = config_.get<int>   ("max_tracks");
    intercept_z_        = config_.get<double>("intercept_z");

    if(config_.has("z_profile_list"))
        z_profile_list_ = config_.getArray<double>("z_profile_list");
}

void AnalysisFocusPoint::initialize() {
    const double pos_range_auto = position_range_ + std::abs(intercept_z_) * angle_range_;
    LOG(INFO) << "intercept_z = " << intercept_z_ << " mm"
              << "  position_range (auto) = ±" << pos_range_auto << " mm";

    const std::string z_label = Form("z = %.0f mm", intercept_z_);

    hX0vsTx_ = new TH2F("hX0vsTx",
        ("Phase space X (" + z_label + ");t_{x} [rad];x(" + z_label + ") [mm];tracks").c_str(),
        200, -angle_range_,   angle_range_,
        200, -pos_range_auto, pos_range_auto);

    hY0vsTy_ = new TH2F("hY0vsTy",
        ("Phase space Y (" + z_label + ");t_{y} [rad];y(" + z_label + ") [mm];tracks").c_str(),
        200, -angle_range_,   angle_range_,
        200, -pos_range_auto, pos_range_auto);

    pX0vsTx_ = new TProfile("pX0vsTx",
        ("Profile X (" + z_label + ");t_{x} [rad];#LT x #GT [mm]").c_str(),
        200, -angle_range_, angle_range_);
    pX0vsTx_->SetMinimum(-pos_range_auto);
    pX0vsTx_->SetMaximum( pos_range_auto);

    pY0vsTy_ = new TProfile("pY0vsTy",
        ("Profile Y (" + z_label + ");t_{y} [rad];#LT y #GT [mm]").c_str(),
        200, -angle_range_, angle_range_);
    pY0vsTy_->SetMinimum(-pos_range_auto);
    pY0vsTy_->SetMaximum( pos_range_auto);

    hTxvsTy_ = new TH2F("hTxvsTy",
        "Angular distribution;t_{x} = dx/dz [rad];t_{y} = dy/dz [rad];tracks",
        200, -angle_range_, angle_range_,
        200, -angle_range_, angle_range_);

    hX0_ = new TH1F("hX0",
        ("Track x at " + z_label + ";x [mm];tracks").c_str(),
        200, -pos_range_auto, pos_range_auto);

    hY0_ = new TH1F("hY0",
        ("Track y at " + z_label + ";y [mm];tracks").c_str(),
        200, -pos_range_auto, pos_range_auto);

    hTx_ = new TH1F("hTx",
        "Track slope X;t_{x} = dx/dz [rad];tracks",
        200, -angle_range_, angle_range_);

    hTy_ = new TH1F("hTy",
        "Track slope Y;t_{y} = dy/dz [rad];tracks",
        200, -angle_range_, angle_range_);

    gFluxVsZ_   = new TGraph(); gFluxVsZ_  ->SetName("gFluxVsZ");
    gSigmaXvsZ_ = new TGraph(); gSigmaXvsZ_->SetName("gSigmaXvsZ");
    gSigmaYvsZ_ = new TGraph(); gSigmaYvsZ_->SetName("gSigmaYvsZ");
    gSigmaRvsZ_ = new TGraph(); gSigmaRvsZ_->SetName("gSigmaRvsZ");

    gFluxVsZ_  ->SetTitle("Beam flux vs z;z [mm];flux [tracks/mm^{2}]");
    gSigmaXvsZ_->SetTitle("Beam size #sigma_{x} vs z;z [mm];#sigma_{x} [mm]");
    gSigmaYvsZ_->SetTitle("Beam size #sigma_{y} vs z;z [mm];#sigma_{y} [mm]");
    gSigmaRvsZ_->SetTitle("Beam size #sigma_{r} vs z;z [mm];#sigma_{r} [mm]");

    gDirectory->Add(gFluxVsZ_);
    gDirectory->Add(gSigmaXvsZ_);
    gDirectory->Add(gSigmaYvsZ_);
    gDirectory->Add(gSigmaRvsZ_);

    mgTrackLinesX_ = new TMultiGraph("mgTrackLinesX", "Track lines in Z-X plane;z [mm];x [mm]");
    mgTrackLinesY_ = new TMultiGraph("mgTrackLinesY", "Track lines in Z-Y plane;z [mm];y [mm]");
    gDirectory->Add(mgTrackLinesX_);
    gDirectory->Add(mgTrackLinesY_);
}

StatusCode AnalysisFocusPoint::run(const std::shared_ptr<Clipboard>& clipboard) {
    auto tracks = clipboard->getData<Track>();
    if(tracks.empty()) return StatusCode::Success;

    for(auto& track : tracks) {
        if(track->getChi2ndof() > chi2ndof_cut_) continue;

        auto state = track->getIntercept(intercept_z_);
        double x0 = state.X();
        double y0 = state.Y();

        auto dir = track->getDirection(0.0);
        double tx = dir.X();
        double ty = dir.Y();

        hX0vsTx_->Fill(tx, x0);
        hY0vsTy_->Fill(ty, y0);
        pX0vsTx_->Fill(tx, x0);
        pY0vsTy_->Fill(ty, y0);
        hX0_->Fill(x0);
        hY0_->Fill(y0);
        hTx_->Fill(tx);
        hTy_->Fill(ty);
        hTxvsTy_->Fill(tx, ty);

        if(static_cast<int>(tracks_.size()) < max_tracks_)
            tracks_.push_back({x0, y0, tx, ty});
    }

    return StatusCode::Success;
}

void AnalysisFocusPoint::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    // ---- 位相空間線形フィット（手動値の検証用） ----
    {
        auto fitRange = [&](TH1F* h) -> std::pair<double, double> {
            double mean = h->GetMean(), rms = h->GetRMS();
            return { std::max(-angle_range_, mean - 3.0*rms),
                     std::min( angle_range_, mean + 3.0*rms) };
        };
        auto [xlo, xhi] = fitRange(hTx_);
        auto [ylo, yhi] = fitRange(hTy_);

        TF1 flinX("flinX", "[0]*x + [1]", xlo, xhi);
        flinX.SetLineColor(kRed); flinX.SetLineWidth(2);
        pX0vsTx_->Fit(&flinX, "QR");
        double z_fx_fit = intercept_z_ - flinX.GetParameter(0);
        double chi2x    = flinX.GetNDF() > 0 ? flinX.GetChisquare() / flinX.GetNDF() : -1;
        LOG(INFO) << "[phasespace] z_focus_x = " << z_fx_fit << " mm"
                  << "  (manual: " << z_focus_x_ << " mm)"
                  << "  chi2/ndf = " << chi2x;

        TF1 flinY("flinY", "[0]*x + [1]", ylo, yhi);
        flinY.SetLineColor(kRed); flinY.SetLineWidth(2);
        pY0vsTy_->Fit(&flinY, "QR");
        double z_fy_fit = intercept_z_ - flinY.GetParameter(0);
        double chi2y    = flinY.GetNDF() > 0 ? flinY.GetChisquare() / flinY.GetNDF() : -1;
        LOG(INFO) << "[phasespace] z_focus_y = " << z_fy_fit << " mm"
                  << "  (manual: " << z_focus_y_ << " mm)"
                  << "  chi2/ndf = " << chi2y;
    }

    LOG(INFO) << "[manual] z_focus_x = " << z_focus_x_ << " mm"
              << ", z_focus_y = " << z_focus_y_ << " mm";

    // ---- トラック線プロット ----
    if(!tracks_.empty()) {
        int    n_disp = std::min(n_display_tracks_, static_cast<int>(tracks_.size()));
        double step   = static_cast<double>(tracks_.size()) / n_disp;

        for(int i = 0; i < n_disp; ++i) {
            const auto& t = tracks_[static_cast<int>(i * step)];

            auto* gx = new TGraph(2);
            gx->SetPoint(0, z_min_, t[0] + t[2]*(z_min_ - intercept_z_));
            gx->SetPoint(1, z_max_, t[0] + t[2]*(z_max_ - intercept_z_));
            gx->SetLineColorAlpha(kAzure + 1, 0.25);
            mgTrackLinesX_->Add(gx, "L");

            auto* gy = new TGraph(2);
            gy->SetPoint(0, z_min_, t[1] + t[3]*(z_min_ - intercept_z_));
            gy->SetPoint(1, z_max_, t[1] + t[3]*(z_max_ - intercept_z_));
            gy->SetLineColorAlpha(kOrange + 7, 0.25);
            mgTrackLinesY_->Add(gy, "L");
        }

        auto addPlaneMarker = [&](TMultiGraph* mg, double z_det) {
            auto* gp = new TGraph(2);
            gp->SetPoint(0, z_det, -position_range_);
            gp->SetPoint(1, z_det,  position_range_);
            gp->SetLineColor(kGreen + 2);
            gp->SetLineWidth(2);
            gp->SetLineStyle(2);
            mg->Add(gp, "L");
        };
        for(const auto& det : get_detectors())
            addPlaneMarker(mgTrackLinesX_, det->displacement().z()),
            addPlaneMarker(mgTrackLinesY_, det->displacement().z());

        auto addFocusMarker = [&](TMultiGraph* mg, double z_focus) {
            auto* gf = new TGraph(1);
            gf->SetPoint(0, z_focus, 0.0);
            gf->SetMarkerStyle(kFullStar);
            gf->SetMarkerSize(2.5);
            gf->SetMarkerColor(kRed);
            mg->Add(gf, "P");
        };
        addFocusMarker(mgTrackLinesX_, z_focus_x_);
        addFocusMarker(mgTrackLinesY_, z_focus_y_);
    }

    // ---- フラックス・ビームサイズ計算 ----
    double sigma_tx = hTx_->GetRMS();
    double sigma_ty = hTy_->GetRMS();
    double N_total  = static_cast<double>(hTxvsTy_->GetEntries());
    if(sigma_tx <= 0.0 || sigma_ty <= 0.0 || N_total <= 0.0) return;

    const double dz = (z_max_ - z_min_) / z_steps_;
    for(int i = 0; i <= z_steps_; ++i) {
        double z     = z_min_ + i * dz;
        double dz_fx = z - z_focus_x_;
        double dz_fy = z - z_focus_y_;
        if(std::abs(dz_fx) < focus_exclusion_mm_ || std::abs(dz_fy) < focus_exclusion_mm_) continue;

        double sigma_x = sigma_tx * std::abs(dz_fx);
        double sigma_y = sigma_ty * std::abs(dz_fy);
        double sigma_r = std::sqrt(sigma_x*sigma_x + sigma_y*sigma_y);
        if(sigma_max_mm_ > 0.0 && sigma_r > sigma_max_mm_) continue;

        double flux = N_total / (2.0 * M_PI * sigma_x * sigma_y);
        gFluxVsZ_  ->SetPoint(gFluxVsZ_  ->GetN(), z, flux);
        gSigmaXvsZ_->SetPoint(gSigmaXvsZ_->GetN(), z, sigma_x);
        gSigmaYvsZ_->SetPoint(gSigmaYvsZ_->GetN(), z, sigma_y);
        gSigmaRvsZ_->SetPoint(gSigmaRvsZ_->GetN(), z, sigma_r);
    }

    // ---- z_profile_list でのビームプロファイル ----
    if(!tracks_.empty() && !z_profile_list_.empty()) {
        LOG(INFO) << "Creating beam profiles at " << z_profile_list_.size() << " z positions";
        for(double z_prof : z_profile_list_) {
            std::vector<double> xz, yz;
            xz.reserve(tracks_.size());
            yz.reserve(tracks_.size());
            for(const auto& t : tracks_) {
                xz.push_back(t[0] + t[2]*(z_prof - intercept_z_));
                yz.push_back(t[1] + t[3]*(z_prof - intercept_z_));
            }

            double xm = 0, ym = 0;
            for(size_t i = 0; i < xz.size(); ++i) { xm += xz[i]; ym += yz[i]; }
            xm /= xz.size(); ym /= yz.size();
            double xrms = 0, yrms = 0;
            for(size_t i = 0; i < xz.size(); ++i) {
                xrms += (xz[i]-xm)*(xz[i]-xm);
                yrms += (yz[i]-ym)*(yz[i]-ym);
            }
            xrms = std::sqrt(xrms / xz.size());
            yrms = std::sqrt(yrms / yz.size());
            double rx = std::max(position_range_, 3.5*xrms);
            double ry = std::max(position_range_, 3.5*yrms);

            std::string hname = Form("hXYprofile_z%+.0f", z_prof);
            auto* h = new TH2F(hname.c_str(),
                Form("Beam profile at z = %.1f mm;x [mm];y [mm];tracks", z_prof),
                100, xm-rx, xm+rx, 100, ym-ry, ym+ry);
            h->SetDirectory(gDirectory);
            for(size_t i = 0; i < xz.size(); ++i) h->Fill(xz[i], yz[i]);

            LOG(INFO) << "  z = " << z_prof << " mm:"
                      << "  x = " << xm << " ± " << xrms << " mm"
                      << "  y = " << ym << " ± " << yrms << " mm";
        }
    }
}
