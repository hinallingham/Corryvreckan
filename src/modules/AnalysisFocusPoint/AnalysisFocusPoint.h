#ifndef ANALYSISFOCUSPOINT_H
#define ANALYSISFOCUSPOINT_H 1

#include <array>
#include <vector>
#include <TDirectory.h>
#include <TF1.h>
#include <TGraph.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TMultiGraph.h>
#include <TProfile.h>
#include "core/module/Module.hpp"
#include "objects/Track.hpp"

namespace corryvreckan {

    class AnalysisFocusPoint : public Module {
    public:
        AnalysisFocusPoint(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors);

        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        double chi2ndof_cut_;
        double angle_range_;
        double position_range_;
        double z_focus_x_;
        double z_focus_y_;
        double x_focus_;
        double y_focus_;
        double z_min_;
        double z_max_;
        int    z_steps_;
        double focus_exclusion_mm_;
        double sigma_max_mm_;
        double intercept_z_;
        std::vector<double> z_profile_list_;

        // 位相空間相関: x₀ vs tx, y₀ vs ty
        TH2F*     hX0vsTx_{nullptr};
        TH2F*     hY0vsTy_{nullptr};
        TProfile* pX0vsTx_{nullptr};
        TProfile* pY0vsTy_{nullptr};

        // 1D 周辺分布
        TH1F* hX0_{nullptr};
        TH1F* hY0_{nullptr};
        TH1F* hTx_{nullptr};
        TH1F* hTy_{nullptr};

        // 2D角度分布
        TH2F* hTxvsTy_{nullptr};

        // z依存グラフ
        TGraph* gFluxVsZ_{nullptr};
        TGraph* gSigmaXvsZ_{nullptr};
        TGraph* gSigmaYvsZ_{nullptr};
        TGraph* gSigmaRvsZ_{nullptr};

        // トラック線プロット
        int n_display_tracks_;
        int max_tracks_;
        std::vector<std::array<double, 4>> tracks_; // {x0, y0, tx, ty}
        TMultiGraph* mgTrackLinesX_{nullptr};
        TMultiGraph* mgTrackLinesY_{nullptr};
    };

} // namespace corryvreckan
#endif
