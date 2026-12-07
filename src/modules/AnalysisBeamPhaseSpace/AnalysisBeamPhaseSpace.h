/**
 * @file
 * @brief Definition of module AnalysisBeamPhaseSpace
 *
 * @copyright Copyright (c) 2018-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef AnalysisBeamPhaseSpace_H
#define AnalysisBeamPhaseSpace_H 1

#include <TH1F.h>
#include <TH2F.h>
#include <TProfile.h>
#include <string>

#include "core/module/Module.hpp"
#include "objects/Cluster.hpp"
#include "objects/Track.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     * @brief Measures the beam phase space H(x_mid, thetax) and H(y_mid, thetay) at the midpoint
     * between two outer (non-DUT) reference planes, without self-correlation bias.
     *
     * Position is evaluated at the geometric midpoint of the two reference planes (f = 1/2),
     * while the angle is formed from their global positions. Because both reference planes have
     * identical spatial resolution, the noise-induced covariance between the midpoint position and
     * the angle cancels exactly, unlike a naive x_up-vs-theta measurement.
     */
    class AnalysisBeamPhaseSpace : public Module {

    public:
        // Constructors and destructors
        AnalysisBeamPhaseSpace(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors);

        // Functions
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        bool inMatrix(const std::shared_ptr<Detector>& detector, const Cluster* cluster) const;
        void fillCommon(double x_up, double y_up, double z_up, double x_dn, double y_dn, double z_dn);

        // Configuration
        std::string reference_up_name_;
        std::string reference_down_name_;
        bool use_tracks_;
        bool require_single_cluster_;
        bool require_within_matrix_;
        double pos_range_mm_;
        int pos_bins_;
        double angle_range_mrad_;
        int angle_bins_;

        // Detectors and geometry
        std::shared_ptr<Detector> reference_up_;
        std::shared_ptr<Detector> reference_down_;
        double z_up_{0};
        double z_down_{0};
        double z_mid_{0};
        double d_{0};

        // --- (1) Payload: phase space to be sampled downstream via GetRandom2() ---
        TH2F* hPhaseSpaceX_;
        TH2F* hPhaseSpaceY_;

        // --- (2) Validation: naive (self-correlated) vs. midpoint (corrected) ---
        TH2F* hNaiveX_;
        TH2F* hNaiveY_;
        TProfile* hProfNaiveX_;
        TProfile* hProfNaiveY_;
        TProfile* hProfCorrX_;
        TProfile* hProfCorrY_;

        // --- (3) 1D projections / diagnostics ---
        TH1F* hXmid_;
        TH1F* hYmid_;
        TH1F* hThetaX_;
        TH1F* hThetaY_;
        TH2F* hBeamSpotUp_;
        TH2F* hBeamSpotDown_;
        TH2F* hThetaXvsThetaY_;
        TH1F* hMultUp_;
        TH1F* hMultDown_;
    };
} // namespace corryvreckan
#endif // AnalysisBeamPhaseSpace_H
