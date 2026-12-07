/**
 * @file
 * @brief Definition of module FilterBeamComponent
 *
 * @copyright Copyright (c) 2017-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef FILTERBEAMCOMPONENT_H
#define FILTERBEAMCOMPONENT_H

#include <TH1D.h>
#include <TH2D.h>
#include <array>
#include <string>
#include <vector>

#include "core/module/Module.hpp"
#include "objects/Track.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     * @brief Keep only the tracks of one beam component, selected in the (x0, theta_x) plane
     *
     * The beam can consist of several components that differ in the correlation between the track position x0 (at the
     * reference plane) and the track angle theta_x: a "diagonal" band (theta_x = a + b x0) and one or more "horizontal"
     * bands (theta_x = A + B x0, B small). This module removes all tracks that do not belong to the requested component
     * from the clipboard, so that all following modules (DUTAssociation, AnalysisDUT, AnalysisEfficiency, ...) only see
     * the tracks of that component. With component = "all" no track is removed (histograms only).
     */
    class FilterBeamComponent : public Module {

    public:
        FilterBeamComponent(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors);

        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        enum class Component { ALL, DIAGONAL, BAND };

        // theta_x of a line at position x0 (internal units: rad, mm)
        static double line(const std::array<double, 2>& l, double x0) { return l[0] + l[1] * x0; }
        bool is_diagonal(double x0, double thx) const;
        bool is_band(double x0, double thx, size_t index) const;

        std::shared_ptr<Detector> reference_;
        Component component_{Component::ALL};
        std::string component_name_;

        std::array<double, 2> diagonal_line_{};    // a [rad], b [rad/mm]
        double diagonal_width_{};                  // W [rad]
        double mid_offset_{};                      // M [rad]
        bool use_mid_offset_{false};               //
        std::vector<std::array<double, 3>> bands_; // A [rad], B [rad/mm], H [rad]
        std::vector<double> band_side_;            // +1: the diagonal band is above this band (at the reference plane)
        double band_veto_{};                       // V [rad]
        size_t band_index_{0};

        long unsigned n_in_{0};
        long unsigned n_kept_{0};
        long unsigned n_events_{0};

        TH1D* hTracks_{};
        TH2D* hThxVsX0_all_{};
        TH2D* hThxVsX0_kept_{};
        TH2D* hThyVsY0_all_{};
        TH2D* hThyVsY0_kept_{};
        TH1D* hThx_all_{};
        TH1D* hThx_kept_{};
        TH1D* hDistDiagonal_all_{};
    };
} // namespace corryvreckan

#endif // FILTERBEAMCOMPONENT_H
