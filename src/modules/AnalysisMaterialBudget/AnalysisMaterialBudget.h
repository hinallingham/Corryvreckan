/**
 * @file
 * @brief Definition of module AnalysisMaterialBudget
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include <TCanvas.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TH3F.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TTree.h>
#include <iostream>
#include "core/module/Module.hpp"
#include "objects/Cluster.hpp"
#include "objects/Pixel.hpp"
#include "objects/Track.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     */
    class AnalysisMaterialBudget : public Module {

    public:
        // Constructor
        AnalysisMaterialBudget(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors);

        // Module functions
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        int m_eventNumber;

        ROOT::Math::XYVector cell_size_;
        ROOT::Math::XYVector image_size_;

        double angle_cut_;
        double quantile_cut_;
        int min_cell_content_;
        bool update_;

        // optional per-multiplet output (output_kink_tree = true): position at the scatterer and kink,
        // for combining several runs offline (e.g. a sample imaged at several positions)
        bool output_kink_tree_;
        TTree* kink_tree_{nullptr};
        float tree_x_{}, tree_y_{}, tree_kink_x_{}, tree_kink_y_{};
        int tree_event_{};

        int n_cells_x, n_cells_y;

        TH1F* entriesPerCell;

        TH1F* trackKinkX;
        TH1F* trackKinkY;
        TProfile* kinkVsX;
        TProfile* kinkVsY;
        TProfile2D* MBIpreview;
        TH2F* MBI;
        TProfile2D* MBIpreviewSqrt;
        TH2F* MBISqrt;
        TH2F* meanAngles;

        std::map<std::pair<int, int>, std::multiset<double>> m_all_kinks;
        std::map<std::pair<int, int>, double> m_all_sum;

        /**
         * @brief Method re-calculating the average absolute deviation from 0 for the scattering distribution of a given
         * image cell
         * @param cell_x Cell ID in x
         * @param cell_y Cell ID in y
         */
        double get_aad(int cell_x, int cell_y);
    };

} // namespace corryvreckan
