/**
 * @file
 * @brief Definition of module AnalysisClusterSizeQuadrant
 *
 * @copyright Copyright (c) 2018-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef CORRYVRECKAN_ANALYSIS_CLUSTER_SIZE_QUADRANT_H
#define CORRYVRECKAN_ANALYSIS_CLUSTER_SIZE_QUADRANT_H

#include <TH3F.h>
#include <THnSparse.h>

#include "core/module/Module.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     * @brief Measures the cluster-size distribution as a function of in-pixel track position
     * (like AnalysisDUT's clusterSizeDistvsxmym), then boosts per-bin statistics by folding the
     * in-pixel unit cell into 4 quadrants related by 90-degree rotation (C4 symmetry) around the
     * pixel centre, rather than AnalysisDUT's 8-fold D4 folding (which also assumes the diagonal
     * mirror symmetry). See foldClusterSizeDistByQuadrant() for why this weaker assumption can be
     * preferable.
     */
    class AnalysisClusterSizeQuadrant : public Module {

    public:
        // Constructors and destructors
        AnalysisClusterSizeQuadrant(Configuration& config, std::shared_ptr<Detector> detector);

        // Functions
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        /**
         * @brief Check the basic track-DUT acceptance cuts (intercept inside the sensor, inside the
         * ROI, not through/near a masked pixel) shared by every track considered here.
         */
        bool acceptTrackDUT(const std::shared_ptr<Track>& track);

        /**
         * @brief Fold clusterSizeDistvsxmym into clusterSizeDistvsxmymFolded using only the pure
         * 90-degree-rotation subgroup of the square's symmetry group (C4: identity + 3 rotations),
         * i.e. cutting the in-pixel cell into 4 quadrants with a "+"-shaped cut (the two axis
         * midlines) rather than AnalysisDUT's 8-way "*"-shaped cut (midlines + both diagonals).
         *
         * Unlike the D4 folding used by AnalysisDUT, this does not assume mirror symmetry across the
         * diagonals -- appropriate when the pixel's charge-sharing behaviour might genuinely differ
         * between the column and row directions (e.g. an asymmetric implant layout) but should still
         * be invariant under a 90-degree rotation of a square pixel. Trades a smaller statistics gain
         * (up to 4x instead of up to 8x per bin) for that weaker, safer assumption.
         *
         * Still requires a square pixel pitch for the same reason as the D4 case: rotating a
         * rectangular pixel by 90 degrees does not map it onto itself.
         */
        void foldClusterSizeDistByQuadrant();

        /**
         * @brief Fold clusterShapeDistvsxmym into clusterShapeDistvsxmymFolded using the same C4
         * (90-degree-rotation) subgroup as foldClusterSizeDistByQuadrant().
         *
         * Unlike cluster size, columnWidth/rowWidth are not rotation-invariant: a 90-degree turn of
         * the sensor swaps the column and row directions, so a cluster spanning 3 columns and 1 row
         * becomes, in the rotated frame, one spanning 1 column and 3 rows. The 90-/270-degree orbit
         * images are therefore folded with columnWidth and rowWidth swapped, while the identity and
         * 180-degree images keep them as-is. Getting this swap wrong would silently mix column-width
         * statistics into the row-width distribution (and vice versa), defeating the point of keeping
         * them separate.
         */
        void foldClusterShapeDistByQuadrant();

        /**
         * @brief Check that this detector's pixel pitch is square, warning and returning false
         * otherwise. Shared by both fold*ByQuadrant() methods, since a 90-degree rotation only maps a
         * pixel onto itself (and thus makes C4 folding physically meaningful) when it is square.
         */
        bool checkSquarePixel(const char* histogramName) const;

        std::shared_ptr<Detector> m_detector;

        // Configuration
        double chi2_ndof_cut_;
        bool disable_chi2_cut_;
        double spatial_cut_sensoredge_;
        bool ignore_neighbors_masked_;
        bool use_closest_cluster_;
        double time_cut_frameedge_;
        int inpixel_clustersize_bins_;
        bool store_cluster_shape_;

        // Full cluster-size distribution per in-pixel bin (X: in-pixel x, Y: in-pixel y, Z: cluster size).
        TH3F* clusterSizeDistvsxmym_;
        // Same binning, but every bin's cluster-size distribution has been summed over its 4-fold
        // (quadrant) symmetry orbit -- the main product of this module.
        TH3F* clusterSizeDistvsxmymFolded_;

        // Joint distribution of (columnWidth, rowWidth) per in-pixel bin (axes: in-pixel x, in-pixel
        // y, columnWidth, rowWidth), i.e. the "shape" counterpart of clusterSizeDistvsxmym_. A
        // THnSparseF rather than a dense histogram because the vast majority of (x, y, columnWidth,
        // rowWidth) combinations are never populated -- most clusters have a small, near-constant
        // columnWidth/rowWidth regardless of in-pixel position. Only filled if store_cluster_shape_.
        THnSparseF* clusterShapeDistvsxmym_;
        // Same axes, folded over the C4 symmetry orbit as described in foldClusterShapeDistByQuadrant().
        THnSparseF* clusterShapeDistvsxmymFolded_;
    };
} // namespace corryvreckan
#endif // CORRYVRECKAN_ANALYSIS_CLUSTER_SIZE_QUADRANT_H
