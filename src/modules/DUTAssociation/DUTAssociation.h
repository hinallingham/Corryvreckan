/**
 * @file
 * @brief Definition of module DUTAssociation
 *
 * @copyright Copyright (c) 2018-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef DUTAssociation_H
#define DUTAssociation_H 1

#include <TCanvas.h>
#include <TH1F.h>
#include <TH2F.h>
#include <iostream>
#include <map>
#include <vector>
#include <utility>
#include "core/module/Module.hpp"
#include "objects/Cluster.hpp"
#include "objects/Pixel.hpp"
#include "objects/Track.hpp"

class TDirectory;

namespace corryvreckan {
    /** @ingroup Modules
     */
    class DUTAssociation : public Module {

    public:
        // Constructors and destructors
        DUTAssociation(Configuration& config, std::shared_ptr<Detector> detector);
        ~DUTAssociation() = default;

        // Functions
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        std::shared_ptr<Detector> m_detector;
        double time_cut_;
        double time_cut_mean_{};
        double charge_cut_;
        ROOT::Math::XYVector spatial_cut_;
        bool elliptic_cut_;
        bool use_cluster_centre_;

        std::vector<std::vector<double>> bitnoise_matrix_;

        TH1F* hCutHisto;

        int num_cluster = 0;
        int assoc_cluster_counter = 0;
        int track_w_assoc_cls = 0;
        int total_tracks_ = 0;
        TH1F* hNoAssocCls;
        TH1D* hDistX;
        TH1D* hDistY;
        TH1D* hDistX_1px;
        TH1D* hDistY_1px;
        TH1D* hDistX_2px;
        TH1D* hDistY_2px;
        TH1D* hDistX_3px;
        TH1D* hDistY_3px;
        TH2D* hDist2D;
        TH2D* hDist2D_fine;
        // Hit maps (in pixel column/row) of clusters and pixels associated to a track.
        TH2D* hClusterHitMap;
        TH2D* hPixelHitMap;
        // Same quantity as hDist2D, but only one entry per track: the closest associated cluster
        // (mirrors the "use_closest_cluster" selection used downstream in AnalysisDUT).
        TH2D* hDist2D_closest;
        // Same quantity as hDist2D_fine, but only filled for events where the DUT has 2 or more clusters.
        TH2D* hDist2D_fine_multiCluster;
        TH2D* hDist2D_fine_singleCluster;
        // Plots in polar coordinates
        TH1D* hDistR{};
        TH1D* hDistPhi{};
        TH1D* hAssocDistR{};
        TH1D* hAssocDistPhi{};

        // TEMPORARY investigation-only histograms for the satellite structure seen in hDist_trackCluster_2D_fine
        // (islands around dy~-0.29mm and dx~+0.065/-0.105/+0.113/+-0.28mm on MALTA_1, run 122). Remove once root-caused.
        enum class DebugRegion { CENTRAL, DY_NEG300, DX_POS65, DX_NEG105, DX_POS113, DX_POS280, DX_NEG280, N_REGIONS };
        static constexpr const char* kDebugRegionNames[] = {
            "central", "dy_neg300", "dx_pos65", "dx_neg105", "dx_pos113", "dx_pos280", "dx_neg280"};
        std::vector<TH1D*> hDebugClusterSize_byRegion;
        std::vector<TH2D*> hDebugHitMap_byRegion;
        std::vector<TH1D*> hDebugTiming_byRegion;
        // TEMPORARY investigation-only: hit maps (column/row) of the OTHER detectors' clusters, for the same
        // track, at the moment this DUT's cluster falls into a given satellite-structure region above. Only
        // filled when the track actually has an associated cluster on that other detector.
        //
        // NOTE: per-detector modules (constructed via Module(config, detector)) only see their own detector in
        // m_detectors/get_detectors() -- the framework passes the full detector list only to modules constructed
        // with the vector overload. So the set of "other detectors" cannot be enumerated in initialize(); instead
        // it is discovered lazily in run() from track->getClusters(), which does carry clusters from every
        // detector on the track. Histograms are booked on first use. Keyed by detector name; each vector is
        // indexed the same way as hDebugHitMap_byRegion (by DebugRegion). Binning reuses this DUT's own
        // nPixels(), since the other planes in this telescope are the same chip type.
        TDirectory* debug_dir_ = nullptr;
        std::map<std::string, std::vector<TH2D*>> hDebugHitMap_byRegion_otherDet;
        // fine time within the 25ns bcid window (winid*3.125 + phase*0.39), recovered from
        // seed_pixel->raw() (bcid) and cluster->timestamp(). Used to test whether the satellite
        // population clusters near clock-domain boundaries (0 or 25ns), which would point to a
        // metastability/timing-margin issue in the readout electronics.
        std::vector<TH1D*> hDebugFineTime_byRegion;

        // TEMPORARY investigation-only: ghost-hit search. For events with >=2 pixels fired on this DUT
        // (raw Pixel objects, before clustering), fill Delta col/row for every unique pair of pixels in the
        // event. No track or residual information is used -- a real pixel and its "ghost" duplicate (if any)
        // are expected to be recorded in the same event, so a spike at a fixed offset in this distribution
        // would indicate a systematic duplication/ghosting pattern in the readout.
        TH2D* hPixelPairDeltaColRow;
        TH1D* hPixelPairDeltaCol;
        TH1D* hPixelPairDeltaRow;

        // TEMPORARY investigation-only: same debug_pixel_pair_distance directory, but keyed on the track-cluster
        // residual (dbg_dx/dbg_dy from the satellite-structure block above) instead of raw pixel pairs. Filled only
        // for candidates where both |dbg_dx| and |dbg_dy| exceed 0.08mm, converted to pixel (col/row) units.
        TH1D* hResidualDeltaCol;
        TH1D* hResidualDeltaRow;
    };
} // namespace corryvreckan
#endif // DUTAssociation_H
