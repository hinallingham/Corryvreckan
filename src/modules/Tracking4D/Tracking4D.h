/**
 * @file
 * @brief Definition of module Tracking4D
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef TRACKING4D_H
#define TRACKING4D_H 1

#include <TCanvas.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TProfile2D.h>
#include <iostream>
#include "core/module/Module.hpp"
#include "objects/Cluster.hpp"
#include "objects/Pixel.hpp"
#include "objects/Track.hpp"

namespace corryvreckan {
    /** @ingroup Modules
     */
    class Tracking4D : public Module {

    public:
        // Constructors and destructors
        Tracking4D(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors);
        ~Tracking4D() {}

        // Functions
        void initialize() override;
        StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
        void finalize(const std::shared_ptr<ReadonlyClipboard>& clipboard) override;

    private:
        // Histograms
        TH1F* trackChi2;
        TH1F* clustersPerTrack;
        TH1F* trackChi2ndof;
        TH1F* trackTime;
        TH1F* trackTimeTrigger;
        TH1F* trackTime_v_timer_signal;
        TH2F* trackTimeTriggerChi2;
        TH1F* tracksPerEvent;
        TH1F* trackAngleX;
        TH1F* trackAngleY;
        // Coarser-binned copies of trackAngleX/Y (see angle_rebin_factor), built by cloning +
        // Rebin()-ing the fine histograms in finalize() -- averages out the ~pixel_pitch/baseline
        // quantization comb visible in the fine binning (e.g. 1-pixel clusters give deterministic,
        // discretized hit positions) without discarding the original fine histograms.
        TH1F* trackAngleX_rebinned;
        TH1F* trackAngleY_rebinned;
        TH1F* tracksVsTime;
        std::map<std::string, TH1F*> residualsX_local;
        std::map<std::string, TH1F*> residualsXwidth1_local;
        std::map<std::string, TH1F*> residualsXwidth2_local;
        std::map<std::string, TH1F*> residualsXwidth3_local;
        std::map<std::string, TH1F*> pullY_local;
        std::map<std::string, TH1F*> residualsY_local;
        std::map<std::string, TH1F*> residualsYwidth1_local;
        std::map<std::string, TH1F*> residualsYwidth2_local;
        std::map<std::string, TH1F*> residualsYwidth3_local;
        std::map<std::string, TH1F*> pullX_local;

        std::map<std::string, TH1F*> residualsX_global;
        std::map<std::string, TH1F*> local_resolution_x_;
        std::map<std::string, TH2F*> residualsX_vs_positionX_global;
        std::map<std::string, TH2F*> residualsX_vs_positionY_global;
        std::map<std::string, TH1F*> residualsXwidth1_global;
        std::map<std::string, TH1F*> residualsXwidth2_global;
        std::map<std::string, TH1F*> residualsXwidth3_global;
        std::map<std::string, TH1F*> pullX_global;
        std::map<std::string, TH1F*> residualsY_global;
        std::map<std::string, TH1F*> local_resolution_y_;
        std::map<std::string, TH2F*> residualsY_vs_positionY_global;
        std::map<std::string, TH2F*> residualsY_vs_positionX_global;
        std::map<std::string, TH1F*> residualsYwidth1_global;
        std::map<std::string, TH1F*> residualsYwidth2_global;
        std::map<std::string, TH1F*> residualsYwidth3_global;
        std::map<std::string, TH1F*> pullY_global;
        std::map<std::string, TH1F*> residualsZ_global;

        std::map<std::string, TH1F*> kinkX;
        std::map<std::string, TH1F*> kinkY;
        std::map<std::string, TH2F*> kinkMap_;

        // Correlation of each detector's cluster on the track against the cluster of the reference-role detector
        // (geometry role="reference") on the same track. Filled once per accepted track, i.e. after all cuts from
        // this module and all upstream modules have already been applied. Unlike the track-fit residual, this is not
        // trivially zero even when the reference detector is one of only two points defining a straight-line track,
        // since it compares the two clusters directly rather than the fitted trajectory. Not booked for the
        // reference detector itself.
        std::map<std::string, TH1F*> correlationX_ref;
        std::map<std::string, TH1F*> correlationY_ref;
        std::map<std::string, TH1F*> correlationTime_ref;
        std::shared_ptr<Detector> reference_detector_;
        double correlation_time_binning_;

        std::map<std::string, TH2F*> clusterSizeVsAngleX_;
        std::map<std::string, TH2F*> clusterSizeVsAngleY_;
        std::map<std::string, TProfile2D*> clusterSizeVsAngle2D_;
        TH2F* trackAngle2D_;

        std::map<std::string, TH2F*> local_intersects_;
        std::map<std::string, TH2F*> global_intersects_;

        // new histograms for beam tests
        TH2F* trackSideViewX;
        TH2F* trackSideViewY;

        // Diagnostic histograms for the reference-pair seed spatial cut (see use_seed_spatial_cut_ below)
        TH1F* seedDeltaX_;
        TH1F* seedDeltaY_;
        TH1F* seedDeltaXMult1_;
        TH1F* seedDeltaYMult1_;
        TH1F* seedDeltaXMultGE2_;
        TH1F* seedDeltaYMultGE2_;
        TH2F* seedDeltaXY_;

        // B1: event outcome (accepted / ambiguous-dropped / no candidate passed the window) vs event multiplicity
        // (max cluster count of the two reference planes)
        TH1F* seedEventsAccepted_;
        TH1F* seedEventsAmbiguous_;
        TH1F* seedEventsWindowFail_;

        // B2: distance between clusters on the same reference plane, split by whether the event was ultimately
        // accepted or dropped as ambiguous. Only filled for planes with multiplicity >= 2 in that event. Keyed by
        // detector name since reference_first/reference_last can in principle vary from event to event.
        std::map<std::string, TH1F*> seedClusterDistanceAccepted_;
        std::map<std::string, TH1F*> seedClusterDistanceRejected_;

        // B3: DUT extrapolation map for candidate pairs belonging to ambiguous-dropped events (compare against the
        // existing global_intersects_ map, which already covers accepted tracks).
        std::map<std::string, TH2F*> seedRejectedIntersects_;

        // Cuts for tracking
        double momentum_;
        double beta_;
        int charge_;
        double max_plot_chi2_;
        double angle_plot_range_;
        int angle_rebin_factor_;
        double volume_radiation_length_;
        size_t min_hits_on_track_;
        int max_tracks_;
        bool exclude_DUT_;
        bool use_volume_scatterer_;
        bool reject_by_ROI_;
        bool unique_cluster_usage_;
        bool exclude_auxiliary_;
        bool use_timersignal_timestamp_;
        std::vector<std::string> require_detectors_;
        std::vector<std::string> exclude_from_seed_;
        std::map<std::shared_ptr<Detector>, double> time_cuts_;
        std::map<std::shared_ptr<Detector>, XYVector> spatial_cuts_;
        std::string timestamp_from_;
        std::string track_model_;

        // Spatial window cut on the reference-pair seed itself (Delta x/y between the two reference clusters), for
        // setups where the track is built from exactly two reference planes and chi2-based disambiguation of ambiguous
        // combinations is therefore unavailable (ndof = 0). Only active if seed_spatial_cut_abs is set in the
        // configuration. When multiple candidate pairs pass the window and share a cluster, the whole event is dropped
        // since there is no information available to disambiguate them.
        bool use_seed_spatial_cut_{false};
        XYVector seed_spatial_cut_{};
        XYVector seed_spatial_offset_{};
        size_t seedAmbiguousEventsDropped_{0};
        size_t seedCandidateEvents_{0};

        // Function to calculate the weighted average timestamp from the clusters of a track
        double calculate_average_timestamp(const Track* track);
    };
} // namespace corryvreckan
#endif // TRACKING4D_H
