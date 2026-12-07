/**
 * @file
 * @brief Implementation of module Clustering4D
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "Clustering4D.h"
#include "tools/cuts.h"

using namespace corryvreckan;
using namespace std;

Clustering4D::Clustering4D(Configuration& config, std::shared_ptr<Detector> detector)
    : Module(config, detector), m_detector(detector) {

    // Backwards compatibility: also allow timing_cut to be used for time_cut_abs
    config_.setAlias("time_cut_abs", "timing_cut", true);
    config_.setAlias("neighbor_radius_row", "neighbour_radius_row", true);
    config_.setAlias("neighbor_radius_col", "neighbour_radius_col", true);

    config_.setDefault<int>("neighbor_radius_row", 1);
    config_.setDefault<int>("neighbor_radius_col", 1);
    config_.setDefault<bool>("charge_weighting", true);
    config_.setDefault<bool>("use_earliest_pixel", false);
    config_.setDefault<bool>("reject_by_roi", false);

    if(config_.count({"time_cut_rel", "time_cut_abs"}) == 0) {
        config_.setDefault("time_cut_rel", 10.0);
    }

    // timing cut, relative (x * time_resolution) or absolute:
    time_cut_ = corryvreckan::calculate_cut<double>("time_cut", config_, m_detector);

    neighbor_radius_row_ = config_.get<int>("neighbor_radius_row");
    neighbor_radius_col_ = config_.get<int>("neighbor_radius_col");
    charge_weighting_ = config_.get<bool>("charge_weighting");
    use_earliest_pixel_ = config_.get<bool>("use_earliest_pixel");
    reject_by_ROI_ = config_.get<bool>("reject_by_roi");
    m_max_clusters_filter = config_.get<int>("max_clusters_for_filter", -1);
    m_max_events = config_.get<int>("max_events_for_trend", 200000);

    // Plotting
    config_.setDefault<int>("output_plots_charge_max", Units::get(50, "ke"));
    config_.setDefault<int>("output_plots_charge_bins", 5000);
}

void Clustering4D::initialize() {

    auto charge_maximum = static_cast<double>(Units::convert(config_.get<double>("output_plots_charge_max"), "e"));
    auto charge_nbins = config_.get<int>("output_plots_charge_bins");

    // Cluster plots
    std::string title = m_detector->getName() + " Cluster size;cluster size;events";
    clusterSize = new TH1F("clusterSize", title.c_str(), 100, -0.5, 99.5);
    title = m_detector->getName() + " Cluster seed charge;cluster seed charge [e];events";
    clusterSeedCharge = new TH1F("clusterSeedCharge", title.c_str(), 256, -0.5, 255.5);
    title = m_detector->getName() + " Cluster Width - Rows;cluster width [rows];events";
    clusterWidthRow = new TH1F("clusterWidthRow", title.c_str(), 25, -0.5, 24.5);
    title = m_detector->getName() + " Cluster Width - Columns;cluster width [columns];events";
    clusterWidthColumn = new TH1F("clusterWidthColumn", title.c_str(), 100, -0.5, 99.5);
    title = m_detector->getName() +
            " Cluster Width - Columns vs Rows;cluster width [columns];cluster width [rows];events";
    clusterWidthColRow = new TH2F("clusterWidthColRow", title.c_str(), 20, -0.5, 19.5, 20, -0.5, 19.5);
    title = m_detector->getName() + " Cluster Charge;cluster charge [e];events";
    clusterCharge = new TH1F("clusterCharge", title.c_str(), charge_nbins, -0.5, charge_maximum - 0.5);
    title = m_detector->getName() + " Cluster Charge (1px clusters);cluster charge [e];events";
    clusterCharge_1px = new TH1F("clusterCharge_1px", title.c_str(), 256, -0.5, 255.5);
    title = m_detector->getName() + " Cluster Charge (2px clusters);cluster charge [e];events";
    clusterCharge_2px = new TH1F("clusterCharge_2px", title.c_str(), 256, -0.5, 255.5);
    title = m_detector->getName() + " Cluster Charge (3px clusters);cluster charge [e];events";
    clusterCharge_3px = new TH1F("clusterCharge_3px", title.c_str(), 256, -0.5, 255.5);
    title = m_detector->getName() + " Cluster Position (Global);x [mm];y [mm];events";
    clusterPositionGlobal = new TH2F("clusterPositionGlobal",
                                     title.c_str(),
                                     400,
                                     m_detector->displacement().X() - m_detector->getGlobalExtent().X() / 1.5,
                                     m_detector->displacement().X() + m_detector->getGlobalExtent().X() / 1.5,
                                     400,
                                     m_detector->displacement().Y() - m_detector->getGlobalExtent().Y() / 1.5,
                                     m_detector->displacement().Y() + m_detector->getGlobalExtent().Y() / 1.5);
    title = m_detector->getName() + " Cluster Position (Local);x [px];y [px];events";
    clusterPositionLocal = new TH2F("clusterPositionLocal",
                                    title.c_str(),
                                    m_detector->nPixels().X(),
                                    -0.5,
                                    m_detector->nPixels().X() - 0.5,
                                    m_detector->nPixels().Y(),
                                    -0.5,
                                    m_detector->nPixels().Y() - 0.5);

    title = ";cluster timestamp [ns]; # events";
    clusterTimes = new TH1F("clusterTimes", title.c_str(), 3e6, 0, 3e9);
    title = m_detector->getName() + " Cluster multiplicity;clusters;events";
    clusterMultiplicity = new TH1F("clusterMultiplicity", title.c_str(), 50, -0.5, 49.5);
    title = m_detector->getName() + " Cluster Uncertainty x;cluster uncertainty x [um];events";
    clusterUncertaintyX = new TH1F(
        "clusterUncertaintyX", title.c_str(), 100, 0, static_cast<double>(Units::convert(m_detector->getPitch().X(), "um")));
    title = m_detector->getName() + " Cluster Uncertainty y;cluster uncertainty y [um];events";
    clusterUncertaintyY = new TH1F(
        "clusterUncertaintyY", title.c_str(), 100, 0, static_cast<double>(Units::convert(m_detector->getPitch().Y(), "um")));
    title = m_detector->getName() + " Cluster Uncertainty x vs position;column [px];row [px];<cluster uncertainty x> [um]";
    clusterUncertaintyXvsXY = new TProfile2D("clusterUncertaintyXvsXY",
                                             title.c_str(),
                                             m_detector->nPixels().X(),
                                             -0.5,
                                             m_detector->nPixels().X() - 0.5,
                                             m_detector->nPixels().Y(),
                                             -0.5,
                                             m_detector->nPixels().Y() - 0.5);
    title = m_detector->getName() + " Cluster Uncertainty Y vs position;column [px];row [px];<cluster uncertainty y> [um]";
    clusterUncertaintyYvsXY = new TProfile2D("clusterUncertaintyYvsXY",
                                             title.c_str(),
                                             m_detector->nPixels().X(),
                                             -0.5,
                                             m_detector->nPixels().X() - 0.5,
                                             m_detector->nPixels().Y(),
                                             -0.5,
                                             m_detector->nPixels().Y() - 0.5);

    title =
        m_detector->getName() + " pixel - seed pixel timestamp (all pixels w/o seed);ts_{pixel} - ts_ {seed} [ns];events";
    pxTimeMinusSeedTime = new TH1F("pxTimeMinusSeedTime", title.c_str(), 1000, -99.5 * 1.5625, 900.5 * 1.5625);
    title = m_detector->getName() +
            " pixel - seed pixel timestamp (all pixels w/o seed);ts_{pixel} - ts_ {seed} [ns]; pixel charge [e];events";
    pxTimeMinusSeedTime_vs_pxCharge =
        new TH2F("pxTimeMinusSeedTime_vs_pxCharge", title.c_str(), 1000, -99.5 * 1.5625, 900.5 * 1.5625, 256, -0.5, 255.5);
    title = m_detector->getName() +
            " pixel - seed pixel timestamp (all pixels w/o seed);ts_{pixel} - ts_ {seed} [ns]; pixel charge [e];events";
    pxTimeMinusSeedTime_vs_pxCharge_2px = new TH2F(
        "pxTimeMinusSeedTime_vs_pxCharge_2px", title.c_str(), 1000, -99.5 * 1.5625, 900.5 * 1.5625, 256, -0.5, 255.5);
    title = m_detector->getName() +
            " pixel - seed pixel timestamp (all pixels w/o seed);ts_{pixel} - ts_ {seed} [ns]; pixel charge [e];events";
    pxTimeMinusSeedTime_vs_pxCharge_3px = new TH2F(
        "pxTimeMinusSeedTime_vs_pxCharge_3px", title.c_str(), 1000, -99.5 * 1.5625, 900.5 * 1.5625, 256, -0.5, 255.5);
    title = m_detector->getName() +
            " pixel - seed pixel timestamp (all pixels w/o seed);ts_{pixel} - ts_ {seed} [ns]; pixel charge [e];events";
    pxTimeMinusSeedTime_vs_pxCharge_4px = new TH2F(
        "pxTimeMinusSeedTime_vs_pxCharge_4px", title.c_str(), 1000, -99.5 * 1.5625, 900.5 * 1.5625, 256, -0.5, 255.5);

    hClustersPerEventTrend = new TH1F("hClustersPerEventTrend",
        (m_detector->getName() + " Clusters per event (before FilterEvents);event;clusters").c_str(),
        m_max_events, -0.5, m_max_events - 0.5);
    hClustersPerEventTrend->SetOption("HIST");

    hClustersPerEventTrendFiltered = new TH1F("hClustersPerEventTrendFiltered",
        (m_detector->getName() + " Clusters per event (after FilterEvents);event;clusters").c_str(),
        m_max_events, -0.5, m_max_events - 0.5);
    hClustersPerEventTrendFiltered->SetOption("HIST");

    // Get resolution in time of detector and calculate time cut to be applied
    LOG(DEBUG) << "Time cut to be applied for " << m_detector->getName() << " is "
               << Units::display(time_cut_, {"ns", "us", "ms"});
}

void Clustering4D::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    hClustersPerEventTrend->Write();
    hClustersPerEventTrendFiltered->Write();
}

// Sort function for pixels from low to high times
bool Clustering4D::sortByTime(const std::shared_ptr<Pixel>& pixel1, const std::shared_ptr<Pixel>& pixel2) {
    return (pixel1->timestamp() < pixel2->timestamp());
}

StatusCode Clustering4D::run(const std::shared_ptr<Clipboard>& clipboard) {

    // Get the pixels
    auto pixels = clipboard->getData<Pixel>(m_detector->getName());
    if(pixels.empty()) {
        LOG(DEBUG) << "Detector " << m_detector->getName() << " does not have any pixels on the clipboard";
        clusterMultiplicity->Fill(0);
        return StatusCode::Success;
    }
    LOG(DEBUG) << "Picked up " << pixels.size() << " pixels for device " << m_detector->getName();

    // Sort the pixels from low to high timestamp
    std::sort(pixels.begin(), pixels.end(), sortByTime);
    size_t totalPixels = pixels.size();

    // Make the cluster storage
    ClusterVector deviceClusters;

    // Keep track of which pixels are used
    map<Pixel*, bool> used;

    // Start to cluster
    for(size_t iP = 0; iP < pixels.size(); iP++) {
        Pixel* pixel = pixels[iP].get();

        // Check if pixel is used
        if(used[pixel]) {
            continue;
        }

        // Make the new cluster object
        auto cluster = std::make_shared<Cluster>();
        LOG(DEBUG) << "==== New cluster";

        // Keep adding hits to the cluster until no more are found
        cluster->addPixel(pixel);
        double clusterTime = pixel->timestamp();
        used[pixel] = true;
        LOG(DEBUG) << "Adding pixel: " << pixel->column() << "," << pixel->row();
        size_t nPixels = 0;
        while(cluster->size() != nPixels) {

            nPixels = cluster->size();
            // Loop over all pixels
            for(size_t iNeighbour = (iP + 1); iNeighbour < totalPixels; iNeighbour++) {
                auto neighbor = pixels[iNeighbour];
                // Check if they are compatible in time with the cluster pixels
                if(abs(neighbor->timestamp() - clusterTime) > time_cut_)
                    break;

                // Check if they have been used
                if(used[neighbor.get()])
                    continue;

                // Check if they are touching cluster pixels
                if(!m_detector->isNeighbor(neighbor, cluster, neighbor_radius_row_, neighbor_radius_col_))
                    continue;

                // Add to cluster
                cluster->addPixel(neighbor.get());
                clusterTime = (neighbor->timestamp() < clusterTime) ? neighbor->timestamp() : clusterTime;
                used[neighbor.get()] = true;
                LOG(DEBUG) << "Adding pixel: " << neighbor->column() << "," << neighbor->row() << " time "
                           << Units::display(neighbor->timestamp(), {"ns", "us", "s"});
            }
        }

        // Finalise the cluster and save it
        calculateClusterCentre(cluster.get());

        // check if the cluster is within ROI
        if(reject_by_ROI_ && !m_detector->isWithinROI(cluster.get())) {
            LOG(DEBUG) << "Rejecting cluster outside of " << m_detector->getName() << " ROI";
            continue;
        }

        // Fill cluster histograms
        clusterSize->Fill(static_cast<double>(cluster->size()));
        clusterWidthRow->Fill(static_cast<double>(cluster->rowWidth()));
        clusterWidthColumn->Fill(static_cast<double>(cluster->columnWidth()));
        clusterWidthColRow->Fill(static_cast<double>(cluster->columnWidth()), static_cast<double>(cluster->rowWidth()));
        clusterCharge->Fill(cluster->charge());
        if(cluster->size() == 1) {
            clusterCharge_1px->Fill(cluster->charge());
        } else if(cluster->size() == 2) {
            clusterCharge_2px->Fill(cluster->charge());
        } else if(cluster->size() == 3) {
            clusterCharge_3px->Fill(cluster->charge());
        }
        clusterSeedCharge->Fill(cluster->getSeedPixel()->charge());
        clusterPositionGlobal->Fill(cluster->global().x(), cluster->global().y());
        clusterPositionLocal->Fill(cluster->column(), cluster->row());
        clusterTimes->Fill(static_cast<double>(Units::convert(cluster->timestamp(), "ns")));
        clusterUncertaintyX->Fill(static_cast<double>(Units::convert(cluster->errorX(), "um")));
        clusterUncertaintyY->Fill(static_cast<double>(Units::convert(cluster->errorY(), "um")));
        clusterUncertaintyXvsXY->Fill(
            cluster->column(), cluster->row(), static_cast<double>(Units::convert(cluster->errorX(), "um")));
        clusterUncertaintyYvsXY->Fill(
            cluster->column(), cluster->row(), static_cast<double>(Units::convert(cluster->errorY(), "um")));

        // to check that cluster timestamp = earliest pixel timestamp
        if(cluster->size() > 1) {
            for(auto& px : cluster->pixels()) {
                if(px == cluster->getSeedPixel()) {
                    continue; // don't fill this histogram for seed pixel!
                }
                pxTimeMinusSeedTime->Fill(static_cast<double>(Units::convert(px->timestamp() - cluster->timestamp(), "ns")));
                pxTimeMinusSeedTime_vs_pxCharge->Fill(
                    static_cast<double>(Units::convert(px->timestamp() - cluster->timestamp(), "ns")), px->charge());
                if(cluster->size() == 2) {
                    pxTimeMinusSeedTime_vs_pxCharge_2px->Fill(
                        static_cast<double>(Units::convert(px->timestamp() - cluster->timestamp(), "ns")), px->charge());
                } else if(cluster->size() == 3) {
                    pxTimeMinusSeedTime_vs_pxCharge_3px->Fill(
                        static_cast<double>(Units::convert(px->timestamp() - cluster->timestamp(), "ns")), px->charge());
                } else if(cluster->size() == 4) {
                    pxTimeMinusSeedTime_vs_pxCharge_4px->Fill(
                        static_cast<double>(Units::convert(px->timestamp() - cluster->timestamp(), "ns")), px->charge());
                }
            }
        }

        deviceClusters.push_back(cluster);
    }

    clusterMultiplicity->Fill(static_cast<double>(deviceClusters.size()));

    double nClusters = static_cast<double>(deviceClusters.size());
    hClustersPerEventTrend->Fill(static_cast<double>(m_event_count), nClusters);

    if(m_max_clusters_filter >= 0 && static_cast<int>(deviceClusters.size()) > m_max_clusters_filter) {
        LOG(DEBUG) << "Discarding event: " << deviceClusters.size() << " clusters exceeds max_clusters_for_filter=" << m_max_clusters_filter;
        hClustersPerEventTrendFiltered->Fill(static_cast<double>(m_event_count), 0.0);
        m_event_count++;
        return StatusCode::Success;
    }

    hClustersPerEventTrendFiltered->Fill(static_cast<double>(m_event_count), nClusters);
    m_event_count++;

    // Put the clusters on the clipboard
    clipboard->putData(deviceClusters, m_detector->getName());
    LOG(DEBUG) << "Made " << deviceClusters.size() << " clusters for device " << m_detector->getName();

    return StatusCode::Success;
}

// Check if a pixel is close in time to the pixels of a cluster
bool Clustering4D::closeInTime(Pixel* neighbor, Cluster* cluster) {

    bool CloseInTime = false;

    auto pixels = cluster->pixels();
    for(auto& px : pixels) {

        double timeDifference = abs(neighbor->timestamp() - px->timestamp());
        if(timeDifference < time_cut_)
            CloseInTime = true;
    }
    return CloseInTime;
}

void Clustering4D::calculateClusterCentre(Cluster* cluster) {

    LOG(DEBUG) << "== Making cluster centre";
    // Empty variables to calculate cluster position
    double column(0), row(0), charge(0), maxcharge(0);
    double column_sum(0), column_sum_chargeweighted(0);
    double row_sum(0), row_sum_chargeweighted(0);
    bool found_charge_zero = false;
    bool found_charge_inf = false;

    // Get the pixels on this cluster
    auto pixels = cluster->pixels();
    string detectorID = pixels.front()->detectorID();
    double timestamp = pixels.front()->timestamp();
    LOG(DEBUG) << "- cluster has " << pixels.size() << " pixels";

    // Loop over all pixels
    for(auto& pixel : pixels) {
        // If charge == 0 (use epsilon to avoid errors in floating-point arithmetic):
        if(pixel->charge() < std::numeric_limits<double>::epsilon()) {
            // apply arithmetic mean if a pixel has zero charge
            found_charge_zero = true;
        }
        // If charge == inf. Can happen with some faulty calibration in ToT systems
        if(std::isinf(pixel->charge())) {
            // ignore pixel if pixel has infinite charge
            found_charge_inf = true;
        }
        charge += pixel->charge();

        // We need both column_sum and column_sum_chargeweighted
        // as we don't know a priori if there will be a pixel with
        // charge==0 such that we have to fall back to the arithmetic mean.
        column_sum += pixel->column();
        row_sum += pixel->row();
        column_sum_chargeweighted += (pixel->column() * pixel->charge());
        row_sum_chargeweighted += (pixel->row() * pixel->charge());

        // Set cluster timestamp = timestamp from pixel with largest charge
        // Update timestamp if:
        //    1) found_charge_zero = false, i.e. no zero charge was detected
        //    2) use_earliest_pixel was NOT chosen by the user
        //    3) the current pixel charge is larger than the previous maximum
        if(!found_charge_zero && !use_earliest_pixel_ && pixel->charge() > maxcharge && !found_charge_inf) {
            timestamp = pixel->timestamp();
            maxcharge = pixel->charge();

            // else: use earliest pixel if this is requested by config option
        } else if(pixel->timestamp() < timestamp && use_earliest_pixel_) {
            timestamp = pixel->timestamp();
        }
    }

    if(charge_weighting_ && !found_charge_zero && !found_charge_inf) {
        // Charge-weighted centre-of-gravity for cluster centre:
        // (here it's safe to divide by the charge as it cannot be zero/inf due to !found_charge_zero/!found_charge_inf)
        column = column_sum_chargeweighted / charge;
        row = row_sum_chargeweighted / charge;
    } else {
        // Arithmetic cluster centre:
        column = column_sum / static_cast<double>(cluster->size());
        row = row_sum / static_cast<double>(cluster->size());
    }

    if(detectorID != m_detector->getName()) {
        // Should never happen...
        return;
    }

    // Calculate local cluster position
    auto positionLocal = m_detector->getLocalPosition(column, row);

    // Calculate global cluster position
    auto positionGlobal = m_detector->localToGlobal(positionLocal);

    LOG(DEBUG) << "- cluster col, row, time : " << column << "," << row << ","
               << Units::display(timestamp, {"ns", "us", "ms"});
    // Set the cluster parameters
    cluster->setColumn(column);
    cluster->setRow(row);
    cluster->setCharge(charge);

    // Set uncertainty on position from intrinsic detector spatial resolution:
    cluster->setError(m_detector->getSpatialResolution(column, row));
    cluster->setErrorMatrixGlobal(m_detector->getSpatialResolutionMatrixGlobal(column, row));

    cluster->setTimestamp(timestamp);
    cluster->setDetectorID(detectorID);
    cluster->setClusterCentre(positionGlobal);
    cluster->setClusterCentreLocal(positionLocal);
}
