/**
 * @file
 * @brief Implementation of module Correlations
 *
 * @copyright Copyright (c) 2015-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "Correlations.h"
#include "tools/cuts.h"

using namespace corryvreckan;
using namespace std;

Correlations::Correlations(Configuration& config, std::shared_ptr<Detector> detector)
    : Module(config, detector), m_detector(detector) {

    // Backwards compatibility: also allow timing_cut to be used for time_cut_abs
    config_.setAlias("time_cut_abs", "timing_cut", true);
    config_.setAlias("do_time_cut", "do_timing_cut", true);

    config_.setDefault<bool>("do_time_cut", false);
    config_.setDefault<bool>("correlation_vs_time", false);
    config_.setDefault<double>("time_binning", Units::get<double>(1, "ns"));
    config_.setDefault<double>("time_binning_fine", Units::get<double>(0.1, "ns"));

    if(config_.count({"time_cut_rel", "time_cut_abs"}) == 0) {
        config_.setDefault("time_cut_rel", 3.0);
    }

    // timing cut, relative (x * time_resolution) or absolute:
    time_cut_ = corryvreckan::calculate_cut<double>("time_cut", config_, m_detector);
    do_time_cut_ = config_.get<bool>("do_time_cut");

    corr_vs_time_ = config_.get<bool>("correlation_vs_time");
    time_binning_ = config_.get<double>("time_binning");
    time_binning_fine_ = config_.get<double>("time_binning_fine");

    // Plotting
    config_.setDefault<double>("range_abs", Units::get<double>(10, "mm"));
    config_.setDefault<int>("nbins_global", 1000);
    config_.setDefault<int>("output_plots_trigger_max", 100000);
    config_.setDefault<int>("trend_nbins", 200);
    trend_nbins_ = config_.get<int>("trend_nbins");
    if(trend_nbins_ < 1) {
        throw InvalidValueError(config_, "trend_nbins", "must be at least 1");
    }
}

void Correlations::initialize() {

    LOG_ONCE(WARNING) << "Correlations module is enabled and will significantly increase the runtime";
    LOG(DEBUG) << "Booking histograms for detector " << m_detector->getName();

    // get the reference detector:
    std::shared_ptr<Detector> reference = get_reference();

    auto trigger_max = config_.get<int>("output_plots_trigger_max");
    auto range_abs = config_.get<double>("range_abs");
    auto nbins_global = config_.get<int>("nbins_global");

    if(m_detector->isAuxiliary()) {
        bookAuxiliaryHistograms();
    } else {
        bookStandardHistograms(trigger_max, range_abs, nbins_global, reference);
    }
}

StatusCode Correlations::run(const std::shared_ptr<Clipboard>& clipboard) {

    // Get the pixels
    auto pixels = clipboard->getData<Pixel>(m_detector->getName());
    auto timer_signals = clipboard->getData<TimerSignal>(m_detector->getName());
    for(auto& pixel : pixels) {
        // Hitmap
        hitmap->Fill(pixel->column(), pixel->row());
        // Timing plots
        eventTimes->Fill(static_cast<double>(Units::convert(pixel->timestamp(), "s")));
    }
    for(auto& timer_signal : timer_signals) {
        // Timing plots
        eventTimesTimerSignal->Fill(static_cast<double>(Units::convert(timer_signal->timestamp(), "s")));
    }

    // Get the clusters
    auto clusters = clipboard->getData<Cluster>(m_detector->getName());
    for(auto& cluster : clusters) {
        hitmap_clusters->Fill(cluster->column(), cluster->row());
    }
    if(clusters.size() >= 2) {
        for(auto& cluster : clusters) {
            hitmap_clusters_mult2->Fill(cluster->column(), cluster->row());
        }
    }
    if(!clusters.empty()) {
        auto multiplicity = static_cast<int>(clusters.size());
        auto it = hitmap_clusters_multiplicity_.find(multiplicity);
        if(it == hitmap_clusters_multiplicity_.end()) {
            std::string name = "hitmap_clusters_mult" + std::to_string(multiplicity);
            std::string title = m_detector->getName() + ": hitmap of clusters, events with cluster multiplicity == " +
                                std::to_string(multiplicity) + ";x [px];y [px];events";
            cluster_multiplicity_dir_->cd();
            auto* hist = new TH2F(name.c_str(),
                                  title.c_str(),
                                  m_detector->nPixels().X(),
                                  -0.5,
                                  m_detector->nPixels().X() - 0.5,
                                  m_detector->nPixels().Y(),
                                  -0.5,
                                  m_detector->nPixels().Y() - 0.5);
            it = hitmap_clusters_multiplicity_.emplace(multiplicity, hist).first;
        }
        for(auto& cluster : clusters) {
            it->second->Fill(cluster->column(), cluster->row());
        }
    }

    // Get the first trigger ID contained in the event (note: this does no sorting, just gets the first map element)
    auto event = clipboard->getEvent();
    auto triggerlist = event->triggerList();
    uint32_t firsttrigger = 0;
    if(!triggerlist.empty()) {
        firsttrigger = triggerlist.begin()->first;
    }

    // Get pixels/clusters from reference detector
    auto reference = get_reference();
    auto referencePixels = clipboard->getData<Pixel>(reference->getName());
    auto referenceClusters = clipboard->getData<Cluster>(reference->getName());

    // Correlation trend vs trigger ID (one entry per event)
    if(correlationTrendX != nullptr && !triggerlist.empty()) {
        fillCorrelationTrend(firsttrigger, clusters, referenceClusters);
    }
    // Loop over reference plane pixels:
    for(auto& refPixel : referencePixels) {
        for(auto& pixel : pixels) {

            correlationColCol_px->Fill(pixel->column(), refPixel->column());
            correlationColRow_px->Fill(pixel->column(), refPixel->row());
            correlationRowCol_px->Fill(pixel->row(), refPixel->column());
            correlationRowRow_px->Fill(pixel->row(), refPixel->row());

            double timeDiff = refPixel->timestamp() - pixel->timestamp();
            correlationTime_px->Fill(static_cast<double>(Units::convert(timeDiff, "ns")));
            correlationTime_px_fine->Fill(static_cast<double>(Units::convert(timeDiff, "ns")));
            if(corr_vs_time_) {
                correlationTimeOverTime_px->Fill(static_cast<double>(Units::convert(pixel->timestamp(), "s")), timeDiff);
                correlationTimeOverPixelRawValue_px->Fill(pixel->raw(), timeDiff);
            }
        }
        for(auto& timer_signal : timer_signals) {
            double timeDiff = refPixel->timestamp() - timer_signal->timestamp();
            correlationTimerSignalTime_px->Fill(static_cast<double>(Units::convert(timeDiff, "ns")));
            if(corr_vs_time_) {
                correlationTimerSignalTimeOverTime_px->Fill(
                    static_cast<double>(Units::convert(timer_signal->timestamp(), "s")), timeDiff);
            }
        }
    }

    for(auto& cluster : clusters) {

        // Check that track is within region of interest using winding number algorithm
        if(!m_detector->isWithinROI(cluster.get())) {
            LOG(DEBUG) << " - cluster outside ROI";
            continue;
        }

        // Loop over reference plane clusters to make correlation plots
        for(auto& refCluster : referenceClusters) {

            double timeDifference = refCluster->timestamp() - cluster->timestamp();
            // in 40 MHz:
            long long int timeDifferenceInt = static_cast<long long int>(timeDifference / 25);

            // Correlation plots
            if(abs(timeDifference) < time_cut_ || !do_time_cut_) {
                auto globalXref = refCluster->global().x();
                auto globalXcluster = cluster->global().x();
                auto globalYref = refCluster->global().y();
                auto globalYcluster = cluster->global().y();
                correlationX->Fill(globalXref - globalXcluster);
                correlationX2D->Fill(globalXcluster, globalXref);
                correlationX2Dlocal->Fill(cluster->column(), refCluster->column());

                correlationY->Fill(globalYref - globalYcluster);
                correlationY2D->Fill(globalYcluster, globalYref);
                correlationY2Dlocal->Fill(cluster->row(), refCluster->row());

                correlationXY->Fill(globalYref - globalXcluster);
                correlationXY2D->Fill(globalYref, globalXcluster);
                correlationYX->Fill(globalXref - globalYcluster);
                correlationYX2D->Fill(globalXref, globalYcluster);

                correlationXVsTrigger->Fill(firsttrigger, globalXref - globalXcluster);
                correlationYVsTrigger->Fill(firsttrigger, globalYref - globalYcluster);
                correlationXYVsTrigger->Fill(firsttrigger, globalYref - globalXcluster);
                correlationYXVsTrigger->Fill(firsttrigger, globalXref - globalYcluster);
            }

            correlationTime->Fill(timeDifference); // time difference in ns
            correlationTime_fine->Fill(timeDifference);
            LOG(DEBUG) << "Time difference: " << Units::display(timeDifference, {"ns", "us"})
                       << ", Time ref. cluster: " << Units::display(refCluster->timestamp(), {"ns", "us"})
                       << ", Time cluster: " << Units::display(cluster->timestamp(), {"ns", "us"});

            if(corr_vs_time_) {
                if(abs(timeDifference) < time_cut_ || !do_time_cut_) {
                    correlationXVsTime->Fill(static_cast<double>(Units::convert(cluster->timestamp(), "s")),
                                             refCluster->global().x() - cluster->global().x());
                    correlationYVsTime->Fill(static_cast<double>(Units::convert(cluster->timestamp(), "s")),
                                             refCluster->global().y() - cluster->global().y());
                    correlationXYVsTime->Fill(static_cast<double>(Units::convert(cluster->timestamp(), "s")),
                                              refCluster->global().x() - cluster->global().y());
                    correlationYXVsTime->Fill(static_cast<double>(Units::convert(cluster->timestamp(), "s")),
                                              refCluster->global().y() - cluster->global().x());
                }
                // Time difference in ns
                correlationTimeOverTime->Fill(static_cast<double>(Units::convert(cluster->timestamp(), "s")),
                                              timeDifference);
                correlationTimeOverSeedPixelRawValue->Fill(cluster->getSeedPixel()->raw(), timeDifference);
            }
            correlationTimeInt->Fill(static_cast<double>(timeDifferenceInt));
        }
    }

    return StatusCode::Success;
}

// Booking of histograms
void Correlations::bookStandardHistograms(int trigger_max,
                                          double range_abs,
                                          int nbins_global,
                                          std::shared_ptr<Detector> reference) {
    // Simple hit map
    std::string title = m_detector->getName() + ": hitmap;x [px];y [px];events";
    hitmap = new TH2F("hitmap",
                      title.c_str(),
                      m_detector->nPixels().X(),
                      -0.5,
                      m_detector->nPixels().X() - 0.5,
                      m_detector->nPixels().Y(),
                      -0.5,
                      m_detector->nPixels().Y() - 0.5);
    title = m_detector->getName() + ": hitmap of clusters;x [px];y [px];events";
    hitmap_clusters = new TH2F("hitmap_clusters",
                               title.c_str(),
                               m_detector->nPixels().X(),
                               -0.5,
                               m_detector->nPixels().X() - 0.5,
                               m_detector->nPixels().Y(),
                               -0.5,
                               m_detector->nPixels().Y() - 0.5);
    title = m_detector->getName() + ": hitmap of clusters, events with cluster multiplicity #geq2;x [px];y [px];events";
    hitmap_clusters_mult2 = new TH2F("hitmap_clusters_mult2",
                                     title.c_str(),
                                     m_detector->nPixels().X(),
                                     -0.5,
                                     m_detector->nPixels().X() - 0.5,
                                     m_detector->nPixels().Y(),
                                     -0.5,
                                     m_detector->nPixels().Y() - 0.5);

    // Subdirectory for hitmaps split by exact cluster multiplicity, booked lazily in run() as new
    // multiplicity values are encountered
    cluster_multiplicity_dir_ = getROOTDirectory()->mkdir("cluster_multiplicity");

    // Correlation plots (with central bin centered around 0)
    title = m_detector->getName() + ": correlation X;x_{ref}-x [mm];events";
    correlationX = new TH1F("correlationX",
                            title.c_str(),
                            nbins_global,
                            -1.0 * range_abs - (range_abs / nbins_global),
                            range_abs - (range_abs / nbins_global));
    title = m_detector->getName() + ": correlation Y;y_{ref}-y [mm];events";
    correlationY = new TH1F("correlationY",
                            title.c_str(),
                            nbins_global,
                            -1.0 * range_abs - (range_abs / nbins_global),
                            range_abs - (range_abs / nbins_global));
    title = m_detector->getName() + ": correlation XY;y_{ref}-x [mm];events";
    correlationXY = new TH1F("correlationXY",
                             title.c_str(),
                             nbins_global,
                             -1.0 * range_abs - (range_abs / nbins_global),
                             range_abs - (range_abs / nbins_global));
    title = m_detector->getName() + ": correlation YX;x_{ref}-y [mm];events";
    correlationYX = new TH1F("correlationYX",
                             title.c_str(),
                             nbins_global,
                             -1.0 * range_abs - (range_abs / nbins_global),
                             range_abs - (range_abs / nbins_global));

    // time correlation plot range should cover length of events. nanosecond binning.
    title = m_detector->getName() + "Reference cluster time stamp - cluster time stamp;t_{ref}-t [ns];events";
    correlationTime = new TH1F("correlationTime",
                               title.c_str(),
                               static_cast<int>(2. * time_cut_ / time_binning_),
                               -1 * time_cut_ - time_binning_ / 2.,
                               time_cut_ - time_binning_ / 2.);
    correlationTime_fine = new TH1F("correlationTime_fine",
                                    title.c_str(),
                                    static_cast<int>(2. * time_cut_ / time_binning_fine_),
                                    -1 * time_cut_ - time_binning_fine_ / 2.,
                                    time_cut_ - time_binning_fine_ / 2.);

    // less bins for 2D histogramms
    int nbins_global_2D = nbins_global / 5;
    if(corr_vs_time_) {
        if((time_cut_ / time_binning_) > 1e3)
            LOG(WARNING) << "Very large 2D histograms are created with ((2 * time_cut_ / time_binning_ * 3e3) ="
                         << (2 * time_cut_ / time_binning_ * 3e3)
                         << ") bins. This might lead to crashes if limited memory is available.";
        title = m_detector->getName() + " Correlation X versus time;t [s];x_{ref}-x [mm];events";
        std::string name = "correlationXVsTime";
        correlationXVsTime = new TH2F(name.c_str(),
                                      title.c_str(),
                                      600,
                                      -2.5,
                                      3e3 - 2.5,
                                      nbins_global_2D,
                                      -1.0 * range_abs - (range_abs / nbins_global_2D),
                                      range_abs - (range_abs / nbins_global_2D));

        title = m_detector->getName() + " Correlation Y versus time;t [s];y_{ref}-y [mm];events";
        name = "correlationYVsTime";
        correlationYVsTime = new TH2F(name.c_str(),
                                      title.c_str(),
                                      600,
                                      -2.5,
                                      3e3 - 2.5,
                                      nbins_global_2D,
                                      -1.0 * range_abs - (range_abs / nbins_global_2D),
                                      range_abs - (range_abs / nbins_global_2D));

        title = m_detector->getName() + "Reference pixel time stamp - pixel timestamp over time;t [s];t_{ref}-t [ns];events";
        correlationTimeOverTime_px = new TH2F("correlationTimeOverTime_px",
                                              title.c_str(),
                                              3e3,
                                              -0.5,
                                              3e3 - 0.5,
                                              static_cast<int>(2. * time_cut_ / time_binning_),
                                              -1 * time_cut_ - time_binning_ / 2.,
                                              time_cut_ - time_binning_ / 2.);

        title = m_detector->getName() + " Cross-Correlation XY versus time;t [s];x_{ref}-y [mm];events";
        name = "correlationXYVsTime";
        correlationXYVsTime = new TH2F(name.c_str(),
                                       title.c_str(),
                                       600,
                                       -2.5,
                                       3e3 - 2.5,
                                       nbins_global_2D,
                                       -1.0 * range_abs - (range_abs / nbins_global_2D),
                                       range_abs - (range_abs / nbins_global_2D));

        title = m_detector->getName() + " Cross-Correlation YX versus time;t [s];y_{ref}-x [mm];events";
        name = "correlationYXVsTime";
        correlationYXVsTime = new TH2F(name.c_str(),
                                       title.c_str(),
                                       600,
                                       -2.5,
                                       3e3 - 2.5,
                                       nbins_global_2D,
                                       -1.0 * range_abs - (range_abs / nbins_global_2D),
                                       range_abs - (range_abs / nbins_global_2D));

        title = m_detector->getName() +
                "Reference cluster time stamp - cluster time stamp over time;t [s];t_{ref}-t [ns];events";
        correlationTimeOverTime = new TH2F("correlationTimeOverTime",
                                           title.c_str(),
                                           3e3,
                                           -0.5,
                                           3e3 - 0.5,
                                           static_cast<int>(2. * time_cut_ / time_binning_),
                                           -1 * time_cut_ - time_binning_ / 2.,
                                           time_cut_ - time_binning_ / 2.);
        title = m_detector->getName() + "Reference cluster time stamp - cluster time stamp over seed pixel raw value;seed "
                                        "pixel raw value [lsb];t_{ref}-t [ns];events";
        correlationTimeOverSeedPixelRawValue = new TH2F("correlationTimeOverSeedPixelRawValue",
                                                        title.c_str(),
                                                        32,
                                                        -0.5,
                                                        31.5,
                                                        static_cast<int>(2. * time_cut_ / time_binning_),
                                                        -1 * time_cut_ - time_binning_ / 2.,
                                                        time_cut_ - time_binning_ / 2.);

        title = m_detector->getName() + "Reference pixel time stamp - pixel time stamp over pixel raw value;"
                                        "pixel raw value [lsb];t_{ref}-t [ns];events";
        correlationTimeOverPixelRawValue_px = new TH2F("correlationTimeOverSeedPixelRawValue_px",
                                                       title.c_str(),
                                                       32,
                                                       -0.5,
                                                       31.5,
                                                       static_cast<int>(2. * time_cut_ / time_binning_),
                                                       -1 * time_cut_ - time_binning_ / 2.,
                                                       time_cut_ - time_binning_ / 2.);
        title = m_detector->getName() +
                "Reference pixel time stamp - timer signal timestamp over time;t [s];t_{ref}-t [ns];events";
        correlationTimerSignalTimeOverTime_px = new TH2F("correlationTimerSignalTimeOverTime_px",
                                                         title.c_str(),
                                                         3e3,
                                                         -0.5,
                                                         3e3 - 0.5,
                                                         static_cast<int>(2. * time_cut_ / time_binning_),
                                                         -1 * time_cut_ - time_binning_ / 2.,
                                                         time_cut_ - time_binning_ / 2.);
    }

    title = m_detector->getName() + "Reference pixel time stamp - pixel time stamp;t_{ref}-t [ns];events";
    correlationTime_px = new TH1F("correlationTime_px",
                                  title.c_str(),
                                  static_cast<int>(2. * time_cut_ / time_binning_),
                                  -1 * time_cut_ - time_binning_ / 2.,
                                  time_cut_ - time_binning_ / 2.);
    correlationTime_px_fine = new TH1F("correlationTime_px_fine",
                                       title.c_str(),
                                       static_cast<int>(2. * time_cut_ / time_binning_fine_),
                                       -1 * time_cut_ - time_binning_fine_ / 2.,
                                       time_cut_ - time_binning_fine_ / 2.);
    title = m_detector->getName() + "Reference cluster time stamp - cluster time stamp;t_{ref}-t [1/40MHz];events";
    correlationTimeInt = new TH1F("correlationTimeInt", title.c_str(), 8000, -40005, 39995);

    // 2D correlation plots (pixel-by-pixel, local coordinates):
    title = m_detector->getName() + ": 2D correlation X (local);x [px];x_{ref} [px];events";
    correlationX2Dlocal = new TH2F("correlationX_2Dlocal",
                                   title.c_str(),
                                   m_detector->nPixels().X(),
                                   -0.5,
                                   m_detector->nPixels().X() - 0.5,
                                   reference->nPixels().X(),
                                   -0.5,
                                   reference->nPixels().X() - 0.5);
    title = m_detector->getName() + ": 2D correlation Y (local);y [px];y_{ref} [px];events";
    correlationY2Dlocal = new TH2F("correlationY_2Dlocal",
                                   title.c_str(),
                                   m_detector->nPixels().Y(),
                                   -0.5,
                                   m_detector->nPixels().Y() - 0.5,
                                   reference->nPixels().Y(),
                                   -0.5,
                                   reference->nPixels().Y() - 0.5);
    title = m_detector->getName() + ": correlation col to col;col [px];col_{ref} [px];events";
    correlationColCol_px = new TH2F("correlationColCol_px",
                                    title.c_str(),
                                    m_detector->nPixels().X(),
                                    -0.5,
                                    m_detector->nPixels().X() - 0.5,
                                    reference->nPixels().X(),
                                    -0.5,
                                    reference->nPixels().X() - 0.5);
    title = m_detector->getName() + ": correlation col to row;col [px];row_{ref} [px];events";
    correlationColRow_px = new TH2F("correlationColRow_px",
                                    title.c_str(),
                                    m_detector->nPixels().X(),
                                    -0.5,
                                    m_detector->nPixels().X() - 0.5,
                                    reference->nPixels().Y(),
                                    -0.5,
                                    reference->nPixels().Y() - 0.5);
    title = m_detector->getName() + ": correlation row to col;row [px];col_{ref} [px];events";
    correlationRowCol_px = new TH2F("correlationRowCol_px",
                                    title.c_str(),
                                    m_detector->nPixels().Y(),
                                    -0.5,
                                    m_detector->nPixels().Y() - 0.5,
                                    reference->nPixels().X(),
                                    -0.5,
                                    reference->nPixels().X() - 0.5);
    title = m_detector->getName() + ": correlation row to row;row [px];row_{ref} [px];events";
    correlationRowRow_px = new TH2F("correlationRowRow_px",
                                    title.c_str(),
                                    m_detector->nPixels().Y(),
                                    -0.5,
                                    m_detector->nPixels().Y() - 0.5,
                                    reference->nPixels().Y(),
                                    -0.5,
                                    reference->nPixels().Y() - 0.5);

    // the following 2D histogramms have more coarse binning
    nbins_global_2D = nbins_global / 10;

    title = m_detector->getName() + ": 2D correlation X (global);x [mm];x_{ref} [mm];events";
    correlationX2D = new TH2F("correlationX_2D",
                              title.c_str(),
                              nbins_global_2D,
                              -1.0 * range_abs - (range_abs / nbins_global_2D),
                              range_abs - (range_abs / nbins_global_2D),
                              nbins_global_2D,
                              -1.0 * range_abs - (range_abs / nbins_global_2D),
                              range_abs - (range_abs / nbins_global_2D));
    title = m_detector->getName() + ": 2D correlation Y (global);y [mm];y_{ref} [mm];events";
    correlationY2D = new TH2F("correlationY_2D",
                              title.c_str(),
                              nbins_global_2D,
                              -1.0 * range_abs - (range_abs / nbins_global_2D),
                              range_abs - (range_abs / nbins_global_2D),
                              nbins_global_2D,
                              -1.0 * range_abs - (range_abs / nbins_global_2D),
                              range_abs - (range_abs / nbins_global_2D));

    title = m_detector->getName() + ": 2D cross-correlation X/Y (global);x [mm];y_{ref} [mm];events";
    correlationXY2D = new TH2F("correlationXY_2D",
                               title.c_str(),
                               nbins_global_2D,
                               -1.0 * range_abs - (range_abs / nbins_global_2D),
                               range_abs - (range_abs / nbins_global_2D),
                               nbins_global_2D,
                               -1.0 * range_abs - (range_abs / nbins_global_2D),
                               range_abs - (range_abs / nbins_global_2D));
    title = m_detector->getName() + ": 2D cross-correlation Y/X (global);y [mm];x_{ref} [mm];events";
    correlationYX2D = new TH2F("correlationYX_2D",
                               title.c_str(),
                               nbins_global_2D,
                               -1.0 * range_abs - (range_abs / nbins_global_2D),
                               range_abs - (range_abs / nbins_global_2D),
                               nbins_global_2D,
                               -1.0 * range_abs - (range_abs / nbins_global_2D),
                               range_abs - (range_abs / nbins_global_2D));

    // vs trigger number to check for correlation loss during the run
    title = m_detector->getName() + ": correlation X vs corry event trigger ID;corry event trigger ID;x_{ref}-x[mm]";
    correlationXVsTrigger = new TH2F("correlationXVsTrigger",
                                     title.c_str(),
                                     trigger_max / 100,
                                     0,
                                     trigger_max,
                                     nbins_global_2D,
                                     -1.0 * range_abs - (range_abs / nbins_global_2D),
                                     range_abs - (range_abs / nbins_global_2D));
    title = m_detector->getName() + ": correlation Y vs corry event trigger ID;corry event trigger ID;y_{ref}-y[mm]";
    correlationYVsTrigger = new TH2F("correlationYVsTrigger",
                                     title.c_str(),
                                     trigger_max / 100,
                                     0,
                                     trigger_max,
                                     nbins_global_2D,
                                     -1.0 * range_abs - (range_abs / nbins_global_2D),
                                     range_abs - (range_abs / nbins_global_2D));
    title = m_detector->getName() + ": correlation XY vs corry event trigger ID;corry event trigger ID;y_{ref}-x[mm]";
    correlationXYVsTrigger = new TH2F("correlationXYVsTrigger",
                                      title.c_str(),
                                      trigger_max / 100,
                                      0,
                                      trigger_max,
                                      nbins_global_2D,
                                      -1.0 * range_abs - (range_abs / nbins_global_2D),
                                      range_abs - (range_abs / nbins_global_2D));
    title = m_detector->getName() + ": correlation YX vs corry event trigger ID;corry event trigger ID;x_{ref}-y[mm]";
    correlationYXVsTrigger = new TH2F("correlationYXVsTrigger",
                                      title.c_str(),
                                      trigger_max / 100,
                                      0,
                                      trigger_max,
                                      nbins_global_2D,
                                      -1.0 * range_abs - (range_abs / nbins_global_2D),
                                      range_abs - (range_abs / nbins_global_2D));

    // Timing plots
    title = m_detector->getName() + ": event time;t [s];events";
    eventTimes = new TH1F("eventTimes", title.c_str(), 3000000, -1e-5, 300 - 1e-5);

    // TimerSignal plots
    title = m_detector->getName() + "Reference pixel time stamp - TimerSignal time stamp;t_{ref}-t [ns];events";
    correlationTimerSignalTime_px = new TH1F("correlationTimerSignalTime_px",
                                             title.c_str(),
                                             static_cast<int>(2. * time_cut_ / time_binning_),
                                             -1 * time_cut_ - time_binning_ / 2.,
                                             time_cut_ - time_binning_ / 2.);

    title = m_detector->getName() + ": TimerSignal event time;t [s];events";
    eventTimesTimerSignal = new TH1F("eventTimesTimerSignal", title.c_str(), 3000000, -1e-5, 300 - 1e-5);

    // Correlation trend vs event trigger ID (= l1idC for EventLoaderMALTA, l1id with use_l1id = true),
    // like OnlineMonitor's "Corr Trends": one entry per event, mean of the reference clusters minus mean
    // of this plane's clusters. The x axis starts at 0, extends automatically and is rebinned so it never
    // has more than trend_nbins bins. Not booked for the reference plane (always 0 there).
    if(m_detector->getName() != reference->getName()) {
        getROOTDirectory()->cd();
        title = m_detector->getName() + ": correlation X trend (mean per event);event trigger ID (l1idC for MALTA);<x_{" +
                reference->getName() + "}> - <x_{" + m_detector->getName() + "}> [mm]";
        correlationTrendX = new TProfile("correlationTrendX", title.c_str(), trend_nbins_, 0, trend_nbins_);
        correlationTrendX->SetCanExtend(TH1::kAllAxes);
        title = m_detector->getName() + ": correlation Y trend (mean per event);event trigger ID (l1idC for MALTA);<y_{" +
                reference->getName() + "}> - <y_{" + m_detector->getName() + "}> [mm]";
        correlationTrendY = new TProfile("correlationTrendY", title.c_str(), trend_nbins_, 0, trend_nbins_);
        correlationTrendY->SetCanExtend(TH1::kAllAxes);
    }
}

void Correlations::fillCorrelationTrend(uint32_t trigger_id,
                                        const ClusterVector& clusters,
                                        const ClusterVector& referenceClusters) {
    if(referenceClusters.empty()) {
        return;
    }

    // Reference plane: mean position and mean time of all its clusters
    double xRef = 0., yRef = 0., tRef = 0.;
    for(auto& refCluster : referenceClusters) {
        xRef += refCluster->global().x();
        yRef += refCluster->global().y();
        tRef += refCluster->timestamp();
    }
    auto nRef = static_cast<double>(referenceClusters.size());
    xRef /= nRef;
    yRef /= nRef;
    tRef /= nRef;

    // This plane: same selection as the correlation plots -- inside the ROI and, with do_time_cut,
    // within time_cut of the reference (here: of the mean reference cluster time)
    double x = 0., y = 0.;
    int n = 0;
    for(auto& cluster : clusters) {
        if(!m_detector->isWithinROI(cluster.get())) {
            continue;
        }
        if(do_time_cut_ && std::abs(tRef - cluster->timestamp()) >= time_cut_) {
            continue;
        }
        x += cluster->global().x();
        y += cluster->global().y();
        n++;
    }
    if(n == 0) {
        return;
    }

    auto id = static_cast<double>(trigger_id);
    correlationTrendX->Fill(id, xRef - x / n);
    correlationTrendY->Fill(id, yRef - y / n);

    // Keep the number of bins bounded: SetCanExtend doubles the range (and the bin count) when a trigger
    // ID beyond the axis arrives, so the bin count is always trend_nbins * 2^k; merge it back to
    // trend_nbins (same as OnlineMonitor). RebinX with a non-divisor would move the last bins to the
    // overflow, hence the divisibility check.
    for(auto* p : {correlationTrendX, correlationTrendY}) {
        int nbins = p->GetNbinsX();
        if(nbins > trend_nbins_ && nbins % trend_nbins_ == 0) {
            p->RebinX(nbins / trend_nbins_);
        }
    }
}

void Correlations::bookAuxiliaryHistograms() {
    // TimerSignal plots
    std::string title = m_detector->getName() + "Reference pixel time stamp - TimerSignal time stamp;t_{ref}-t [ns];events";
    correlationTimerSignalTime_px = new TH1F("correlationTimerSignalTime_px",
                                             title.c_str(),
                                             static_cast<int>(2. * time_cut_ / time_binning_),
                                             -1 * time_cut_ - time_binning_ / 2.,
                                             time_cut_ - time_binning_ / 2.);
    title = m_detector->getName() + ": TimerSignal event time;t [s];events";
    eventTimesTimerSignal = new TH1F("eventTimesTimerSignal", title.c_str(), 3000000, -1e-5, 300 - 1e-5);

    if(corr_vs_time_) {
        if((time_cut_ / time_binning_) > 1e3)
            LOG(WARNING) << "Very large 2D histograms are created with ((2 * time_cut_ / time_binning_ * 3e3) ="
                         << (2 * time_cut_ / time_binning_ * 3e3)
                         << ") bins. This might lead to crashes if limited memory is available.";
        title = m_detector->getName() +
                "Reference pixel time stamp - timer signal timestamp over time;t [s];t_{ref}-t [ns];events";
        correlationTimerSignalTimeOverTime_px = new TH2F("correlationTimerSignalTimeOverTime_px",
                                                         title.c_str(),
                                                         3e3,
                                                         -0.5,
                                                         3e3 - 0.5,
                                                         static_cast<int>(2. * time_cut_ / time_binning_),
                                                         -1 * time_cut_ - time_binning_ / 2.,
                                                         time_cut_ - time_binning_ / 2.);
    }
}
