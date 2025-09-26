/**
 * @file
 * @brief Implementation of module EventLoaderTimepix4
 * For now using code from the Kepler TPX4 data decoder
 *
 * @copyright Copyright (c) 2017-2022 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "EventLoaderTimepix4.h"

#include <bitset>
#include <cmath>
#include <dirent.h>
#include <fstream>
#include <sstream>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string>

using namespace corryvreckan;
using namespace std;

EventLoaderTimepix4::EventLoaderTimepix4(Configuration& config, std::shared_ptr<Detector> detector)
    : Module(config, detector), m_detector(detector), m_currentEvent(0) {
    config_.setDefault<size_t>("buffer_depth", 10000);
    config_.setDefault<double>("ref_clock_frequency", 40.08);
    config_.setDefault<bool>("calculate_VCO", false);
    config_.setDefault<uint16_t>("VCO_min_hit", 1000);
    config_.setDefault<uint16_t>("offset_par", 2);

    m_buffer_depth = config_.get<size_t>("buffer_depth");

    // Take input directory from global parameters
    m_inputDirectory = config_.getPath("input_directory");
    m_inputPath = config_.getPath("input_directory");
    ref_clock_frequency_ = config_.get<double>("ref_clock_frequency");
    VCO_min_hit_ = config_.get<uint16_t>("VCO_min_hit");
    calculate_VCO_ = config_.get<bool>("calculate_VCO");

    // calibration and correction paths
    if(config_.has("VCO_calibration_path")) {
        LOG(STATUS) << "Loading VCO calibration";
        VCOCalibPath_ = config_.getPath("VCO_calibration_path");
        VCOCorr_ = true;
    }

    if(config_.has("timewalk_correction_path")) {
        LOG(STATUS) << "Loading Timewalk correction";
        TimeWalkCorrectionPath_ = config_.getPath("timewalk_correction_path");
        offset_par_ = config_.get<uint16_t>("offset_par");
        twCorr_ = true;
    }
}

void EventLoaderTimepix4::initialize() {

    if(m_buffer_depth < 1) {
        throw InvalidValueError(config_, "buffer_depth", "Buffer depth must be larger than 0.");
    }

    // File structure is RunX/ChipID/files.dat
    // What is given is the path to the run from which the corresponding chips get chosen

    // Open the root directory
    if(exists(m_inputPath) && is_directory(m_inputPath)) {
        LOG(TRACE) << "Found directory " << m_inputPath;
    } else
        throw ModuleError("Directory " + std::string(m_inputPath) + " does not exist");

    // Buffer for file names:
    std::vector<std::string> detector_files;

    // fill the buffer with the data files
    for(const auto& fentry : std::filesystem::directory_iterator(m_inputPath)) {
        // due to the file format, non directories can be skipped for this
        if(!is_directory(fentry))
            continue;
        // if the directory is not of the correct detector name described in the geo then it can also be skipped.
        if(fentry.path().filename() != m_detector->getName())
            continue;
        // otherwise enter the directory and read in the data
        for(const auto& tpxDataPath : std::filesystem::directory_iterator(fentry)) {
            // Check if file has extension .dat if so this will be read, otherwise not
            if(tpxDataPath.path().extension() == ".dat") {
                LOG(DEBUG) << "Enqueuing data file for " << m_detector->getName() << " : " << tpxDataPath.path();
                LOG(DEBUG) << "Detector " << m_detector->getName() << " has an offset of " << m_detector->timeOffset()
                           << " ns";
                detector_files.push_back(tpxDataPath.path());
            }
        }
    }

    // Check that we have files for this detector and sort them correctly:
    if(detector_files.empty()) {
        throw ModuleError("No data file found for detector " + m_detector->getName() + " in input directory " +
                          m_inputDirectory);
    }

    // Sort all files by extracting the "serial number" from the file name while ignoring the timestamp:
    std::sort(detector_files.begin(), detector_files.end(), [](std::string a, std::string b) {
        auto get_serial = [](std::string name) {
            const auto pos1 = name.find_last_of('-');
            const auto pos2 = name.find_last_of('.');
            return name.substr(pos1 + 1, pos2 - pos1 - 1);
        };
        return std::stoi(get_serial(a)) < std::stoi(get_serial(b));
    });

    TDirectory* baseDir = gDirectory;

    // Open them:
    for(auto& filename : detector_files) {

        auto new_file = std::make_unique<std::ifstream>(filename);
        if(new_file->is_open()) {
            LOG(INFO) << "Opened data file for " << m_detector->getName() << ": " << filename;

            // if VCO correction is enabled
            if(VCOCorr_) {
                // checking if the folder contains a correct calib for the corresponding detector file
                loadVCOCalibration(VCOCalibPath_);
                LOG(INFO) << "Found VCO calibration for " << m_detector->getName();
            }

            // if timewalk correction is enabled
            if(twCorr_) {
                loadTimeWalkCorrection(TimeWalkCorrectionPath_);
                LOG(INFO) << "Found timewalk correction for " << m_detector->getName();
            }

            // The header is repeated in every new data file, thus skip it for all.
            uint64_t headerID;
            if(!new_file->read(reinterpret_cast<char*>(&headerID), sizeof headerID)) {
                throw ModuleError("Cannot read header ID for " + m_detector->getName() + " in file " + filename);
            }
            LOG(TRACE) << "Header ID: \"" << headerID << "\"";
            // comparing 8 byte header with headerID of the file, should be
            //     S  P  I  D  R  4\0\0
            // 0x 34 52 44 49 50 53
            if(headerID != 0x345244495053) {
                throw ModuleError("Incorrect header ID for " + m_detector->getName() + " in file " + filename + ": " +
                                  std::to_string(headerID));
            }

            // Store the file in the data vector:
            m_files.push_back(std::move(new_file));
        } else {
            throw ModuleError("Could not open data file " + filename);
        }
    }

    // Set the file iterator to the first file for every detector:
    m_file_iterator = m_files.begin();

    // moving to base directory for root plot generation
    baseDir->cd();

    // Make debugging plots
    // Hit time (in s)
    std::string title = m_detector->getName() + " hitTime; time [s]; # entries";
    hHitTime = new TH1F("hitTime", title.c_str(), 1000, -0.5, 999.5);

    // Hit map
    title = m_detector->getName() + " Hit map;x [px];y [px];# entries";
    hHitMap = new TH2F("hitMap",
                       title.c_str(),
                       m_detector->nPixels().X(),
                       -0.5,
                       m_detector->nPixels().X() - 0.5,
                       m_detector->nPixels().Y(),
                       -0.5,
                       m_detector->nPixels().Y() - 0.5);

    // ToA
    title = m_detector->getName() + " RawToA; ToA; # entries";
    hRawToA = new TH1F("RawToA", title.c_str(), 1 << 16, -0.5, (1 << 16) - 0.5);
    title = m_detector->getName() + " RawExtendedToA; Raw Extended ToA [~25 ns]; # entries";
    hRawExtendedToA = new TH1F("RawExtendedToA", title.c_str(), 1000, 0, 1E10);
    title = m_detector->getName() + " RawFullToA; Raw Full ToA [~195 ps]; # entries";
    hRawFullToA = new TH1F("RawFullToA", title.c_str(), 1000, 0, 1E12);

    // fToA
    title = m_detector->getName() + " fToA_rise; fToA_rise; # entries";
    hFToARise = new TH1F("fToA_rise", title.c_str(), 1 << 5, -0.5, (1 << 5) - 0.5);
    title = m_detector->getName() + " fToA_fall; fToA_fall; # entries";
    hFToAFall = new TH1F("fToA_fall", title.c_str(), 1 << 5, -0.5, (1 << 5) - 0.5);

    // ufToA
    title = m_detector->getName() + " ufToA_stop; ufToA_stop; # entries";
    hUfToAStop = new TH1F("ufToA_stop", title.c_str(), 1 << 4, -0.5, (1 << 4) - 0.5);
    title = m_detector->getName() + " ufToA_start; ufToA_start; # entries";
    hUfToAStart = new TH1F("ufToA_start", title.c_str(), 1 << 4, -0.5, (1 << 4) - 0.5);

    // ToT
    title = m_detector->getName() + " rawToT; Raw ToT [~25 ns]; # entries";
    hRawToT = new TH1F("rawToT", title.c_str(), 1000, -0.5, 999.5);
    title = m_detector->getName() + " rawFullToT; Raw Full ToT [~195 ps]; # entries";
    hRawFullToT = new TH1F("rawFullToT", title.c_str(), 1000, -0.5, 99999.5);
    title = m_detector->getName() + " ToT; ToT [ns]; # entries";
    hToT = new TH1F("ToT", title.c_str(), 1000, -0.5, 99999.5 * 1 / (8 * 16 * ref_clock_frequency_ * 1E-3));

    // Pixel Pileup
    title = m_detector->getName() + " PileUp; Pileup; # entries";
    hPileUp = new TH1F("PileUp", title.c_str(), 2, -0.5, 1.5);

    // Extended uftoa
    title = m_detector->getName() + " extended_ufToA; extended_ufToA; # entries";
    hExtendedUfToA = new TH1F("extended_ufToA", title.c_str(), 1 << 8, -0.5, (1 << 8) - 0.5);

    // Digital Pixel Version of the above histograms

    // time
    title = m_detector->getName() + " DigitalHitTime; digTime [s]; # entries";
    hDigitalHitTime = new TH1F("DigitalHitTime", title.c_str(), 1000, -0.5, 999.5);

    // Hit map
    title = m_detector->getName() + " DigitalHitMap;x [px];y [px];# entries";
    hDigitalHitMap = new TH2F("DigitalhitMap",
                              title.c_str(),
                              m_detector->nPixels().X(),
                              -0.5,
                              m_detector->nPixels().X() - 0.5,
                              m_detector->nPixels().Y(),
                              -0.5,
                              m_detector->nPixels().Y() - 0.5);

    // ToA
    title = m_detector->getName() + " DigitalRawToA; ToA; # entries";
    hDigitalRawToA = new TH1F("DigitalRawToA", title.c_str(), 1 << 16, -0.5, (1 << 16) - 0.5);
    title = m_detector->getName() + " DigitalRawExtendedToA; Raw Extended ToA [25 ns]; # entries";
    hDigitalRawExtendedToA = new TH1F("DigitalRawExtendedToA", title.c_str(), 1000, 0, 1E10);
    title = m_detector->getName() + " DigitalRawFullToA; Raw Full ToA [~195 ps]; # entries";
    hDigitalRawFullToA = new TH1F("DigitalRawFullToA", title.c_str(), 1000, 0, 1E12);

    // fToA
    title = m_detector->getName() + " DigitalfToA_rise; fToA_rise; # entries";
    hDigitalFToARise = new TH1F("DigitalfToA_rise", title.c_str(), 1 << 5, -0.5, (1 << 5) - 0.5);
    title = m_detector->getName() + " DigitalfToA_fall; fToA_fall; # entries";
    hDigitalFToAFall = new TH1F("DigitalfToA_fall", title.c_str(), 1 << 5, -0.5, (1 << 5) - 0.5);

    // ufToA
    title = m_detector->getName() + " DigitalufToA_stop; ufToA_stop; # entries";
    hDigitalUfToAStop = new TH1F("DigitalufToA_stop", title.c_str(), 1 << 4, -0.5, (1 << 4) - 0.5);
    title = m_detector->getName() + " DigitalufToA_start; ufToA_start; # entries";
    hDigitalUfToAStart = new TH1F("DigitalufToA_start", title.c_str(), 1 << 4, -0.5, (1 << 4) - 0.5);

    // ToT
    title = m_detector->getName() + " DigitalrawToT; Raw ToT [25 ns]; # entries";
    hDigitalRawToT = new TH1F("DigitalrawToT", title.c_str(), 1000, -0.5, 999.5);
    title = m_detector->getName() + " DigitalrawFullToT; Raw Full ToT [~195 ps]; # entries";
    hDigitalRawFullToT = new TH1F("DigitalrawFullToT", title.c_str(), 1000, -0.5, 99999.5);
    title = m_detector->getName() + " DigitalToT; ToT [ns]; # entries";
    hDigitalToT = new TH1F("DigitalToT", title.c_str(), 1000, -0.5, 99999.5 * 1 / (8 * 640e-3));

    // Pixel Pileup
    title = m_detector->getName() + " DigitalPileUp; Pileup; # entries";
    hDigitalPileUp = new TH1F("DigitalPileUp", title.c_str(), 2, -0.5, 1.5);

    // Extended uftoa
    title = m_detector->getName() + " digital_extended_ufToA; extended_ufToA; # entries";
    hDigitalExtendedUfToA = new TH1F("digital_extended_ufToA", title.c_str(), 1 << 8, -0.5, (1 << 8) - 0.5);
}

StatusCode EventLoaderTimepix4::run(const std::shared_ptr<Clipboard>& clipboard) {

    // This will loop through each timepix4 registered, and load data from each of them. This can
    // be done in one of two ways: by taking all data in the time interval (t,t+delta), or by
    // loading a fixed number of pixels (ie. 2000 at a time)

    // Check if event frame is defined:
    auto event = clipboard->getEvent();

    LOG(TRACE) << "== New event";

    // If all files for this detector have been read, end the run:
    if(eof_reached) {
        return StatusCode::Failure;
    }

    // Make a new container for the data
    PixelVector deviceData;

    // Load the next chunk of data
    bool data = loadData(clipboard, deviceData);

    // If data was loaded then put it on the clipboard
    if(data) {
        LOG(DEBUG) << "Loaded " << deviceData.size() << " pixels for device " << m_detector->getName();
        clipboard->putData(deviceData, m_detector->getName());
    }

    // Otherwise tell event loop to keep running
    LOG_PROGRESS(DEBUG, "tpx4_loader") << "Current time: " << Units::display(event->start(), {"s", "ms", "us", "ns"});

    return StatusCode::Success;
}

bool EventLoaderTimepix4::decodeNextWord() {
    std::string detectorID = m_detector->getName();

    // Clearing databuffer off data from previous word.
    m_dataBuffer.clear();

    LOG(DEBUG) << "Starting word decoding";
    // Check if current file is at its end and move to other one
    if((*m_file_iterator)->eof()) {
        LOG(TRACE) << "Reached eof for file " << m_fIndex;
        std::tie(m_fIndex, m_file_iterator) = switchHalf(m_fIndex, m_file_iterator);
        // If that file also has reached eof then stop here
        if((*m_file_iterator)->eof()) {
            LOG(INFO) << "EOF for all files of " << detectorID;
            eof_reached = true;
            return false;
        }
        LOG(INFO) << "Continuing to read other half for " << detectorID;
    }

    // Now read the data packets.
    uint64_t header = 0;

    // If we can't read data anymore, jump to begin of loop:
    if(!m_files[m_fIndex]->read(reinterpret_cast<char*>(&header), sizeof header)) {
        LOG(INFO) << "No more data in current file for " << detectorID;
        return true;
    }

    LOG(TRACE) << "0x" << hex << header << dec << " - " << header;
    // decode the header to identify what type/size of data is in the following packages
    auto [groupID, encoding, contentID, streamID, contentSize] = decode_header(header);
    LOG(DEBUG) << "Group ID " << groupID;
    LOG(DEBUG) << "Content Encoding " << encoding;
    LOG(DEBUG) << "Content ID " << contentID;
    LOG(DEBUG) << "Stream ID " << streamID;
    LOG(DEBUG) << "Content size " << contentSize;

    // assigning buffer size according to header information
    contentSize = contentSize << 3; // multiplying by 8
    if(m_dataBuffer.size() * 8 < contentSize) {
        m_dataBuffer.resize(contentSize / 8);
    }

    // Group id 0x7 is undefined non SPIDR user data added via RC or information such as digital pixel locations
    if(groupID == 0x7) {
        LOG(TRACE) << "Found user defined data";
        if(!(m_files[m_fIndex])->read(reinterpret_cast<char*>(m_dataBuffer.data()), contentSize)) {
            LOG(INFO) << "No more data in current file for " << detectorID;
            return true;
        }
        // Plaintext storing of which pixels are digital pixels
        if(contentID == 0xc) {
            LOG(TRACE) << "Reading digital pixel cleartext information";
            std::string text(reinterpret_cast<char*>(m_dataBuffer.data()), contentSize);
            std::stringstream iss(text);
            std::string line;
            while(std::getline(iss, line)) {
                // removing null character present at the end of the line used for byte padding
                while(!line.empty() && line.back() == '\0') {
                    line.pop_back();
                }
                if(line.empty())
                    continue;
                LOG(DEBUG) << "Digital pixel line: " << line;
                std::stringstream iss2 = std::stringstream(line);
                uint32_t input, col, row;
                if(!(iss2 >> input) || input > 3)
                    LOG(ERROR) << "Invalid digital pixel input ";
                while(iss2 >> col >> row) {
                    uint32_t colRow = (col << 9) | row;
                    auto it = std::find(m_digColRow[input].begin(), m_digColRow[input].end(), colRow);
                    if(it == m_digColRow[input].end()) {
                        m_digColRow[input].push_back(colRow);
                    }
                }
            }
            LOG(INFO) << "Found the following amount of digital pixels";
            for(uint16_t i = 0; i < 4; i++) {
                LOG(INFO) << "Input line " << i << " = " << m_digColRow[i].size();
                for(uint16_t j = 0; j < m_digColRow[i].size(); j++) {
                    LOG(INFO) << "Column " << (m_digColRow[i][j] >> 9) << " | Row " << (m_digColRow[i][j] & 0x1FF);
                }
            }
        } else {
            LOG(TRACE) << "User information, skipping!";
        }
    }
    // Group id 0x0 is timepix4 data (actual pixel/heartbeat data)
    else if(groupID == 0x0) {
        LOG(DEBUG) << "Found timepix4 data";
        if(encoding == 0b00) { // this should really never fail unless something is weird with the tpx4

            // reading data into newly sized buffer according to previous header content size
            if(!(m_files[m_fIndex])->read(reinterpret_cast<char*>(m_dataBuffer.data()), contentSize)) {
                LOG(INFO) << "No more data in current file for " << detectorID;
                return true;
            }
            LOG(DEBUG) << "Found " << m_dataBuffer.size() << " data packets." << std::endl;

            // beginning of decoding of the packages corresponding to the header
            for(unsigned long i = 0; i < m_dataBuffer.size(); i++) {
                m_dataPacket = m_dataBuffer[i];
                if(decodePacket(m_dataPacket)) {
                    LOG(TRACE) << "Found pixel data!";
                    if(!m_unsynced[m_fIndex]) {
                        uint64_t ext_uftoa = (m_ftoa_rise << 3) + (m_uftoa_start - m_uftoa_stop);

                        // super pixel column and row parameters for VCO corrections

                        // Known issue of TPX4 data where sometimes 0 tot hits get registered, these should be ignored.
                        if(m_tot == 0) {
                            continue;
                        }
                        long double time =
                            static_cast<long double>(m_fullToa) * 1 / (8 * 16 * ref_clock_frequency_ * 1E-3); // time in ns
                        double ToT =
                            static_cast<double>(m_fullTot) * 1 / (8 * 16 * ref_clock_frequency_ * 1E-3); // tot in ns
                        time = offsetCorrectedTime(time);

                        // correction for VCO frequency
                        if(VCOCorr_) {
                            LOG(DEBUG) << "Performing VCO time correction";
                            time = VCOCorrectedTime(time, m_ftoa_rise, sp_col_, sp_row_);
                        }

                        // correction for timewalk
                        if(twCorr_ && w_tw_params_[m_detector->getName()]) {
                            LOG(DEBUG) << "Performing timewalk correction";
                            LOG(TRACE) << "Before correction " << time;
                            time = twCorrectedTime(time, ToT, m_col, m_row);
                            LOG(TRACE) << "After correction " << time;
                        }

                        // Filtering out digital pixel data into their own triggers
                        bool digCompare = false;
                        for(uint16_t dig_input = 0; dig_input < 4; dig_input++) {
                            for(const auto& digColRow : m_digColRow[dig_input]) {
                                digCompare = (digColRow == m_colRow);
                                if(digCompare) {
                                    // correction for VCO frequency
                                    if(VCOCorr_) {
                                        LOG(DEBUG) << "Performing VCO time correction";
                                        time = VCOCorrectedTime(time, m_ftoa_rise, sp_col_, sp_row_);
                                    }

                                    auto trig = std::make_shared<TimerSignal>(detectorID, time, TimerType::TRIGGER);
                                    std::string tag = "DigitalPixel_c" + std::to_string(m_col) + "_r" +
                                                      std::to_string(m_row) + "_" + m_detector->getName();
                                    trig->setTag(tag);
                                    sorted_triggers_.push(trig);
                                    hDigitalHitTime->Fill(static_cast<double>(Units::convert(time, "s")));
                                    hDigitalHitMap->Fill(m_col, m_row);
                                    hDigitalRawToT->Fill(static_cast<double>(m_tot));
                                    hDigitalRawFullToT->Fill(static_cast<double>(m_fullTot));
                                    hDigitalToT->Fill(ToT);
                                    hDigitalRawToA->Fill(m_toa);
                                    hDigitalRawExtendedToA->Fill(static_cast<double>(m_ext_toa));
                                    hDigitalRawFullToA->Fill(static_cast<double>(m_fullToa));
                                    hDigitalFToAFall->Fill(static_cast<double>(m_ftoa_fall));
                                    hDigitalFToARise->Fill(static_cast<double>(m_ftoa_rise));
                                    hDigitalUfToAStart->Fill(static_cast<double>(m_uftoa_start));
                                    hDigitalUfToAStop->Fill(static_cast<double>(m_uftoa_stop));
                                    hDigitalPileUp->Fill(static_cast<double>(m_pileup));
                                    hDigitalExtendedUfToA->Fill(static_cast<double>(ext_uftoa));
                                    LOG(DEBUG)
                                        << "Pixel data from digital pixel array to be added to detector trigger data!";
                                    break;
                                }
                            }
                            if(digCompare)
                                break;
                        }
                        if(!digCompare) {
                            auto pixel =
                                std::make_shared<Pixel>(detectorID, m_col, m_row, static_cast<int>(m_fullTot), ToT, time);
                            pixel->setCharge(ToT);
                            sorted_pixels_.push(pixel);
                            hits_++;

                            // Filling of histograms
                            hHitMap->Fill(m_col, m_row);
                            hHitTime->Fill(static_cast<double>(Units::convert(time, "s")));

                            hRawToT->Fill(static_cast<double>(m_tot));
                            hRawFullToT->Fill(static_cast<double>(m_fullTot));
                            hToT->Fill(ToT);

                            hRawToA->Fill(m_toa);
                            hRawExtendedToA->Fill(static_cast<double>(m_ext_toa));
                            hRawFullToA->Fill(static_cast<double>(m_fullToa));

                            hFToAFall->Fill(static_cast<double>(m_ftoa_fall));
                            hFToARise->Fill(static_cast<double>(m_ftoa_rise));
                            hUfToAStart->Fill(static_cast<double>(m_uftoa_start));
                            hUfToAStop->Fill(static_cast<double>(m_uftoa_stop));

                            hPileUp->Fill(static_cast<double>(m_pileup));

                            hExtendedUfToA->Fill(static_cast<double>(ext_uftoa));
                        }
                        if(calculate_VCO_) {
                            std::pair<std::string, uint32_t> vcoID = std::make_pair(m_detector->getName(), sp_colRow_);
                            if(ext_uftoa >= 8 && ext_uftoa < 120) {
                                uftoa_bins_8_120_sp_[vcoID]++;
                            }
                            uftoa_bins_all_sp_[vcoID]++;
                        }
                    }

                } else {
                    LOG(TRACE) << "Found heartbeat data!";
                    m_hbDataBuffer.push_back(m_hbData);
                }
            }
        } else {
            LOG(ERROR) << "Pixel encoding wrong, this should NOT happen! Expected 0b00, received " << encoding;
        }
    }

    // there are also other data types, temperature sensor etc. but I don't care about those for now.
    else {
        if(!m_files[m_fIndex]->read(reinterpret_cast<char*>(m_dataBuffer.data()), contentSize)) {
            LOG(INFO) << "No more data in current file for " << detectorID;
            return true;
        }
        LOG(DEBUG) << "Other type of data, ignored for now";
    }
    LOG(DEBUG) << "Finished reading event from file " << m_fIndex;

    // for synchronization of the two chip halves I read in each side packet by packet switching after each read until that
    // file has reached t0 then I switch to the other file until both have reached the t0 for synchronization once t0 has
    // been reached I switch the read in method such that I read in the file which has events that are earlier in time this
    // reduces the required buffer size for time matching of the two halves later down the line
    LOG(TRACE) << "Sync check " << m_unsynced[0] << " | " << m_unsynced[1];
    if(!m_unsynced[0] && !m_unsynced[1]) {
        if(m_packetTime[0] >= m_packetTime[1] && m_fIndex == 0) {
            std::tie(m_fIndex, m_file_iterator) = switchHalf(m_fIndex, m_file_iterator);
            LOG(TRACE) << "Switching to file 1";
        } else if(m_packetTime[0] <= m_packetTime[1] && m_fIndex == 1) {
            std::tie(m_fIndex, m_file_iterator) = switchHalf(m_fIndex, m_file_iterator);
            LOG(TRACE) << "Switching to file 0";
        }
        LOG(DEBUG) << "File 0 timer " << m_packetTime[0] << " || File 1 timer " << m_packetTime[1];
    } else {
        LOG(TRACE) << "Switching to file " << !m_fIndex;
        std::tie(m_fIndex, m_file_iterator) = switchHalf(m_fIndex, m_file_iterator);
    }
    return true;
}

// decoding the binary data into sensible values
bool EventLoaderTimepix4::decodePacket(uint64_t dataPacket) {
    uint64_t top = (dataPacket >> 63) & 0x1;
    uint64_t header = (dataPacket >> 55) & 0xFF;
    m_oldbeat = m_hbData.time;
    if(header > 0xDF) { // heartbeat/t0 data
        switch(header) {
        case ctrl_heartbeat:
            m_hbData.bufferID = m_hbIndex;
            m_hbData.time = dataPacket & 0x7FFFFFFFFFFFFF;
            m_hbIndex++;
            m_packetTime[m_fIndex] = m_hbData.time;
            if(m_hbData.time < m_oldbeat) {
                LOG(DEBUG) << "1) Previous heartbeat data is below current heartbeat data (hex) || new/old " << hex
                           << m_hbData.time << "/" << hex << m_oldbeat;
                LOG(DEBUG) << "2) Previous heartbeat data is below current heartbeat data (dec) || new/old " << m_hbData.time
                           << "/" << m_oldbeat;
            }
            break;
        case t0_sync:
            // in case the signal is the t0 sync signal the timestamp will be updated with the t0 which should be 0
            // in addition the corresponding chip half will be considered synchronized from then on
            if(m_unsynced[m_fIndex] == false)
                LOG(ERROR) << "Found multiple t0 for the same chip half! This should NOT happen";
            m_unsynced[m_fIndex] = false;
            m_packetTime[m_fIndex] = dataPacket & 0x7FFFFFFFFFFFFF;
            break;
        default:
            LOG(INFO) << "Non heartbeat/t0 header case, ignored for now";
        }
        return false;
    } else { // pixel data
        m_addr = getAddr(dataPacket);
        m_sPGroup = getSuperPixelGroup(dataPacket);
        m_sPixel = getSuperPixel(dataPacket);
        m_pixel = getPixel(dataPacket);

        m_toa = getToA(dataPacket);
        m_toa = GrayToBin(m_toa); // gray to binary conversion
        m_ftoa_rise = getFToARise(dataPacket);
        m_ftoa_fall = getFToAFall(dataPacket);
        m_tot = getToT(dataPacket);
        m_pileup = getPileUp(dataPacket);

        m_uftoa_start = UftoaStart(dataPacket); // ultra fine ToA start encoding | units of ~195 ps (1/(640*8 MHz))
        m_uftoa_stop = UftoaStop(dataPacket);   // ultra fine ToA stop encoding | units of ~195 ps (1/(640*8 MHz))

        m_ext_toa = extendToa(m_toa, m_hbData.time, m_tot);
        m_packetTime[m_fIndex] = m_ext_toa;
        m_fullTot = fullTot(m_ftoa_rise,
                            m_ftoa_fall,
                            m_uftoa_start,
                            m_uftoa_stop,
                            m_tot); // full corrected ToT | units of ~195 ps (1/(640*8 MHz))
        m_fullToa = fullToa(m_ext_toa, m_uftoa_start, m_uftoa_stop, m_ftoa_rise) +
                    toa_clkdll_correction(m_sPGroup); // rfull corrected ToA | units of ~195 ps (1/(640*8 MHz))
        m_colRow = decodeColRow(m_pixel, m_sPixel, m_sPGroup, header, top); // decodes the row and col value from the address
        m_col = m_colRow >> 9;
        m_row = m_colRow & 0x1FF;

        // every double column and every 4 rows is one super pixel (1 VCO per superpixel)
        sp_col_ = m_col >> 1;
        sp_row_ = m_row >> 2;
        sp_colRow_ = sp_col_ << 8 | sp_row_;

        LOG(TRACE) << " ";
        LOG(TRACE) << "Col " << m_col;
        LOG(TRACE) << "Row " << m_row;
        LOG(TRACE) << "tot " << m_tot;
        LOG(TRACE) << "ftoa_fall " << m_ftoa_fall;
        LOG(TRACE) << "ftoa_rise " << m_ftoa_rise;
        LOG(TRACE) << "uftoa_start " << m_uftoa_start;
        LOG(TRACE) << "uftoa_stop " << m_uftoa_stop;
        LOG(TRACE) << "toa " << m_toa;
        LOG(TRACE) << "pixel " << m_pixel;
        LOG(TRACE) << "super pixel " << m_sPixel;
        LOG(TRACE) << "fullTot " << m_fullTot;
        LOG(TRACE) << "fullToa " << m_fullToa;
        LOG(TRACE) << "Super Pixel group " << m_sPGroup;
    }
    return true;
}

// Unpack the header of the data packet. Taken from kepler
std::array<unsigned, 5> EventLoaderTimepix4::decode_header(uint64_t packet) {
    return {unsigned(0xF & (packet >> 60)),
            unsigned(0x3 & (packet >> 58)),
            unsigned(0x3FF & (packet >> 48)),
            unsigned(0x1FFF & (packet >> 32)),
            unsigned(0xFFFFFFFF & (packet >> 0))};
}

// decodes the row and column position from the address dat etc. Taken from spidr4tools
uint32_t EventLoaderTimepix4::decodeColRow(
    uint64_t pix, uint64_t sPix, uint64_t spixgrp, uint64_t header, bool top) { // taken from spidr4tools
    uint32_t col;
    uint32_t row;
    col = static_cast<uint32_t>(header << 1 | pix >> 2);
    row = static_cast<uint32_t>(spixgrp << 4 | sPix << 2 | (pix & 0x3));
    if(top) // top half counting is inverted
    {
        col = 448 - 1 - col;
        row = 512 - 1 - row;
    }
    return (col << 9) | row;
}

// switches the file iterator from one to the next
std::tuple<uint, std::vector<std::unique_ptr<std::ifstream>>::iterator>
EventLoaderTimepix4::switchHalf(uint fIndex, std::vector<std::unique_ptr<std::ifstream>>::iterator fIterator) {
    if(fIndex) {
        fIterator--;
        fIndex = 0;
        return {fIndex, fIterator};
    } else {
        fIterator++;
        fIndex = 1;
        return {fIndex, fIterator};
    }
}

// extension of the 16 bit ToA using the 64 bit heartbeat counter
uint64_t EventLoaderTimepix4::extendToa(uint64_t toa, uint64_t heartbeat, uint64_t tot) {
    // extending toa by heartbeat counter
    uint64_t extToa = toa | (heartbeat & 0xFFFFFFFFFFFF0000);

    // toa vs heartbeat for latency correction
    if(extToa + 0x8000 < heartbeat)
        extToa += 0x10000;
    else if(extToa > heartbeat + 0x8000 && toa >= 0x10000)
        extToa -= 0x10000;
    if(!tot)
        extToa++;
    return extToa;
}

// converts gray encoded bits to binary
inline uint16_t EventLoaderTimepix4::GrayToBin(uint16_t val) // taken from spidr4tools
{
    val ^= val >> 8;
    val ^= val >> 4;
    val ^= val >> 2;
    val ^= val >> 1;

    return val;
}

void EventLoaderTimepix4::fillBuffer() {
    // read data from file and fill timesorted buffer
    while(sorted_pixels_.size() < m_buffer_depth && !eof_reached) {
        //        LOG(WARNING) << "Stored data/Buffer size = " << sorted_pixels_.size() << "/" << m_buffer_depth;
        // decodeNextWord returns false when EOF is reached and true otherwise
        if(!decodeNextWord()) {
            LOG(TRACE) << "decodeNextWord returns false: reached EOF.";
            break;
        }
    }
}

// Function to load data for a given device, into the relevant container
bool EventLoaderTimepix4::loadData(const std::shared_ptr<Clipboard>& clipboard, PixelVector& devicedata) {

    std::string detectorID = m_detector->getName();
    auto event = clipboard->getEvent();

    LOG(DEBUG) << "Loading data for device " << detectorID;
    fillBuffer();

    // Now we have data buffered into the temporary storage. We will sort this by time, and then load
    // the data from one event onto it.

    while(!sorted_pixels_.empty()) {
        auto pixel = sorted_pixels_.top();

        auto position = event->getTimestampPosition(pixel->timestamp());

        if(position == Event::Position::AFTER) {
            LOG(DEBUG) << "Stopping processing event, pixel is after "
                          "event window ("
                       << Units::display(pixel->timestamp(), {"s", "us", "ns"}) << " > "
                       << Units::display(event->end(), {"s", "us", "ns"}) << ")";
            break;
        } else if(position == Event::Position::BEFORE) {
            LOG(TRACE) << "Skipping pixel, is before event window (" << Units::display(pixel->timestamp(), {"s", "us", "ns"})
                       << " < " << Units::display(event->start(), {"s", "us", "ns"}) << ")";
            sorted_pixels_.pop();
        } else {
            devicedata.push_back(pixel);
            sorted_pixels_.pop();
        }

        // Refill buffer
        fillBuffer();
    }

    while(!sorted_triggers_.empty()) {
        auto trig = sorted_triggers_.top();

        auto position = event->getTimestampPosition(trig->timestamp());

        if(position == Event::Position::AFTER) {
            LOG(DEBUG) << "Stopping processing event, trigger is after "
                          "event window ("
                       << Units::display(trig->timestamp(), {"s", "us", "ns"}) << " > "
                       << Units::display(event->end(), {"s", "us", "ns"}) << ")";
            break;
        } else if(position == Event::Position::BEFORE) {
            LOG(TRACE) << "Skipping signal, is before event window (" << Units::display(trig->timestamp(), {"s", "us", "ns"})
                       << " < " << Units::display(event->start(), {"s", "us", "ns"}) << ")";
            sorted_triggers_.pop();
        } else {
            event->addTrigger(trigID_, trig->timestamp());
            trigID_++;
            sorted_triggers_.pop();
        }
        // Refill buffer
        fillBuffer();
    }

    // If no data was loaded, return false
    if(devicedata.empty()) {
        return false;
    }

    // Count events:
    m_currentEvent++;
    return true;
}

// offset correction of time values using time defined in the geometry |
long double EventLoaderTimepix4::offsetCorrectedTime(long double time) {
    long double correctedTime = time + m_detector->timeOffset();
    return correctedTime;
}

// calculation of true VCO frequency, performed through investigating whether the number of extended uftoa bins in a stable
// subsample is stretched or contracted to fit into the maximum time window of 1/ref_clock_frequency.
void EventLoaderTimepix4::calculate_VCO_calibration() {
    uint32_t spCol, spRow;
    double VCO_frequency = 16 * ref_clock_frequency_;
    TTree* VCO_tree = new TTree("VCO_tree", "VCO_tree");
    VCO_tree->Branch("spRow", &spRow);
    VCO_tree->Branch("spCol", &spCol);
    VCO_tree->Branch("VCO_frequency", &VCO_frequency);
    for(auto const& [key, val] : uftoa_bins_all_sp_) {
        if(uftoa_bins_all_sp_[key] > VCO_min_hit_) {
            spCol = key.second >> 8;
            spRow = key.second & 0x7f;
            // size of time bins is equal to the number of entries within them, so the time spent can be calculated based on
            // the ratio to total hits.
            double time_8_120 = (uftoa_bins_8_120_sp_[key] / uftoa_bins_all_sp_[key]) * (1.0 / ref_clock_frequency_);
            double timebin_8_120 = time_8_120 / (120 - 8);
            // calculation is performed on uftoa bins which is 8*vco_clock_frequency. So for the true VCO frequency the
            // result needs to be divided by 8
            VCO_frequency = 1.0 / (timebin_8_120 * 8);
            VCO_tree->Fill();
        }
    }
}

void EventLoaderTimepix4::loadVCOCalibration(std::filesystem::path entry) {
    if(entry.extension() == ".root") {
        TFile* VCOTreeFile = TFile::Open(entry.string().c_str());
        TTree* dataTree;
        // This check is basically just for backwards compatibility with the experimental version used by the DESY testbeam
        // sensor. They have it in a separate file
        std::string tree_name = "EventLoaderTimepix4/" + m_detector->getName() + "/VCO_tree";
        VCOTreeFile->GetObject(tree_name.c_str(), dataTree);
        if(dataTree == nullptr) {
            LOG(WARNING) << "Root file " << entry << " does not contain VCO_tree. Skipping file";
            return;
        }
        LOG(INFO) << "Found VCO correction data in " << entry << " for " << m_detector->getName();
        uint sp_row, sp_col;
        double VCO_frequency;
        dataTree->SetBranchAddress("spRow", &sp_row);
        dataTree->SetBranchAddress("spCol", &sp_col);
        dataTree->SetBranchAddress("VCO_frequency", &VCO_frequency);
        long int nEntrees = dataTree->GetEntries();
        for(uint i = 0; i < nEntrees; ++i) {
            dataTree->GetEntry(i);
            uint32_t sp_colRow = (sp_col << 8) | sp_row;
            std::pair<std::string, uint32_t> sp_vcoID = std::make_pair(m_detector->getName(), sp_colRow);
            VCO_frequency_[sp_vcoID] = VCO_frequency;
        }
    }
}

// corrects the measured time according to the true VCO frequency
long double EventLoaderTimepix4::VCOCorrectedTime(long double time, uint64_t ftoa_rise, uint32_t sp_col, uint32_t sp_row) {
    double f_VCO = ref_clock_frequency_ * 16; // baseline vco frequency
    uint32_t sp_colRow = (sp_col << 8) | sp_row;
    std::pair<std::string, uint32_t> sp_vcoID = std::make_pair(m_detector->getName(), sp_colRow);
    long double correctedTime = time;
    if(VCO_frequency_.count(sp_vcoID) > 0) {
        correctedTime = time - static_cast<double>(ftoa_rise) * ((1 / VCO_frequency_[sp_vcoID]) - (1 / f_VCO));
    }
    if(time - correctedTime != 0)
        LOG(TRACE) << "VCO correction | Old time = " << time << " | New time = " << correctedTime
                   << " time diff = " << time - correctedTime;
    return correctedTime;
}

// loads in a timewalk correction file.
void EventLoaderTimepix4::loadTimeWalkCorrection(std::filesystem::path entry) {
    TFile* TWTreeFile = TFile::Open(entry.string().c_str());
    TTree* dataTree;
    TWTreeFile->GetObject("TWTree", dataTree);
    // If it is instead a new file expected in AnalysisTiming then loop through subdirectories and grab the right tree
    if(dataTree == nullptr) {
        TDirectory* analysis_timing_dir = static_cast<TDirectory*>(TWTreeFile->Get("AnalysisTiming"));
        if(!analysis_timing_dir) {
            LOG(WARNING) << "TDirectory AnalysisTiming does not exist in file. Skipping file";
            return;
        }
        TDirectory* detector_dir = static_cast<TDirectory*>(analysis_timing_dir->Get(m_detector->getName().c_str()));
        if(!detector_dir) {
            LOG(WARNING) << "TDirectory " << m_detector->getName() << " does not exist in subfolder AnalysisTiming";
            return;
        }
        detector_dir->GetObject("timewalk_tree", dataTree);
    }
    if(dataTree == nullptr) {
        LOG(WARNING) << "Root file " << entry << " does not contain timewalk_tree or TWTree. Skipping file";
        return;
    }
    LOG(INFO) << "Found timewalk correction data in " << entry << " for " << m_detector->getName();
    long int nEntrees = dataTree->GetEntries();
    double chi2ndf;
    std::vector<double>* tw_params = nullptr;
    double offset;
    int row, col;
    std::string* deviceName = nullptr;
    std::string* tw_model = nullptr;
    dataTree->SetBranchAddress("row", &row);
    dataTree->SetBranchAddress("col", &col);
    dataTree->SetBranchAddress("params", &tw_params);
    dataTree->SetBranchAddress("chi2ndf", &chi2ndf);
    dataTree->SetBranchAddress("deviceName", &deviceName);
    dataTree->SetBranchAddress("offset", &offset);
    dataTree->SetBranchAddress("timewalk_function", &tw_model);
    dataTree->GetEntry(0);
    std::vector<double> global_tw_params = *tw_params;
    double global_chi2ndf = chi2ndf;
    timewalk_function_ = std::make_unique<TFormula>("timewalk_function", tw_model->c_str());
    if(*deviceName != m_detector->getName()) {
        LOG(WARNING) << "Wrong device, skipping";
        return;
    }
    w_tw_params_[m_detector->getName()] = true;
    auto cols = m_detector->nPixels().x();
    auto rows = m_detector->nPixels().y();
    // First writes the global timewalk parameter corrections for each pixel
    for(col = 0; col < cols; col++) {
        for(row = 0; row < rows; row++) {
            uint32_t colRow = static_cast<uint>(col) << 9 | static_cast<uint>(row);
            std::pair<std::string, uint32_t> twID = std::make_pair(m_detector->getName(), colRow);
            tw_params_[twID] = global_tw_params;
            LOG(DEBUG) << "Global timewalk fit chi2ndf " << global_chi2ndf;
        }
    }
    // If local corrections are chosen then those select few will be overwritten.
    if(!globalTimewalk_) {
        LOG(INFO)
            << "Using per pixel timewalk parameters for valid pixels. Other pixels simply receive an offset correction";
        for(long int i = 1; i < nEntrees; ++i) { // skip first entry as it is the global parameter
            dataTree->GetEntry(i);
            uint32_t colRow = static_cast<uint>(col) << 9 | static_cast<uint>(row);
            std::pair<std::string, uint32_t> twID = std::make_pair(m_detector->getName(), colRow);
            // a/((q+b)^d)+c
            // only overwrite the global timewalk parameter if the per pixel fit was fine
            if(chi2ndf < 50) {
                tw_params_[twID] = *tw_params;
                LOG(DEBUG) << "Using per pixel timewalk parameters for x " << col << " y " << row;
            } else {
                tw_params_[twID][offset_par_] = offset;
            }
        }
    }
}

// timewalk correction of time values | time[ns], ToT[ns]
long double EventLoaderTimepix4::twCorrectedTime(long double time, double charge, uint64_t col, uint64_t row) {
    // a/(q+b)^d)+c
    uint64_t colRow = (col << 9) | row;
    std::pair<std::string, uint64_t> twID = std::make_pair(m_detector->getName(), colRow);
    int i = 0;
    for(auto const& par : tw_params_[twID]) {
        timewalk_function_->SetParameter(i, par);
        i++;
    }
    long double correctedTime = time + timewalk_function_->Eval(charge);
    if(time != correctedTime) {
        LOG(DEBUG) << "Time difference from correction for pixel col " << col << " and row " << row << " is "
                   << time - correctedTime;
    }
    return correctedTime;
}

void EventLoaderTimepix4::finalize(const std::shared_ptr<ReadonlyClipboard>&) {

    if(calculate_VCO_) {
        LOG(INFO) << "Performing VCO calibration";
        calculate_VCO_calibration();
    }

    LOG(INFO) << "Found " << hits_ << " hits in the data.";
}
