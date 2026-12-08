#include "EventLoaderLGAD.h"
#include "core/utils/log.h"

#include <cmath>
#include <cstring>

using namespace corryvreckan;

// ---- ChannelData: LeCroy .trc binary header parser -------------------------
// Header layout mirrors LeCroyConverter::ReadBinFile() from SiliconTBSoftware.

bool EventLoaderLGAD::ChannelData::read_header(const std::string& path) {
    fp = fopen(path.c_str(), "rb");
    if (!fp) {
        LOG(ERROR) << "EventLoaderLGAD: cannot open " << path;
        return false;
    }

    char a;
    // skip leading 11+36 bytes
    for (int j = 0; j < 47; ++j) fread(&a, 1, 1, fp);

    unsigned int wave_descripter = 0, user_text = 0, trigtime_array = 0;
    fread(&wave_descripter, sizeof(unsigned int), 1, fp);
    fread(&user_text,       sizeof(unsigned int), 1, fp);
    for (int j = 0; j < 4; ++j) fread(&a, 1, 1, fp);
    fread(&trigtime_array,  sizeof(unsigned int), 1, fp);

    int offset     = 11 + wave_descripter + user_text;
    int fulloffset = offset + trigtime_array;
    (void)fulloffset;

    for (int j = 0; j < 64; ++j) fread(&a, 1, 1, fp);

    unsigned int wavearraycount = 0;
    fread(&wavearraycount, sizeof(unsigned int), 1, fp);

    for (int j = 0; j < 24; ++j) fread(&a, 1, 1, fp);

    unsigned int ns = 0;
    fread(&ns, sizeof(unsigned int), 1, fp);
    nsegments = static_cast<int>(ns);

    for (int j = 0; j < 8; ++j) fread(&a, 1, 1, fp);

    npointsparframe = static_cast<int>(wavearraycount) / nsegments;

    // vertical calibration — matches LeCroyConverter field widths
    unsigned int vg_raw = 0;
    fread(&vg_raw, sizeof(unsigned int), 1, fp);
    memcpy(&vertical_gain, &vg_raw, sizeof(float));

    unsigned int vo_tmp[3];
    fread(vo_tmp, sizeof(unsigned int), 3, fp);
    memcpy(&vertical_offset, &vo_tmp[2], sizeof(float));

    unsigned int dummy = 0;
    fread(&dummy, sizeof(unsigned int), 1, fp); // nominal_bit

    unsigned int hi_raw = 0;
    fread(&hi_raw, sizeof(unsigned int), 1, fp);
    memcpy(&horisontal_interval, &hi_raw, sizeof(float));

    // skip remaining header bytes up to trigtime block
    for (int j = 0; j < offset - 191; ++j) fread(&a, 1, 1, fp);

    // per-segment trigger times
    horisontal_offsets.resize(nsegments);
    for (int i = 0; i < nsegments; ++i) {
        double trigtime = 0, holoffset = 0;
        fread(&trigtime,   sizeof(double), 1, fp);
        fread(&holoffset,  sizeof(double), 1, fp);
        horisontal_offsets[i] = holoffset;
    }

    LOG(INFO) << "EventLoaderLGAD: opened " << path
              << "  segments=" << nsegments
              << "  pts/frame=" << npointsparframe
              << "  vgain=" << vertical_gain
              << "  voffset=" << vertical_offset
              << "  dt=" << horisontal_interval * 1e12 << " ps";
    return true;
}

bool EventLoaderLGAD::ChannelData::read_next_segment(std::vector<double>& voltage,
                                                      std::vector<double>& time_ns) {
    if (current_segment >= nsegments) return false;

    voltage.resize(npointsparframe);
    time_ns.resize(npointsparframe);

    double t0 = horisontal_offsets[current_segment];
    for (int i = 0; i < npointsparframe; ++i) {
        short raw = 0;
        if (fread(&raw, sizeof(short), 1, fp) != 1) return false;
        voltage[i]  = raw * vertical_gain - vertical_offset;
        time_ns[i]  = (horisontal_interval * static_cast<float>(i) + t0) * 1e9;
    }

    ++current_segment;
    return true;
}

// ---- Module -----------------------------------------------------------------

EventLoaderLGAD::EventLoaderLGAD(Configuration& config,
                                   std::vector<std::shared_ptr<Detector>> detectors)
    : Module(config, std::move(detectors)) {}

void EventLoaderLGAD::initialize() {
    input_files_    = config_.getArray<std::string>("input_files");
    detector_names_ = config_.getArray<std::string>("detector_names");
    threshold_      = config_.get<double>("threshold", 0.06);

    if (input_files_.size() != detector_names_.size()) {
        throw InvalidValueError(config_, "detector_names",
            "input_files and detector_names must have the same number of entries");
    }

    channels_.resize(input_files_.size());
    for (size_t i = 0; i < input_files_.size(); ++i) {
        if (!channels_[i].read_header(input_files_[i])) {
            throw ModuleError("EventLoaderLGAD: failed to read header of " + input_files_[i]);
        }
    }
}

StatusCode EventLoaderLGAD::run(const std::shared_ptr<Clipboard>& clipboard) {
    bool any_data = false;

    for (size_t i = 0; i < channels_.size(); ++i) {
        std::vector<double> voltage, time_ns;
        if (!channels_[i].read_next_segment(voltage, time_ns)) {
            LOG(INFO) << "EventLoaderLGAD: end of data for " << detector_names_[i];
            return StatusCode::EndRun;
        }

        // find peak amplitude and corresponding arrival time (constant fraction 50%)
        double max_amp = 0.0;
        int    imax    = 0;
        for (int j = 0; j < static_cast<int>(voltage.size()); ++j) {
            if (std::fabs(voltage[j]) > max_amp) {
                max_amp = std::fabs(voltage[j]);
                imax    = j;
            }
        }

        if (max_amp < threshold_) {
            // below threshold — put empty collection so downstream modules see the detector
            PixelVector empty;
            clipboard->putData(empty, detector_names_[i]);
            continue;
        }

        // constant-fraction (50%) arrival time interpolation
        double arrival_ns = time_ns[imax];
        double half = -max_amp / 2.0;
        for (int j = 1; j <= imax; ++j) {
            double a1 = voltage[j - 1], a2 = voltage[j];
            double t1 = time_ns[j - 1], t2 = time_ns[j];
            if (j > imax - 10 && a2 < half) {
                arrival_ns = t1 + (half - a1) / (a2 - a1) * (t2 - t1);
                break;
            }
        }

        PixelVector hits;
        hits.push_back(std::make_shared<Pixel>(
            detector_names_[i],
            0, 0,                          // col, row (pad detector)
            static_cast<int>(max_amp * 1e4), // raw: amplitude in units of 0.1 mV
            max_amp,                       // charge [V]
            arrival_ns                     // timestamp [ns]
        ));
        clipboard->putData(hits, detector_names_[i]);
        any_data = true;
    }

    (void)any_data;
    return StatusCode::Success;
}

void EventLoaderLGAD::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    for (auto& ch : channels_) {
        if (ch.fp) {
            fclose(ch.fp);
            ch.fp = nullptr;
        }
    }
}
