#ifndef CORRYVRECKAN_EVENTLOADERLGAD_H
#define CORRYVRECKAN_EVENTLOADERLGAD_H

#include <cstdio>
#include <string>
#include <vector>

#include "core/module/Module.hpp"
#include "objects/Pixel.hpp"

namespace corryvreckan {

class EventLoaderLGAD : public Module {
public:
    EventLoaderLGAD(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors);
    void initialize() override;
    StatusCode run(const std::shared_ptr<Clipboard>& clipboard) override;
    void finalize(const std::shared_ptr<ReadonlyClipboard>&) override;

private:
    struct ChannelData {
        FILE* fp = nullptr;
        float vertical_gain = 0.f;
        float vertical_offset = 0.f;
        float horisontal_interval = 0.f;
        std::vector<double> horisontal_offsets; // per segment
        int npointsparframe = 0;
        int nsegments = 0;
        int current_segment = 0;

        bool read_header(const std::string& path);
        bool read_next_segment(std::vector<double>& voltage, std::vector<double>& time_ns);
    };

    std::vector<std::string> input_files_;
    std::vector<std::string> detector_names_;
    double threshold_;
    std::vector<ChannelData> channels_;
};

} // namespace corryvreckan
#endif
