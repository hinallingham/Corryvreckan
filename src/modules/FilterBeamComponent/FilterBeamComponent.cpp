/**
 * @file
 * @brief Implementation of module FilterBeamComponent
 *
 * @copyright Copyright (c) 2017-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#include "FilterBeamComponent.h"

#include <cmath>

using namespace corryvreckan;

FilterBeamComponent::FilterBeamComponent(Configuration& config, std::vector<std::shared_ptr<Detector>> detectors)
    : Module(config, std::move(detectors)) {

    // Plane at which x0 (and y0) of a track are taken: the intercept of the track with this detector
    auto reference = config_.get<std::string>("reference");
    reference_ = get_detector(reference);

    config_.setDefault<std::string>("component", "all");
    component_name_ = config_.get<std::string>("component");
    std::transform(component_name_.begin(), component_name_.end(), component_name_.begin(), ::tolower);
    if(component_name_ == "all") {
        component_ = Component::ALL;
    } else if(component_name_ == "diagonal") {
        component_ = Component::DIAGONAL;
    } else if(component_name_ == "band") {
        component_ = Component::BAND;
    } else {
        throw InvalidValueError(config_, "component", "has to be \"all\", \"diagonal\" or \"band\"");
    }

    // Diagonal band: theta_x = a + b * x0, kept if |theta_x - line| < diagonal_width
    if(config_.has("diagonal_line")) {
        auto l = config_.getArray<double>("diagonal_line");
        if(l.size() != 2) {
            throw InvalidValueError(config_, "diagonal_line", "needs two values: a [angle], b [angle/length]");
        }
        diagonal_line_ = {l[0], l[1]};
    } else if(component_ != Component::ALL) {
        throw MissingKeyError("diagonal_line", config_.getName());
    }
    config_.setDefault<double>("diagonal_width", Units::get<double>(4, "mrad"));
    diagonal_width_ = config_.get<double>("diagonal_width");

    // Diagonal band: additionally more than mid_offset away from every band line, on the side of the diagonal band
    use_mid_offset_ = config_.has("mid_offset");
    if(use_mid_offset_) {
        mid_offset_ = config_.get<double>("mid_offset");
    }

    // Horizontal bands: rows of A [angle], B [angle/length], H [angle]: kept if |theta_x - (A + B x0)| < H
    // and |theta_x - diagonal line| > band_veto
    auto bands = config_.getMatrix<double>("band_lines", Matrix<double>{});
    for(const auto& b : bands) {
        if(b.size() != 3) {
            throw InvalidValueError(config_, "band_lines", "every band needs three values: A [angle], B [angle/length], H [angle]");
        }
        bands_.push_back({b[0], b[1], b[2]});
    }
    if(component_ == Component::BAND && bands_.empty()) {
        throw MissingKeyError("band_lines", config_.getName());
    }
    config_.setDefault<double>("band_veto", Units::get<double>(4, "mrad"));
    band_veto_ = config_.get<double>("band_veto");
    config_.setDefault<size_t>("band_index", 0);
    band_index_ = config_.get<size_t>("band_index");
    if(component_ == Component::BAND && band_index_ >= bands_.size()) {
        throw InvalidValueError(config_, "band_index", "larger than the number of band_lines");
    }

    // Side of each band relative to the diagonal band, evaluated at the x position of the reference plane
    // (the bands do not cross inside the acceptance)
    const double xref = reference_->displacement().X();
    for(const auto& b : bands_) {
        band_side_.push_back((line(diagonal_line_, xref) - (b[0] + b[1] * xref)) >= 0 ? 1.0 : -1.0);
    }
}

void FilterBeamComponent::initialize() {
    hTracks_ = new TH1D("hTracks", "tracks;;tracks", 2, 0, 2);
    hTracks_->GetXaxis()->SetBinLabel(1, "in");
    hTracks_->GetXaxis()->SetBinLabel(2, "kept");

    const std::string ref = reference_->getName();
    hThxVsX0_all_ = new TH2D("hThxVsX0_all",
                             ("all tracks;x0 at " + ref + " [mm];#theta_{x} [mrad]").c_str(),
                             400,
                             -10,
                             10,
                             400,
                             -20,
                             20);
    hThxVsX0_kept_ = new TH2D("hThxVsX0_kept",
                              ("kept tracks (" + component_name_ + ");x0 at " + ref + " [mm];#theta_{x} [mrad]").c_str(),
                              400,
                              -10,
                              10,
                              400,
                              -20,
                              20);
    hThyVsY0_all_ = new TH2D("hThyVsY0_all",
                             ("all tracks;y0 at " + ref + " [mm];#theta_{y} [mrad]").c_str(),
                             200,
                             -5,
                             5,
                             400,
                             -20,
                             20);
    hThyVsY0_kept_ = new TH2D("hThyVsY0_kept",
                              ("kept tracks (" + component_name_ + ");y0 at " + ref + " [mm];#theta_{y} [mrad]").c_str(),
                              200,
                              -5,
                              5,
                              400,
                              -20,
                              20);
    hThx_all_ = new TH1D("hThx_all", "all tracks;#theta_{x} [mrad];tracks", 800, -20, 20);
    hThx_kept_ = new TH1D("hThx_kept", ("kept tracks (" + component_name_ + ");#theta_{x} [mrad];tracks").c_str(), 800, -20, 20);
    hDistDiagonal_all_ = new TH1D(
        "hDistDiagonal_all", "all tracks;#theta_{x} - diagonal line [mrad];tracks", 800, -20, 20);
}

bool FilterBeamComponent::is_diagonal(double x0, double thx) const {
    if(std::fabs(thx - line(diagonal_line_, x0)) >= diagonal_width_) {
        return false;
    }
    if(use_mid_offset_) {
        for(size_t i = 0; i < bands_.size(); i++) {
            const auto& b = bands_[i];
            if(!(band_side_[i] * (thx - (b[0] + b[1] * x0)) > mid_offset_)) {
                return false;
            }
        }
    }
    return true;
}

bool FilterBeamComponent::is_band(double x0, double thx, size_t index) const {
    const auto& b = bands_[index];
    return std::fabs(thx - line(diagonal_line_, x0)) > band_veto_ && std::fabs(thx - (b[0] + b[1] * x0)) < b[2];
}

StatusCode FilterBeamComponent::run(const std::shared_ptr<Clipboard>& clipboard) {
    n_events_++;
    auto& tracks = clipboard->getData<Track>();
    std::vector<std::shared_ptr<Track>> rejected;

    for(auto& track : tracks) {
        auto intercept = reference_->getIntercept(track.get());
        auto dir = track->getDirection(intercept.Z());
        const double x0 = intercept.X();
        const double y0 = intercept.Y();
        const double thx = dir.X() / dir.Z();
        const double thy = dir.Y() / dir.Z();

        n_in_++;
        hTracks_->Fill(0);
        hThxVsX0_all_->Fill(x0, thx * 1e3);
        hThyVsY0_all_->Fill(y0, thy * 1e3);
        hThx_all_->Fill(thx * 1e3);
        if(component_ != Component::ALL || config_.has("diagonal_line")) {
            hDistDiagonal_all_->Fill((thx - line(diagonal_line_, x0)) * 1e3);
        }

        bool keep = true;
        if(component_ == Component::DIAGONAL) {
            keep = is_diagonal(x0, thx);
        } else if(component_ == Component::BAND) {
            keep = is_band(x0, thx, band_index_);
        }

        if(keep) {
            n_kept_++;
            hTracks_->Fill(1);
            hThxVsX0_kept_->Fill(x0, thx * 1e3);
            hThyVsY0_kept_->Fill(y0, thy * 1e3);
            hThx_kept_->Fill(thx * 1e3);
        } else {
            rejected.push_back(track);
        }
    }

    if(!rejected.empty()) {
        clipboard->removeData(rejected);
    }
    return StatusCode::Success;
}

void FilterBeamComponent::finalize(const std::shared_ptr<ReadonlyClipboard>&) {
    LOG(STATUS) << "Beam component \"" << component_name_ << "\": kept " << n_kept_ << " of " << n_in_ << " tracks ("
                << (n_in_ > 0 ? 100. * static_cast<double>(n_kept_) / static_cast<double>(n_in_) : 0.) << "%) in "
                << n_events_ << " events";
}
