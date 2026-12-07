/**
 * @file
 * @brief Definition of MCParticle object
 *
 * @copyright Copyright (c) 2017-2024 CERN and the Corryvreckan authors.
 * This software is distributed under the terms of the MIT License, copied verbatim in the file "LICENSE.md".
 * In applying this license, CERN does not waive the privileges and immunities granted to it by virtue of its status as an
 * Intergovernmental Organization or submit itself to any jurisdiction.
 * SPDX-License-Identifier: MIT
 */

#ifndef CORRYVRECKAN_MCPARTICLE_H
#define CORRYVRECKAN_MCPARTICLE_H 1

#include <Math/Point3D.h>
#include "Object.hpp"

namespace corryvreckan {
    /**
     * @ingroup Objects
     * @brief Monte Carlo particle from simulation
     */
    class MCParticle : public Object {

    public:
        // Constructors and destructors
        MCParticle() = default;
        MCParticle(std::string detectorID,
                   int particle_id,
                   ROOT::Math::XYZPoint local_start_point,
                   ROOT::Math::XYZPoint local_end_point,
                   double timestamp,
                   int track_id = -1)
            : Object(std::move(detectorID), timestamp), m_particle_id(particle_id), m_track_id(track_id),
              m_local_start_point(std::move(local_start_point)), m_local_end_point(std::move(local_end_point)) {}

        /**
         * @brief Static member function to obtain base class for storage on the clipboard.
         * This method is used to store objects from derived classes under the typeid of their base classes
         *
         * @warning This function should not be implemented for derived object classes
         *
         * @return Class type of the base object
         */
        static std::type_index getBaseType() { return typeid(MCParticle); }

        /**
         * @brief Print an ASCII representation of MCParticle to the given stream
         * @param out Stream to print to
         */
        void print(std::ostream& out) const override;
        // Member functions
        int getID() const { return m_particle_id; }
        ROOT::Math::XYZPoint getLocalStart() const { return m_local_start_point; }
        ROOT::Math::XYZPoint getLocalEnd() const { return m_local_end_point; }

        /**
         * @brief Get an identifier for the underlying Monte-Carlo track, shared by the MCParticle
         * instances of the same physical particle on different detectors within one event.
         * @note Unlike getID() (the PDG particle type, not unique per particle), this is what lets
         * truth-matching tell "same track on multiple planes" apart from "different tracks of the
         * same particle type". -1 if unavailable (e.g. written before this field existed).
         * @return Per-event track identifier, or -1 if not set
         */
        int getTrackID() const { return m_track_id; }

        void loadHistory() override {};
        void petrifyHistory() override {};

        // ROOT I/O class definition - update version number when you change this class!
        ClassDefOverride(MCParticle, 5);

    private:
        int m_particle_id;
        int m_track_id{-1};
        ROOT::Math::XYZPoint m_local_start_point;
        ROOT::Math::XYZPoint m_local_end_point;
    };

    // Vector type declaration
    using MCParticleVector = std::vector<std::shared_ptr<MCParticle>>;
} // namespace corryvreckan

#endif // CORRYVRECKAN_MCPARTICLE_H
