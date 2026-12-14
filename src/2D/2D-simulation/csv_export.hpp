#pragma once
#include <fstream>
#include <string>
#include <vector>
#include <cmath>
#include "research_data.hpp"
#include "../../common/core/export_provenance.hpp"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// Forward declarations, avoid circular includes
struct Photon;
struct OrbitingBody;

namespace CSVExport {

// Export orbit trail (worldX, worldY, r, phi)
template<typename TrailContainer>
inline bool exportOrbitData(
    const std::string& filename,
    const TrailContainer& trail,
    const provenance::Record& metadata = {})
{
    std::ofstream out(filename);
    if (!out) return provenance::fail(filename, "could not open CSV");
    if (!provenance::writeCSVHeader(out, metadata, "orbit",
            {{"worldX", "m"}, {"worldY", "m"}, {"radius", "m"}, {"phi", "rad"}}))
        return provenance::fail(filename, "could not write CSV provenance");
    out << "worldX,worldY,radius,phi\n";
    for (const auto& [x, y] : trail) {
        double r = std::hypot(x, y);
        double p = std::atan2(y, x);
        out << x << "," << y << "," << r << "," << p << "\n";
    }
    return provenance::finish(out, filename);
}

// Export deflection table (b, deflection_rad, deflection_deg, captured)
inline bool exportDeflectionTable(
    const std::string& filename,
    const std::vector<PhotonDeflection>& table,
    const provenance::Record& metadata = {})
{
    std::ofstream out(filename);
    if (!out) return provenance::fail(filename, "could not open CSV");
    if (!provenance::writeCSVHeader(out, metadata, "deflection",
            {{"impact_parameter", "m"}, {"deflection_rad", "rad"},
             {"deflection_deg", "deg"}, {"captured", "boolean"}}))
        return provenance::fail(filename, "could not write CSV provenance");
    out << "impact_parameter,deflection_rad,deflection_deg,captured\n";
    for (const auto& d : table) {
        out << d.impactParameter << ","
            << d.deflectionAngle << ","
            << d.deflectionDeg << ","
            << (d.captured ? 1 : 0) << "\n";
    }
    return provenance::finish(out, filename);
}

// Export energy conservation drift history
inline bool exportConservationHistory(
    const std::string& filename,
    const ConservationTracker& tracker,
    const provenance::Record& metadata = {})
{
    std::ofstream out(filename);
    if (!out) return provenance::fail(filename, "could not open CSV");
    if (!provenance::writeCSVHeader(out, metadata, "conservation",
            {{"proper_time", "m (c*tau)"}, {"energy_drift_relative", "dimensionless"}}))
        return provenance::fail(filename, "could not write CSV provenance");
    out << "proper_time,energy_drift_relative\n";
    for (const auto& [t, d] : tracker.driftHistory) {
        out << t << "," << d << "\n";
    }
    return provenance::finish(out, filename);
}

// Export precession data
inline bool exportPrecessionData(
    const std::string& filename,
    const PrecessionTracker& tracker,
    const provenance::Record& metadata = {})
{
    std::ofstream out(filename);
    if (!out) return provenance::fail(filename, "could not open CSV");
    if (!provenance::writeCSVHeader(out, metadata, "precession",
            {{"orbit_number", "dimensionless"}, {"periapsis_phi_rad", "rad"},
             {"precession_rad", "rad"}, {"precession_deg", "deg"}}))
        return provenance::fail(filename, "could not write CSV provenance");
    out << "orbit_number,periapsis_phi_rad,precession_rad,precession_deg\n";
    for (size_t i = 0; i < tracker.precessionPerOrbit.size(); ++i) {
        // Emit empty cell when periapsis angle is unavailable rather than
        // writing a false 0.0 that downstream analyses would treat as real.
        out << (i + 1) << ",";
        if (i + 1 < tracker.periapsisAngles.size())
            out << tracker.periapsisAngles[i + 1];
        out << "," << tracker.precessionPerOrbit[i]
            << "," << (tracker.precessionPerOrbit[i] * 180.0 / M_PI) << "\n";
    }
    return provenance::finish(out, filename);
}

} // namespace CSVExport
