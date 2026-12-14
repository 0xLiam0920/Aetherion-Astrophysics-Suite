/*
Author: Liam (0xLiam0920)
Purpose: This file is meant to provide functions and structs for exporting sim data in binary format
status: drafted
*/
#pragma once

#include "research_data.hpp"
#include "../../common/core/export_provenance.hpp"
#include <bit>
#include <cstdint>
#include <fstream>
#include <string>

namespace BinaryExport {

template<typename DataWriter> // this is for writing generic binary tables with a custom row writer function in binary format
inline bool writeTable(const std::string& filename, std::uint64_t count,
                       const provenance::Record& metadata, const std::string& dataset,
                       const provenance::Json& columnUnits, DataWriter writeRows) {
    auto doc = provenance::document(metadata, "Binary", dataset, columnUnits);
    doc["data"]["byte_order"] = std::endian::native == std::endian::little ? "little" : "big";
    doc["data"]["count_type"] = "uint64";
    doc["data"]["row_count"] = count;
    return provenance::writeWithSidecar(filename, doc, [&] {
        std::ofstream out(filename, std::ios::binary);
        if (!out) return provenance::fail(filename, "could not open binary export");
        out.write(reinterpret_cast<const char*>(&count), sizeof(count));
        writeRows(out);
        return provenance::finish(out, filename);
    });
}

template<typename TrailContainer> // this is to export orbit trail data in binary format
inline bool exportOrbitData(const std::string& filename, const TrailContainer& trail,
                            const provenance::Record& metadata = {}) {
    return writeTable(filename, trail.size(), metadata, "orbit",
        {{"worldX", "m"}, {"worldY", "m"}},
        [&](std::ofstream& out) {
            for (const auto& [x, y] : trail) {
                out.write(reinterpret_cast<const char*>(&x), sizeof(x));
                out.write(reinterpret_cast<const char*>(&y), sizeof(y));
            }
        });
}

inline bool exportConservationHistory(const std::string& filename, // this is for exporting conservation history in binary format
                                     const ConservationTracker& tracker,
                                     const provenance::Record& metadata = {}) {
    return writeTable(filename, tracker.driftHistory.size(), metadata, "conservation",
        {{"proper_time", "m (c*tau)"}, {"energy_drift_relative", "dimensionless"}},
        [&](std::ofstream& out) {
            for (const auto& [t, drift] : tracker.driftHistory) {
                out.write(reinterpret_cast<const char*>(&t), sizeof(t));
                out.write(reinterpret_cast<const char*>(&drift), sizeof(drift));
            }
        });
}

inline bool exportPrecessionData(const std::string& filename, const PrecessionTracker& tracker, // this is specifically for exporting precession data in binary format
                                const provenance::Record& metadata = {}) {
    return writeTable(filename, tracker.precessionPerOrbit.size(), metadata, "precession",
        {{"precession_rad", "rad"}},
        [&](std::ofstream& out) {
            for (double value : tracker.precessionPerOrbit)
                out.write(reinterpret_cast<const char*>(&value), sizeof(value));
        });
}

inline bool exportDeflectionTable(const std::string& filename, // This is for exporting photon deflection data in binary format
                                 const std::vector<PhotonDeflection>& table,
                                 const provenance::Record& metadata = {}) {
    return writeTable(filename, table.size(), metadata, "deflection",
        {{"impact_parameter", "m"}, {"deflection_rad", "rad"},
         {"deflection_deg", "deg"}, {"captured", "boolean (uint8)"}},
        [&](std::ofstream& out) {
            for (const auto& d : table) {
                out.write(reinterpret_cast<const char*>(&d.impactParameter), sizeof(double));
                out.write(reinterpret_cast<const char*>(&d.deflectionAngle), sizeof(double));
                out.write(reinterpret_cast<const char*>(&d.deflectionDeg), sizeof(double));
                const std::uint8_t captured = d.captured ? 1 : 0;
                out.write(reinterpret_cast<const char*>(&captured), sizeof(captured));
            }
        });
}
    // namespace is BinaryExport
} 
