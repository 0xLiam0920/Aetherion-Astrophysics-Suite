/*
Author: Liam (0xLiam0920)
Namespace: provenance
Purpose: This file provides functions and structs for exporting provenance metadata in JSON format
Status: drafted
*/

#pragma once

#include <nlohmann/json.hpp>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>

#ifdef AETHERION_HAVE_BUILD_PROVENANCE
#include "aetherion_build_provenance.hpp"
#endif

#ifndef AETHERION_VERSION
#define AETHERION_VERSION "unknown"
#endif
#ifndef AETHERION_GIT_REVISION
#define AETHERION_GIT_REVISION "unknown"
#endif
#ifndef AETHERION_GIT_STATE
#define AETHERION_GIT_STATE "unknown"
#endif
#ifndef AETHERION_BUILD_CONFIG
#define AETHERION_BUILD_CONFIG "unknown"
#endif
#ifndef AETHERION_COMPILER
#define AETHERION_COMPILER "unknown"
#endif

namespace provenance {

using Json = nlohmann::json;

inline bool fail(const std::string& path, const std::string& reason) {
    std::cerr << "[export] " << reason << ": " << path << "\n";
    return false;
}

inline std::string utcTimestamp() {
    const std::time_t now = std::time(nullptr);
    std::tm utc{};
#ifdef _WIN32
    if (now == std::time_t(-1) || gmtime_s(&utc, &now) != 0)
#else
    if (now == std::time_t(-1) || gmtime_r(&now, &utc) == nullptr)
#endif
        throw std::runtime_error("Could not obtain UTC export time");
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::put_time(&utc, "%Y-%m-%dT%H:%M:%SZ");
    return out.str();
}

struct Record {
    std::string exportedAtUtc = utcTimestamp();
    std::string source = "unspecified";
    std::string scenario = "unspecified";
    Json parameters = Json::object();
    Json numerics = Json::object();
    Json units = Json::object();
};

inline Json document(const Record& record, const std::string& format,
                     const std::string& dataset, const Json& columnUnits) {
    return {
        {"schema_version", 1},
        {"application", {
            {"name", "Aetherion"},
            {"version", AETHERION_VERSION},
            {"git_revision", AETHERION_GIT_REVISION},
            {"git_worktree", AETHERION_GIT_STATE},
            {"build_configuration", AETHERION_BUILD_CONFIG},
            {"compiler", AETHERION_COMPILER}
        }},
        {"exported_at_utc", record.exportedAtUtc},
        {"source", record.source},
        {"scenario", record.scenario},
        {"context_available", record.source != "unspecified"},
        {"parameters", record.parameters},
        {"numerics", record.numerics},
        {"units", record.units},
        {"data", {{"format", format}, {"dataset", dataset}, {"column_units", columnUnits}}}
    };
}

inline bool finiteNumbers(const Json& value) {
    if (value.is_number_float())
        return std::isfinite(value.get<double>());
    if (value.is_structured()) {
        for (const auto& child : value)
            if (!finiteNumbers(child)) return false;
    }
    return true;
}

inline bool serialize(const Json& value, std::string& text) {
    if (!finiteNumbers(value))
        return fail("provenance", "non-finite numeric metadata");
    try {
        // ASCII JSON also fits in FITS cards without losing Unicode labels.
        text = value.dump(-1, ' ', true);
    } catch (const Json::exception& e) {
        return fail("provenance", e.what());
    }
    return true;
}

inline bool finish(std::ofstream& out, const std::string& filename) {
    out.close();
    return out ? true : fail(filename, "could not finish writing");
}

inline bool writeCSVHeader(std::ostream& out, const Record& record,
                           const std::string& dataset, const Json& columnUnits) {
    std::string text;
    if (!serialize(document(record, "CSV", dataset, columnUnits), text)) return false;
    out << "# AETHERION_PROVENANCE " << text << "\n";
    return bool(out);
}

template<typename DataWriter>
inline bool writeWithSidecar(const std::string& filename, Json metadata, DataWriter writeData) {
    metadata["artifact"] = std::filesystem::path(filename).filename().string();
    std::string text;
    if (!serialize(metadata, text)) return false;

    const std::string sidecar = filename + ".provenance.json";
    // Reserve the sidecar before replacing the payload, invalidating any old
    // provenance. A failed export must not leave new data with stale metadata.
    std::ofstream out(sidecar, std::ios::binary | std::ios::trunc);
    if (!out) return fail(sidecar, "could not open provenance sidecar");

    const bool dataOK = writeData();
    if (dataOK) out << text << "\n";
    const bool metadataOK = finish(out, sidecar);
    if (dataOK && metadataOK) return true;

    std::error_code ec;
    std::filesystem::remove(sidecar, ec);
    if (ec) fail(sidecar, "could not remove incomplete provenance: " + ec.message());
    return fail(filename, "export incomplete (payload or provenance write failed)");
}

} 
