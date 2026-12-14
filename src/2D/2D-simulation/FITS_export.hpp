/*------------------------------------ FITS Export Utilities ------------------------------------*/
#pragma once
#include <fstream>
#include <string>
#include <vector>
#include <cmath>
#include <cstring>
#include <cstdint>
#include "research_data.hpp"
#include "../../common/core/export_provenance.hpp"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace FITSExport {

/*------------------------------------ FITS Export Utilities ------------------------------------*/

// FITS headers are 80-char cards, padded with spaces, in 2880-byte blocks
static void writeCard(std::ofstream& f, const std::string& card) {
    char buf[81] = {};
    std::memset(buf, ' ', 80);
    size_t len = std::min(card.size(), size_t(80));
    std::memcpy(buf, card.c_str(), len);
    f.write(buf, 80);
}

static void writePadBlock(std::ofstream& f, int cardsWritten) {
    // Pad header to 2880-byte boundary with spaces
    int remainder = cardsWritten % 36; // 36 cards per block
    if (remainder != 0) {
        char blank[80];
        std::memset(blank, ' ', 80);
        for (int i = remainder; i < 36; ++i)
            f.write(blank, 80);
    }
}

// Swap byte order of a double (for big-endian FITS format)
static double swapDouble(double v) {
    uint64_t tmp;
    std::memcpy(&tmp, &v, 8);
    tmp = ((tmp & 0x00000000000000FFULL) << 56) |
          ((tmp & 0x000000000000FF00ULL) << 40) | // This is the least significant byte, which goes to the most significant position
          ((tmp & 0x0000000000FF0000ULL) << 24) | // Please, PLEASE be careful with these bitmasks and shifts. It's easy to mess up the order.
          ((tmp & 0x00000000FF000000ULL) <<  8) |
          ((tmp & 0x000000FF00000000ULL) >>  8) |
          ((tmp & 0x0000FF0000000000ULL) >> 24) |
          ((tmp & 0x00FF000000000000ULL) >> 40) |
          ((tmp & 0xFF00000000000000ULL) >> 56);
    std::memcpy(&v, &tmp, 8); // copies the swapped bytes back to the original var (double)
    return v; 
}

static int32_t swapInt32(int32_t v) { // This is literally just the 32 bit equivalent of the above, but for 4 instead of 8 bytes. I could probably templatize this but... do I really want to?
    uint32_t tmp;
    std::memcpy(&tmp, &v, 4);
    tmp = ((tmp & 0x000000FF) << 24) | // Again, be very careful with these bitmasks and shifts. Triple-check them if you fork or make a pull request
          ((tmp & 0x0000FF00) <<  8) |
          ((tmp & 0x00FF0000) >>  8) |
          ((tmp & 0xFF000000) >> 24);
    std::memcpy(&v, &tmp, 4); // copies the swapped bytes back to the original var (int32_t)
    return v;
}

// Format a fixed-width FITS header card
static std::string keyVal(const std::string& key, int val, const std::string& comment = "") {
    char buf[81];
    std::memset(buf, ' ', 80); // Fill with spaces first
    buf[80] = '\0';            // Null terminate only for snprintf's safety
    
    if (comment.empty())
        snprintf(buf, 81, "%-8s= %20d", key.c_str(), val);
    else
        snprintf(buf, 81, "%-8s= %20d / %s", key.c_str(), val, comment.c_str());
    // Ensure the result is exactly 80 characters, replacing any null terminator with spaces.
    std::string result(buf, 80);
    for (size_t i = result.find('\0'); i < 80; ++i) {
        result[i] = ' ';
    }
    return result;
}

// Overload for string values (e.g. EXTNAME), which need to be quoted in FITS headers
static std::string keyVal(const std::string& key, const std::string& val, const std::string& comment = "") {
    char buf[81] = {};
    // FITS 3.0 §4.2.1.1: character values are space-padded to a minimum of
    // 8 characters inside the quotes (so a 5-char EXTNAME like "ORBIT" is
    // written as 'ORBIT   ', not 'ORBIT').
    std::string padded = val;
    if (padded.size() < 8) padded.append(8 - padded.size(), ' ');
    std::string quoted = "'" + padded + "'";
    if (comment.empty())
        snprintf(buf, 81, "%-8s= %-20s", key.c_str(), quoted.c_str());
    else
        snprintf(buf, 81, "%-8s= %-20s / %s", key.c_str(), quoted.c_str(), comment.c_str());
    // CRITICAL: snprintf put a \0 at the end of the text. 
    // We must overwrite that \0 (and everything after it) back to spaces.
    std::string result(buf, 80);
    for (size_t i = result.find('\0'); i < 80; ++i) {
        result[i] = ' ';
    }
    return result;
}

// Overload for double values, fixed-width FITS floating-point card.
// FITS uses ASCII E-notation, right-justified in columns 11–30.
static std::string keyVal(const std::string& key, double val, const std::string& comment = "") {
    char buf[81] = {};
    if (comment.empty())
        snprintf(buf, 81, "%-8s= %20.12E", key.c_str(), val);
    else
        snprintf(buf, 81, "%-8s= %20.12E / %s", key.c_str(), val, comment.c_str());
    std::string result(buf, 80);
    for (size_t i = result.find('\0'); i < 80; ++i) {
        result[i] = ' ';
    }
    return result;
}

/*-------------------OGIP JSON string retainment-----------------------*/
// all OGIP long strings are written in chunks using the CONTINUE convention.
static int writeLongString(std::ofstream& f, const std::string& key, const std::string& value) {
    int cards = 0;
    size_t pos = 0;
    do {
        std::string chunk;
        while (pos < value.size()) {
            const char c = value[pos];
            const size_t width = c == '\'' ? 2 : 1;
            if (chunk.size() + width > 67) break;
            chunk += c;
            if (c == '\'') chunk += c;
            ++pos;
        }
        const bool more = pos < value.size();
        std::string prefix = cards == 0 ? key + std::string(8 - key.size(), ' ') + "= '"
                                       : "CONTINUE  '";
        writeCard(f, prefix + chunk + (more ? "&'" : "'"));
        ++cards;
    } while (pos < value.size());
    return cards;
}

/*--------- Simulation metadata baked into PRIMARY HDU ---------*/
// Research-grade FITS files need the simulation parameters that produced
// the data attached to the primary HDU header so downstream analysis tools
// can reconstruct units and physical context without out-of-band metadata.
struct SimulationMetadata {
    double M_BH      = 0.0;   // black hole mass [M_sun]
    double M_geom_m  = 0.0;   // same mass but as a length, GM/c^2 [m]. multiply any "units of M" value by this to get metres
    double c_s       = 0.0;   // sound speed [units of c]
    double r_Bondi   = 0.0;   // Bondi radius [units of M = r_g/2 ; equivalently the value reported by Schwarzschild::bondiRadius / M]
    double beta      = 0.0;   // dimensionless v/c of the exported body (orbital velocity)
    bool   valid     = false; // pysicality is optional, but provenance is always recorded no matter what.
    provenance::Record provenance;
};

/*--------- Primary HDU (mandatory empty image for pure-table FITS) ---------*/
static int writePrimaryHDU(std::ofstream& f, const SimulationMetadata& meta,
                           const std::string& dataset, const provenance::Json& columnUnits) {
    auto doc = provenance::document(meta.provenance, "FITS", dataset, columnUnits);
    if (meta.valid) {
        doc["parameters"]["fits_physical_context"] = {
            {"mass_solar", meta.M_BH}, {"M_geom_m", meta.M_geom_m},
            {"sound_speed_c", meta.c_s}, {"bondi_radius_M", meta.r_Bondi},
            {"orbital_velocity_c", meta.beta}
        };
    }
    std::string json;
    if (!provenance::serialize(doc, json)) return -1;

    int n = 0;
    writeCard(f, "SIMPLE  =                    T / Aetherion Astrophysics Suite"); n++;
    writeCard(f, "BITPIX  =                    8"); n++;
    writeCard(f, "NAXIS   =                    0"); n++;
    writeCard(f, "EXTEND  =                    T"); n++;
    writeCard(f, keyVal("PROVVER", 1, "Aetherion provenance schema")); n++;
    writeCard(f, keyVal("CREATOR", std::string("Aetherion"))); n++;
    writeCard(f, keyVal("APPVER", std::string(AETHERION_VERSION))); n++;
    writeCard(f, keyVal("GITREV", std::string(AETHERION_GIT_REVISION))); n++;
    writeCard(f, keyVal("GITSTATE", std::string(AETHERION_GIT_STATE))); n++;
        // FITS DATE is UTC without a suffix; JSON keeps the original timestamp.
    std::string fitsDate = meta.provenance.exportedAtUtc;
    if (fitsDate.ends_with('Z')) fitsDate.pop_back();
    writeCard(f, keyVal("DATE", fitsDate, "UTC export time")); n++;
    writeCard(f, keyVal("LONGSTRN", std::string("OGIP 1.0"))); n++;
    n += writeLongString(f, "PROVJSON", json);
    // note: these are just technical analogies. The actual FITS header cards are not strictly bound to the JSON structure; 
    // they serve as just another readable rep of provenance data.

    // Bake simulation parameters into the primary header (HIERARCH-style
    // 8-char keys keep the standard FITS card layout). These are the four
    // core Bondi-accretion parameters required for research reproducibility.
    if (meta.valid) {
        writeCard(f, keyVal("M_BH",    meta.M_BH,    "[Msun] black hole mass"));                 n++;
        writeCard(f, keyVal("M_GEOM",  meta.M_geom_m, "[m] GM/c^2, the length unit M"));         n++;
        writeCard(f, keyVal("C_S",     meta.c_s,     "[c] gas sound speed"));                    n++;
        writeCard(f, keyVal("R_BONDI", meta.r_Bondi, "[M] Bondi accretion radius"));             n++;
        writeCard(f, keyVal("BETA",    meta.beta,    "[c] orbital velocity v/c of exported body")); n++;
        writeCard(f, "COMMENT Parameters above describe the simulation that produced this HDU.");  n++;
        writeCard(f, "COMMENT Units: M_BH solar masses; C_S, BETA in units of c; R_BONDI in M.");  n++;
        writeCard(f, "COMMENT A value in units of M times M_GEOM gives metres; divide by c for s."); n++;
    }

    writeCard(f, "END"); n++;
    writePadBlock(f, n);
    return n;
}

/*------------------------------------  Binary Table HDU Writer ------------------------------------*/
// colNames:   column labels
// colFormats: FITS TFORM strings e.g. "1D" (double), "1J" (int32), "1L" (logical)
// colUnits:   physical units per column (empty string = none). Has to be a real
//             FITS unit (see sec 4.3 of the 4.0 standard): "m", "s", "rad", "kg/s" etc.
//             "units of M" isn't one, so leave those blank and explain in extraCards.
//             (astropy yelled at us about "rg" and "M", hence this note)
// nRows:      number of data rows to write
// writeData:  lambda/callback that writes the binary row data
// extraCards: optional COMMENT lines for this table's header, truncated to fit a card
template<typename DataWriter> // will this cause a memory leak? Who knows! it's a gamble :)
static void writeBinTableHDU(
    std::ofstream& f,
    const std::string& extname,
    const std::vector<std::string>& colNames,
    const std::vector<std::string>& colFormats,
    const std::vector<std::string>& colUnits,
    int nRows, 
    int rowBytes,
    DataWriter writeData,
    const std::vector<std::string>& extraCards = {})
{
    int nCols = (int)colNames.size();

    // Build header cards
    std::vector<std::string> cards;
    cards.push_back("XTENSION= 'BINTABLE'           / Binary table extension");
    cards.push_back(keyVal("BITPIX",   8));
    cards.push_back(keyVal("NAXIS",    2));
    cards.push_back(keyVal("NAXIS1",   rowBytes, "bytes per row"));
    cards.push_back(keyVal("NAXIS2",   nRows,    "number of rows"));
    cards.push_back(keyVal("PCOUNT",   0));
    cards.push_back(keyVal("GCOUNT",   1));
    cards.push_back(keyVal("TFIELDS",  nCols,    "number of columns"));
    cards.push_back(keyVal("EXTNAME",  extname));

    for (int i = 0; i < nCols; ++i) {
        char key[16];
        snprintf(key, 16, "TTYPE%d", i + 1);
        cards.push_back(keyVal(key, colNames[i]));
        snprintf(key, 16, "TFORM%d", i + 1);
        cards.push_back(keyVal(key, colFormats[i]));
        if (!colUnits[i].empty()) {
            snprintf(key, 16, "TUNIT%d", i + 1);
            cards.push_back(keyVal(key, colUnits[i]));
        }
    }
    for (const auto& text : extraCards)
        cards.push_back("COMMENT " + text.substr(0, 72)); // 80 char cards, 8 for the keyword. TODO: wrap instead of chopping
    cards.push_back("END");

    for (auto& c : cards) {
        // Pad each card to exactly 80 chars
        c.resize(80, ' ');
        f.write(c.c_str(), 80);
    }
    writePadBlock(f, (int)cards.size());

    // Write binary data
    writeData(f);

    // Pads the data block to a 2880-byte boundary with zeros, otherwise the FITS reader is going to throw a fit (insert laughtrack here).
    // Guard against a bad stream / tellp() failure: rem = (-1) % 2880 is
    // implementation-defined and would have us writing 2881 garbage bytes.
    if (!f.good()) return;
    std::streampos sp = f.tellp();
    if (sp == std::streampos(-1)) return;
    long pos = static_cast<long>(sp);
    long rem = pos % 2880L;
    if (rem != 0) {
        long padSize = 2880L - rem;
        std::vector<char> pad(padSize, 0);
        f.write(pad.data(), padSize);
    }
    }

/*--------- Public export functions ---------*/

template<typename TrailContainer>
inline bool exportOrbitData(
    const std::string& filename,
    const TrailContainer& trail,
    const SimulationMetadata& meta = {})
{
    std::ofstream f(filename, std::ios::binary);
    if (!f) return provenance::fail(filename, "could not open FITS");

    if (writePrimaryHDU(f, meta, "orbit",
            {{"WORLD_X", "m"}, {"WORLD_Y", "m"}, {"RADIUS", "m"}, {"PHI", "rad"}}) < 0)
        return false;

    int nRows = (int)trail.size();
    // 4 doubles per row = 32 bytes
    writeBinTableHDU(f, "ORBIT",
        {"WORLD_X", "WORLD_Y", "RADIUS", "PHI"},
        {"1D",      "1D",      "1D",     "1D"},
        {"m",       "m",       "m",      "rad"},
        nRows, 32,
        [&](std::ofstream& out) {
            for (auto& [x, y] : trail) {
                double r = std::hypot(x, y);
                double p = std::atan2(y, x);
                double vals[4] = {x, y, r, p};
                for (double v : vals) {
                    double be = swapDouble(v);
                    out.write(reinterpret_cast<const char*>(&be), 8);
                }
            }
        });
    return provenance::finish(f, filename);
}

inline bool exportDeflectionTable(
    const std::string& filename,
    const std::vector<PhotonDeflection>& table,
    const SimulationMetadata& meta = {})
{
    std::ofstream f(filename, std::ios::binary);
    if (!f) return provenance::fail(filename, "could not open FITS");

    if (writePrimaryHDU(f, meta, "deflection",
            {{"IMPACT_B", "m"}, {"DEFL_RAD", "rad"}, {"DEFL_DEG", "deg"},
             {"CAPTURED", "boolean"}}) < 0)
        return false;

    int nRows = (int)table.size();
    // 3 doubles + 1 int32 = 28 bytes per row
    writeBinTableHDU(f, "DEFLECTION",
        {"IMPACT_B",         "DEFL_RAD",      "DEFL_DEG",      "CAPTURED"},
        {"1D",                "1D",             "1D",             "1J"},
        {"m",                 "rad",            "deg",            ""},
        nRows, 28,
        [&](std::ofstream& out) {
            for (auto& d : table) {
                double b   = swapDouble(d.impactParameter);
                double dr  = swapDouble(d.deflectionAngle);
                double ddg = swapDouble(d.deflectionDeg);
                int32_t cap = swapInt32(d.captured ? 1 : 0);
                out.write(reinterpret_cast<char*>(&b),   8);
                out.write(reinterpret_cast<char*>(&dr),  8);
                out.write(reinterpret_cast<char*>(&ddg), 8);
                out.write(reinterpret_cast<char*>(&cap), 4);
            }
        });
    return provenance::finish(f, filename);
}

inline bool exportConservationHistory(
    const std::string& filename,
    const ConservationTracker& tracker,
    const SimulationMetadata& meta = {})
{
    std::ofstream f(filename, std::ios::binary);
    if (!f) return provenance::fail(filename, "could not open FITS");

    if (writePrimaryHDU(f, meta, "conservation",
            {{"PROPER_TIME", "m (c*tau)"}, {"ENERGY_DRIFT", "dimensionless"}}) < 0)
        return false;

    int nRows = (int)tracker.driftHistory.size();
    // 2 doubles = 16 bytes
    writeBinTableHDU(f, "CONSERVATION",
        {"PROPER_TIME", "ENERGY_DRIFT"},
        {"1D",          "1D"},
        {"m",           ""},
        nRows, 16,
        [&](std::ofstream& out) {
            for (auto& [t, d] : tracker.driftHistory) {
                double tv = swapDouble(t);
                double dv = swapDouble(d);
                out.write(reinterpret_cast<char*>(&tv), 8);
                out.write(reinterpret_cast<char*>(&dv), 8);
            }
        },
        {"PROPER_TIME is c*tau in metres (G=c=1), divide by c for seconds.",
                 "ENERGY_DRIFT = (E-E0)/E0, signed and dimensionless."});
    return provenance::finish(f, filename);
}

inline bool exportPrecessionData( // ok so this is just the same as the above but with different columns. I could probably templatize this whole thing but... do I really want to?
    const std::string& filename,
    const PrecessionTracker& tracker,
    const SimulationMetadata& meta = {})
{
    std::ofstream f(filename, std::ios::binary);
    if (!f) return provenance::fail(filename, "could not open FITS");

    if (writePrimaryHDU(f, meta, "precession",
            {{"ORBIT_NUM", "dimensionless"}, {"PERIAPSIS_PHI", "rad"},
             {"PRECESS_RAD", "rad"}, {"PRECESS_DEG", "deg"}}) < 0)
        return false;

    int nRows = (int)tracker.precessionPerOrbit.size(); // number of orbits tracked, which determines the number of rows in the table. This is just the size of the precessionPerOrbit vector, which should have one entry per orbit completed.
    // 1 int32 + 3 doubles = 28 bytes
    writeBinTableHDU(f, "PRECESSION",
        {"ORBIT_NUM", "PERIAPSIS_PHI", "PRECESS_RAD", "PRECESS_DEG"},
        {"1J",        "1D",             "1D",           "1D"},
        {"",          "rad",            "rad",           "deg"},
        nRows, 28,
        [&](std::ofstream& out) {
            for (size_t i = 0; i < tracker.precessionPerOrbit.size(); ++i) {
                int32_t orb = swapInt32((int32_t)(i + 1));
                double phi  = swapDouble( // the phi of the periapsis for this orbit, which is the angle at which the orbit comes closest to the black hole. This is tracked in the PrecessionTracker and updated each time an orbit completes. We need to swap it to big-endian because FITS is a big baby.
                    (i + 1 < tracker.periapsisAngles.size())
                    ? tracker.periapsisAngles[i + 1] : 0.0);
                double pr   = swapDouble(tracker.precessionPerOrbit[i]);
                double pd   = swapDouble(tracker.precessionPerOrbit[i] * 180.0 / M_PI);
                out.write(reinterpret_cast<char*>(&orb), 4); // start of orbit data: write the orbit number as a 32-bit integer
                out.write(reinterpret_cast<char*>(&phi), 8);
                out.write(reinterpret_cast<char*>(&pr),  8);
                out.write(reinterpret_cast<char*>(&pd),  8);
            }
        });
    return provenance::finish(f, filename);
}

/*--------- Bondi-Hoyle accretion history (Ṁ_Bondi, Ṁ_BHL, L_bol) ---------*/
inline bool exportAccretionHistory(
    const std::string& filename,
    const BondiAccretionTracker& tracker,
    const SimulationMetadata& meta = {})
{
    std::ofstream f(filename, std::ios::binary);
    if (!f) return provenance::fail(filename, "could not open FITS"); // "this is not the file you are looking for" 

    if (writePrimaryHDU(f, meta, "accretion",
            {{"TIME", "M (GM/c^3)"}, {"MDOT_BND", "kg/s"}, {"MDOT_BHL", "kg/s"},
             {"L_BOL", "W"}}) < 0)
        return false;

    int nRows = (int)tracker.history.size();
    // 4 doubles = 32 bytes per row: TIME [M], MDOT_BND [kg/s], MDOT_BHL [kg/s], L_BOL [W]
    writeBinTableHDU(f, "ACCRETION",
        {"TIME",   "MDOT_BND",  "MDOT_BHL",  "L_BOL"},
        {"1D",     "1D",         "1D",         "1D"},
        {"",       "kg/s",       "kg/s",       "W"},
        nRows, 32,
        [&](std::ofstream& out) {
            for (const auto& e : tracker.history) {
                double t  = swapDouble(e.t_M);
                double m1 = swapDouble(e.mdotBondi_kgs);
                double m2 = swapDouble(e.mdotBHL_kgs);
                double L  = swapDouble(e.L_bol_W);
                out.write(reinterpret_cast<char*>(&t),  8);
                out.write(reinterpret_cast<char*>(&m1), 8);
                out.write(reinterpret_cast<char*>(&m2), 8);
                out.write(reinterpret_cast<char*>(&L),  8);
            }
        },
        {"TIME is in units of M, no FITS unit for that. Seconds = TIME * M_GEOM / c",
                 "(M_GEOM lives in the primary header)"});
    return provenance::finish(f, filename);
}

/*--------- Gas radial profile snapshot (Bondi-limit ρ, v_rad, c_s vs r) ---------*/
inline bool exportGasRadialProfile(
    const std::string& filename,
    const GasRadialProfile& prof,
    const SimulationMetadata& meta = {})
{
    if (!prof.valid) return provenance::fail(filename, "gas profile is not valid");
    std::ofstream f(filename, std::ios::binary);
    if (!f) return provenance::fail(filename, "could not open FITS");

    if (writePrimaryHDU(f, meta, "gas_profile",
            {{"R", "M (GM/c^2)"}, {"RHO", "kg/m3"}, {"V_RAD", "m/s"}, {"C_S", "m/s"}}) < 0)
        return false;

    int nRows = (int)GasRadialProfile::N_SAMPLES;
    // 4 doubles = 32 bytes per row: R [M], RHO [kg/m^3], V_RAD [m/s], C_S [m/s]
    writeBinTableHDU(f, "GAS_PROF",
        {"R",      "RHO",       "V_RAD",   "C_S"},
        {"1D",     "1D",         "1D",      "1D"},
        {"",       "kg/m3",      "m/s",     "m/s"},
        nRows, 32,
        [&](std::ofstream& out) {
            for (int i = 0; i < nRows; ++i) {
                double r  = swapDouble(prof.r_M[i]);
                double rh = swapDouble(prof.rho_kgm3[i]);
                double vr = swapDouble(prof.vRad_ms[i]);
                double cs = swapDouble(prof.cs_ms[i]);
                out.write(reinterpret_cast<char*>(&r),  8);
                out.write(reinterpret_cast<char*>(&rh), 8);
                out.write(reinterpret_cast<char*>(&vr), 8);
                out.write(reinterpret_cast<char*>(&cs), 8);
            }
        },
        {"R is in units of M, no FITS unit for that. Metres = R * M_GEOM",
                 "(M_GEOM lives in the primary header)"});
    return provenance::finish(f, filename);
}

/*--------- Spectral energy distribution snapshot (multi-color disk) ---------*/
inline bool exportSED(
    const std::string& filename,
    const SEDSnapshot& sed,
    const SimulationMetadata& meta = {})
{
    if (!sed.valid) return provenance::fail(filename, "SED snapshot is not valid");
    std::ofstream f(filename, std::ios::binary);
    if (!f) return provenance::fail(filename, "could not open FITS");

    if (writePrimaryHDU(f, meta, "sed",
            {{"NU", "Hz"}, {"LNU", "W/Hz"}, {"NU_LNU", "W"}}) < 0)
        return false;

    int nRows = (int)SEDSnapshot::N_FREQ;
    // 3 doubles = 24 bytes per row: NU [Hz], LNU [W/Hz], NU_LNU [W]
    writeBinTableHDU(f, "SED",
        {"NU",     "LNU",        "NU_LNU"},
        {"1D",     "1D",          "1D"},
        {"Hz",     "W/Hz",        "W"},
        nRows, 24,
        [&](std::ofstream& out) {
            for (int i = 0; i < nRows; ++i) {
                double nu  = swapDouble(sed.nu_Hz[i]);
                double Lnu = swapDouble(sed.Lnu_WHz[i]);
                double nL  = swapDouble(sed.nuLnu_W[i]);
                out.write(reinterpret_cast<char*>(&nu),  8);
                out.write(reinterpret_cast<char*>(&Lnu), 8);
                out.write(reinterpret_cast<char*>(&nL),  8);
            }
        });
    return provenance::finish(f, filename);
}

} // namespace FITSExport


//   absolute cinema
//         \O/
//          |
//         / \ 