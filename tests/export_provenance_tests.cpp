/*
Author: Liam (0xLiam0920)
Namespace: tests
Purpose: This file contains tests for verifying the correctness of provenance export functionality
Status: drafted
*/
#include "src/2D/2D-simulation/simulation.hpp"
#include "src/3D/bh3d_image_export.hpp"
#include "src/QT-LAUNCHER/data_import.hpp"
#include <QCoreApplication>
#include <QDir>
#include <QTemporaryDir>
#include <QtEndian>
#include <cstring>
#include <limits>
#include <regex>

// note: A lot of this stuff and its structs is copied from either other files (formatting wise) or through flowcharts/planned templates), all mine of course.
// excuse the lack of documentation for that
namespace {

using provenance::Json; 

struct CheckFailure : std::runtime_error {
    using std::runtime_error::runtime_error;
};

void require(bool condition, const std::string& message) {
    if (!condition) throw CheckFailure(message);
}

std::string readBytes(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    require(bool(in), "cannot read " + path);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

void writeBytes(const std::string& path, const std::string& bytes) {
    std::ofstream out(path, std::ios::binary);
    out << bytes;
    out.close();
    require(bool(out), "cannot write fixture " + path);
}

Json csvMetadata(const std::string& path) {
    std::ifstream in(path);
    std::string line;
    std::getline(in, line);
    const std::string prefix = "# AETHERION_PROVENANCE ";
    require(line.starts_with(prefix), "CSV missing provenance preamble: " + path);
    return Json::parse(line.substr(prefix.size()));
}

size_t headerEnd(const std::string& bytes, size_t start) {
    for (size_t pos = start; pos + 80 <= bytes.size(); pos += 80) {
        if (bytes.substr(pos, 8) == "END     ")
            return ((pos + 80 + 2879) / 2880) * 2880;
    }
    throw CheckFailure("FITS header has no END");
}

Json fitsMetadata(const std::string& bytes) {
    std::string json;
    bool started = false;
    for (size_t pos = 0; pos + 80 <= bytes.size(); pos += 80) {
        const std::string card = bytes.substr(pos, 80);
        const std::string key = card.substr(0, 8);
        if (key == "PROVJSON") started = true;
        else if (!started || key != "CONTINUE") continue;

        const size_t quote = card.find('\'', 10);
        require(quote != std::string::npos, "missing FITS string quote");
        std::string part;
        bool closed = false;
        for (size_t i = quote + 1; i < card.size(); ++i) {
            if (card[i] == '\'') {
                if (i + 1 < card.size() && card[i + 1] == '\'') {
                    part += '\'';
                    ++i;
                } else {
                    closed = true;
                    break;
                }
            } else {
                part += card[i];
            }
        }
        require(closed, "truncated FITS long-string card");
        const bool more = !part.empty() && part.back() == '&';
        if (more) part.pop_back();
        json += part;
        if (!more) return Json::parse(json);
    }
    throw CheckFailure("missing or incomplete FITS provenance");
}

template<typename T>
T nativeValue(const std::string& bytes, size_t offset) {
    require(offset + sizeof(T) <= bytes.size(), "truncated binary payload");
    T result;
    std::memcpy(&result, bytes.data() + offset, sizeof(result));
    return result;
}

double fitsDouble(const std::string& bytes, size_t offset) {
    auto bits = qFromBigEndian(nativeValue<std::uint64_t>(bytes, offset));
    double result;
    std::memcpy(&result, &bits, sizeof(result));
    return result;
}

void check2DMetadata(const Json& doc, const provenance::Record& record) {
    require(doc.at("schema_version") == 1, "wrong provenance schema");
    require(doc.at("application").at("name") == "Aetherion", "missing application identity");
    require(doc.at("application").at("version") == AETHERION_VERSION, "wrong compiled version");
    require(doc.at("application").at("git_revision") == AETHERION_GIT_REVISION, "wrong compiled revision");
    require(doc.at("application").at("git_worktree") == AETHERION_GIT_STATE, "wrong worktree identity");
    require(doc.at("exported_at_utc") == record.exportedAtUtc, "batch timestamp changed");
    require(std::regex_match(record.exportedAtUtc,
            std::regex(R"(\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z)")), "timestamp is not UTC ISO 8601");
    require(doc.at("context_available") == true && doc.at("source") == "2D", "missing 2D context");
    require(doc.at("scenario") == "RadialInfall", "wrong research scenario");
    const auto& params = doc.at("parameters");
    require(std::abs(params.at("mass_solar").get<double>() - 12.5) < 1e-12, "mass is not the live custom mass");
    require(params.at("preset_name").is_null(), "custom object was assigned a preset");
    require(params.at("gas_temperature_K") == 2.0e6, "gas temperature missing");
    require(params.at("selected_body").at("label") == record.parameters.at("selected_body").at("label"),
            "body label did not survive escaping/long strings");
    require(doc.at("numerics").at("last_frame_dt_s") == 0.125, "actual timestep missing");
    require(doc.at("numerics").at("body_substep_cap") == 4000, "solver settings missing");
    require(doc.at("units").at("M_geom_m") == record.units.at("M_geom_m"), "unit scale missing");
    require(!doc.at("data").at("column_units").empty(), "column units missing");
}

void testTableExports(const std::string& dir) {
    Simulation sim;
    sim.bh.metric.M = units::solarMassToGeomMeters(12.5);
    sim.gasTemperatureK = 2.0e6;
    sim.gasDensity_kgm3 = 3.0e-19;
    sim.activeScenario = ResearchScenario::RadialInfall;
    sim.bodies.clear();
    sim.bodies.emplace_back(sim.bh.metric, 20.0 * sim.bh.metric.M, 0.2);
    sim.bodies[0].label = "O'Brien, \"alpha\" \xce\xb1\n";
    for (int i = 0; i < 80; ++i) sim.bodies[0].label += "long label ' & ";
    sim.update(0.125);
    const auto record = sim.exportProvenance();
    const std::vector<std::pair<double, double>> trail = {{1.25, 2.5}, {3.75, 4.0}};
    ConservationTracker conservation;
    conservation.driftHistory = {{2.0, 0.01}, {4.0, -0.02}};
    PrecessionTracker precession;
    precession.periapsisAngles = {0.0, 6.5, 13.0};
    precession.precessionPerOrbit = {0.25, -0.125};
    std::vector<PhotonDeflection> deflections(1);
    deflections[0].impactParameter = 10.0;
    deflections[0].deflectionAngle = 0.5;
    deflections[0].deflectionDeg = 28.0;
    deflections[0].captured = true;

    FITSExport::SimulationMetadata fits;
    fits.provenance = record;
    fits.M_BH = 12.5;
    fits.M_geom_m = sim.bh.metric.M;
    fits.valid = true;
    BondiAccretionTracker accretion;
    GasRadialProfile gas;
    gas.snapshot(12.5, 3.0e-19, 1.0e4);
    SEDSnapshot sed;
    sed.snapshot(12.5, 1.0e12);

    require(CSVExport::exportOrbitData(dir + "/orbit.csv", trail, record), "CSV orbit failed");
    require(CSVExport::exportConservationHistory(dir + "/conservation.csv", conservation, record), "CSV conservation failed");
    require(CSVExport::exportPrecessionData(dir + "/precession.csv", precession, record), "CSV precession failed");
    require(CSVExport::exportDeflectionTable(dir + "/deflection.csv", deflections, record), "CSV deflection failed");
    require(FITSExport::exportOrbitData(dir + "/orbit.fits", trail, fits), "FITS orbit failed");
    require(FITSExport::exportConservationHistory(dir + "/conservation.fits", conservation, fits), "FITS conservation failed");
    require(FITSExport::exportPrecessionData(dir + "/precession.fits", precession, fits), "FITS precession failed");
    require(FITSExport::exportDeflectionTable(dir + "/deflection.fits", deflections, fits), "FITS deflection failed");
    require(FITSExport::exportAccretionHistory(dir + "/accretion.fits", accretion, fits), "FITS accretion failed");
    require(FITSExport::exportGasRadialProfile(dir + "/gas_profile.fits", gas, fits), "FITS gas profile failed");
    require(FITSExport::exportSED(dir + "/sed.fits", sed, fits), "FITS SED failed");
    require(BinaryExport::exportOrbitData(dir + "/orbit.bin", trail, record), "binary orbit failed");
    require(BinaryExport::exportConservationHistory(dir + "/conservation.bin", conservation, record), "binary conservation failed");
    require(BinaryExport::exportPrecessionData(dir + "/precession.bin", precession, record), "binary precession failed");
    require(BinaryExport::exportDeflectionTable(dir + "/deflection.bin", deflections, record), "binary deflection failed");

    for (const std::string name : {"orbit", "conservation", "precession", "deflection"}) {
        const auto csv = csvMetadata(dir + "/" + name + ".csv");
        check2DMetadata(csv, record);
        require(csv.at("data").at("dataset") == name && csv.at("data").at("format") == "CSV",
                "CSV dataset identity incorrect");
        const auto binary = Json::parse(readBytes(dir + "/" + name + ".bin.provenance.json"));
        check2DMetadata(binary, record);
        require(binary.at("data").at("dataset") == name && binary.at("data").at("format") == "Binary",
                "binary dataset identity incorrect");
        require(binary.at("artifact") == name + ".bin", "sidecar not associated with its payload");
    }
    const std::vector<std::pair<std::string, int>> tables = {
        {"orbit", 2}, {"conservation", 2}, {"precession", 2}, {"deflection", 1},
        {"accretion", 0}, {"gas_profile", GasRadialProfile::N_SAMPLES}, {"sed", SEDSnapshot::N_FREQ}
    };
    for (const auto& [name, count] : tables) {
        const auto path = dir + "/" + name + ".fits";
        const auto bytes = readBytes(path);
        require(bytes.size() % 2880 == 0, "FITS block alignment changed");
        const auto metadata = fitsMetadata(bytes);
        check2DMetadata(metadata, record);
        require(metadata.at("data").at("dataset") == name, "FITS dataset identity incorrect");
        const size_t primaryEnd = headerEnd(bytes, 0);
        require(primaryEnd > 2880, "fixture did not exercise a multi-block primary HDU");
        const size_t dateOffset = bytes.find("DATE    = ");
        require(dateOffset < primaryEnd && dateOffset % 80 == 0, "WARNING: FITS DATE card missing");
        const auto dateCard = bytes.substr(dateOffset, 80);
        std::smatch dateMatch;
        require(std::regex_search(dateCard, dateMatch,
                    std::regex(R"(^DATE    = '(\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2})')")),
                "FITS DATE must omit the UTC timezone suffix");
        require(dateMatch[1].str() + "Z" == metadata.at("exported_at_utc").get<std::string>(),
                "WARNING: FITS DATE differs from the unchanged JSON UTC timestamp");
        int rows = -1;
        const auto offset = data_import::fitsDataOffset(QString::fromStdString(path), &rows);
        require(offset == static_cast<qint64>(headerEnd(bytes, primaryEnd)) && rows == count,
                "in-app FITS importer lost table offset/rows");
        if (name == "orbit")
            require(fitsDouble(bytes, offset) == 1.25 && fitsDouble(bytes, offset + 8) == 2.5,
                    "FITS payload changed");
    }
    const auto csvRows = data_import::parseCSV(QString::fromStdString(dir + "/orbit.csv"));
    require(csvRows.size() == 2 && csvRows[0][0] == 1.25 && csvRows[1][1] == 4.0,
            "in-app CSV importer treated metadata as data");
    const auto orbit = readBytes(dir + "/orbit.bin");
    require(orbit.size() == 40 && nativeValue<std::uint64_t>(orbit, 0) == 2 &&
            nativeValue<double>(orbit, 8) == 1.25 && nativeValue<double>(orbit, 32) == 4.0,
            "legacy binary orbit layout changed");
    const auto cons = readBytes(dir + "/conservation.bin");
    require(cons.size() == 40 && nativeValue<double>(cons, 32) == -0.02,
            "legacy binary conservation layout changed");
    const auto prec = readBytes(dir + "/precession.bin");
    require(prec.size() == 24 && nativeValue<double>(prec, 16) == -0.125,
            "legacy binary precession layout changed");
    const auto defl = readBytes(dir + "/deflection.bin");
    require(defl.size() == 33 && nativeValue<double>(defl, 8) == 10.0 &&
            nativeValue<std::uint8_t>(defl, 32) == 1, "legacy binary deflection layout changed");

    sim.selectedBodyIdx = -1;
    require(sim.exportProvenance().parameters.at("selected_body").is_null(), "invalid selection used as a body");
    require(sim.exportAllCSV() == "No data to export" && sim.exportAllBinary() == "No data to export",
            "empty export behavior changed");
    std::cout << "[PASS] provenance: all 15 table exports retain live context, units and payload layouts\n";
}

void testImportCompatibility(const std::string& dir) {
    const auto csv = dir + "/legacy.csv";
    writeBytes(csv, "\n# note,999,888\nworldX,worldY\n1.25,2.5\n# note,777,666\n3.75,4\n");
    const auto rows = data_import::parseCSV(QString::fromStdString(csv));
    require(rows.size() == 2 && rows[0].size() == 2 && rows[1][0] == 3.75,
            "legacy CSV/comments no longer import");

    const auto modern = readBytes(dir + "/orbit.fits");
    std::string primary;
    for (std::string card : {"SIMPLE  =                    T", "BITPIX  =                    8",
                            "NAXIS   =                    0", "EXTEND  =                    T", "END"}) {
        card.resize(80, ' ');
        primary += card;
    }
    primary.resize(2880, ' ');
    const auto legacy = dir + "/legacy.fits";
    writeBytes(legacy, primary + modern.substr(headerEnd(modern, 0)));
    int count = 0;
    require(data_import::fitsDataOffset(QString::fromStdString(legacy), &count) == 5760 && count == 2,
            "legacy one-block primary HDU no longer imports");
    writeBytes(dir + "/truncated.fits", primary.substr(0, 250));
    require(data_import::fitsDataOffset(QString::fromStdString(dir + "/truncated.fits"), &count) == -1,
            "truncated FITS header accepted");
    std::cout << "[PASS] provenance: legacy CSV/FITS imports still work; truncated headers are rejected\n";
}

void testImageExport(const std::string& dir) {
    PhysicsSnapshot snap{};
    snap.profileName = "Custom \"snapshot\"";
    snap.massSolar = 12.5;
    snap.bhRadius = 1.8f;
    snap.bhSpin = 0.9f;
    snap.cameraPos = {0.0f, 7.0f, 27.0f};
    snap.cameraDir = {0.0f, 0.0f, -1.0f};
    snap.cameraUp = {0.0f, 1.0f, 0.0f};
    snap.fov = 60.0f;
    snap.dt = 0.125f;
    snap.scientificMode = true;
    snap.cinematicMode = true;
    snap.maxSteps = 300;
    auto record = bh3d::imageProvenance(snap, 2, 8, true, true);
    const std::uint8_t pixels[] = {12, 34, 56, 255, 78, 90, 123, 255};
    sf::Image image(sf::Vector2u{2, 1}, pixels);
    const std::string path = dir + "/capture.png";
    require(bh3d::saveBeautyShotImage(path, image, record), "PNG + provenance failed");
    sf::Image restored;
    require(restored.loadFromFile(path) && restored.getSize() == image.getSize() &&
            std::memcmp(restored.getPixelsPtr(), pixels, sizeof(pixels)) == 0, "PNG pixels changed");
    auto doc = Json::parse(readBytes(path + ".provenance.json"));
    require(doc.at("source") == "3D" && doc.at("scenario") == snap.profileName, "PNG scene missing");
    require(doc.at("data").at("width_px") == 2 && doc.at("data").at("height_px") == 1, "PNG dimensions wrong");
    require(doc.at("parameters").at("black_hole").at("radius") == snap.bhRadius, "PNG live radius missing");
    require(doc.at("numerics").at("max_ray_steps") == 300 &&
            doc.at("numerics").at("samples") == 8 && doc.at("numerics").at("scientific_mode") == true,
            "PNG capture settings missing");
    require(doc.at("parameters").at("bloom").at("exposure") == 1.0, "scientific display settings wrong");
    snap.scientificMode = false;
    snap.maxSteps = 200;
    record = bh3d::imageProvenance(snap, 1, 1, false, false);
    require(bh3d::saveBeautyShotImage(path, image, record), "PNG overwrite failed");
    doc = Json::parse(readBytes(path + ".provenance.json"));
    require(doc.at("numerics").at("scientific_mode") == false &&
            doc.at("numerics").at("samples") == 1, "PNG overwrite retained stale provenance");
    require(doc.at("numerics").at("cinematic_mode") == false &&
            doc.at("parameters").at("bloom").at("enabled") == false,
            "PNG used stale snapshot flags instead of the active render pipeline");
    std::cout << "[PASS] provenance: PNG pixels unchanged; sidecar records actual scene and capture settings\n";
}

void testFailures(const std::string& dir) {
    const std::vector<std::pair<double, double>> trail = {{1.0, 2.0}};
    const auto blocked = dir + "/blocked.bin";
    writeBytes(blocked, "previous payload");
    require(QDir().mkdir(QString::fromStdString(blocked + ".provenance.json")), "cannot block sidecar");
    require(!BinaryExport::exportOrbitData(blocked, trail) && readBytes(blocked) == "previous payload",
            "sidecar failure reported success or replaced the old payload");
    const auto blockedPNG = dir + "/blocked.png";
    require(QDir().mkdir(QString::fromStdString(blockedPNG + ".provenance.json")), "cannot block PNG sidecar");
    sf::Image image(sf::Vector2u{1, 1}, sf::Color::White);
    require(!bh3d::saveBeautyShotImage(blockedPNG, image, {}), "PNG sidecar failure reported success");
    const auto badPayload = dir + "/directory.bin";
    require(QDir().mkdir(QString::fromStdString(badPayload)), "cannot block binary payload");
    require(!BinaryExport::exportOrbitData(badPayload, trail) &&
            !std::filesystem::exists(badPayload + ".provenance.json"), "failed payload retained provenance");
    require(!CSVExport::exportOrbitData(dir + "/missing/data.csv", trail), "CSV open failure reported success");
    require(!FITSExport::exportOrbitData(dir + "/missing/data.fits", trail), "FITS open failure reported success");

    provenance::Record invalid;
    invalid.parameters["bad"] = std::numeric_limits<double>::infinity();
    require(!BinaryExport::exportOrbitData(dir + "/invalid.bin", trail, invalid),
            "non-finite provenance silently became null");
    invalid.parameters.clear();
    invalid.scenario = std::string(1, static_cast<char>(0xff));
    require(!CSVExport::exportOrbitData(dir + "/invalid.csv", trail, invalid),
            "invalid UTF-8 provenance was silently accepted");
    require(CSVExport::exportOrbitData(dir + "/no-context.csv", trail), "context-free CSV failed");
    const auto missing = csvMetadata(dir + "/no-context.csv");
    require(missing.at("context_available") == false && missing.at("source") == "unspecified",
            "missing simulation context was presented as known");
    std::cout << "[PASS] provenance: payload/sidecar/metadata failures are explicit and never report success\n";
}

} // namespace

int main(int argc, char** argv) {
    QCoreApplication app(argc, argv);
    QTemporaryDir temp;
    try {
        require(temp.isValid(), "cannot create temporary export directory");
        const auto dir = temp.path().toStdString();
        testTableExports(dir);
        testImportCompatibility(dir);
        testImageExport(dir);
        testFailures(dir);
    } catch (const CheckFailure& e) {
        std::cerr << "[FAIL] export provenance: " << e.what() << "\n";
        return 1;
    } catch (const Json::exception& e) {
        std::cerr << "[FAIL] export provenance JSON: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
