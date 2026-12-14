
/*
Author: Liam (0xLiam0920)
Namespace: bh3d
Purpose: This file provides functions for exporting 3D black hole images with provenance metadata
Status: drafted
*/
#pragma once

#include "bh3d_simulationstates.hpp"
#include "config.hpp"
#include "../common/core/export_provenance.hpp"
#include <SFML/Graphics/Image.hpp>

namespace bh3d {

inline cfg::BloomConfig sceneBloomConfig(bool scientificMode) {
    auto bloom = cfg::cinematicBloom();
    if (scientificMode) {
        bloom.threshold = 1.5f;
        bloom.intensity = 0.15f;
        bloom.exposure = 1.0f;
    }
    return bloom;
}

inline provenance::Json imageVector(const glm::vec3& v) {
    return {v.x, v.y, v.z};
}

inline provenance::Json imageVectors(const std::vector<glm::vec3>& values) {
    auto result = provenance::Json::array();
    for (const auto& v : values) result.push_back(imageVector(v));
    return result;
}

inline provenance::Record imageProvenance(const PhysicsSnapshot& snap, int scale, int samples,
                                         bool cinematicPipeline, bool scientificBloom) {
    provenance::Record record;
    record.source = "3D";
    record.scenario = snap.profileName;
    record.parameters = {
        {"profile_mass_solar", snap.massSolar},
        {"camera", {
            {"position", imageVector(snap.cameraPos)}, {"direction", imageVector(snap.cameraDir)},
            {"up", imageVector(snap.cameraUp)}, {"fov_degrees", snap.fov}, {"roll_rad", snap.roll}
        }},
        {"time", {
            {"elapsed_s", snap.totalTime}, {"animation_time", snap.animTime},
            {"animation_speed", snap.animSpeed}, {"last_frame_dt_s", snap.dt}
        }},
        {"black_hole", {
            {"radius", snap.bhRadius}, {"position", imageVector(snap.bhPosition)},
            {"spin", snap.bhSpin}, {"horizonless", snap.horizonlessObject}
        }},
        {"disk", {
            {"inner_radius", snap.diskInnerRadius}, {"outer_radius", snap.diskOuterRadius},
            {"half_thickness", snap.diskHalfThickness}, {"peak_temperature_K", snap.diskPeakTemp},
            {"display_temperature_inner_K", snap.diskDisplayTempInner},
            {"display_temperature_outer_K", snap.diskDisplayTempOuter},
            {"saturation_inner", snap.diskSatBoostInner}, {"saturation_outer", snap.diskSatBoostOuter},
            {"physical_color", snap.diskPhysicalColor}
        }},
        {"jets", {
            {"enabled", snap.jetsEnabled}, {"radius", snap.jetRadius},
            {"length", snap.jetLength}, {"color", imageVector(snap.jetColor)}
        }},
        {"blr", {
            {"enabled", snap.blrEnabled}, {"inner_radius", snap.blrInnerRadius},
            {"outer_radius", snap.blrOuterRadius}, {"thickness", snap.blrThickness},
            {"strength", snap.blrStrength}
        }},
        {"orbiting_bodies", {
            {"enabled", snap.orbBodyEnabled}, {"positions", imageVectors(snap.orbBodyPositions)},
            {"radii", snap.orbBodyRadii}, {"colors", imageVectors(snap.orbBodyColors)},
            {"types", snap.orbBodyTypes}, {"masses_solar", snap.orbBodyMasses},
            {"labels", snap.orbBodyLabels}, {"true_scale", snap.trueScaleMode},
            {"barycentric", snap.barycentricMode}
        }},
        {"secondary_black_hole", {
            {"active", snap.secBHActive}, {"spin", snap.secBHSpin},
            {"disk_normal", imageVector(snap.secBHDiskNormal)},
            {"disk_inner_radius", snap.secBHDiskInner}, {"disk_outer_radius", snap.secBHDiskOuter},
            {"disk_strength", snap.secBHDiskStrength},
            {"color_inner", imageVector(snap.secBHColorInner)}, {"color_outer", imageVector(snap.secBHColorOuter)},
            {"jets_enabled", snap.secBHShowJets}, {"jet_color", imageVector(snap.secBHJetColor)},
            {"jet_radius", snap.secBHJetRadius}, {"jet_length", snap.secBHJetLength}
        }},
        {"envelope", {
            {"enabled", snap.bhStarEnabled}, {"radius", snap.bhStarEnvelopeRadius},
            {"core_radius", snap.bhStarCoreRadius}, {"density", snap.bhStarDensity},
            {"color_inner", imageVector(snap.bhStarColorInner)}, {"color_outer", imageVector(snap.bhStarColorOuter)},
            {"neutron_core", snap.bhStarNeutronCore}, {"core_color", imageVector(snap.bhStarCoreColor)}
        }},
        {"effects", {
            {"doppler", snap.dopplerEnabled}, {"blueshift", snap.blueshiftEnabled},
            {"corona", snap.coronaEnabled}, {"host_galaxy", snap.hostGalaxyEnabled},
            {"lab", snap.labEnabled}, {"cgm", snap.cgmEnabled}
        }},
        {"merger_active", snap.mergerActive},
        {"merger_inspiral", snap.mergerInspiral}
    };
    // The active pipeline can change between the last snapshot and an F12 event.
    const auto bloom = sceneBloomConfig(scientificBloom);
    record.parameters["bloom"] = {
        {"enabled", cinematicPipeline}, {"threshold", bloom.threshold},
        {"soft_knee", bloom.softKnee}, {"intensity", bloom.intensity},
        {"exposure", bloom.exposure}, {"mip_weights", bloom.mipWeights}
    };
    record.numerics = {
        {"scientific_mode", snap.scientificMode}, {"cinematic_mode", cinematicPipeline},
        {"ray_model", snap.scientificMode ? "Schwarzschild null geodesic" : "cinematic approximate bending"},
        {"ray_integrator", snap.scientificMode
            ? (cinematicPipeline ? "RK4" : "velocity-Verlet") : "shader-defined"},
        {"max_ray_steps", snap.maxSteps},
        {"capture_scale", scale}, {"samples", samples},
        {"sampling", samples == 1 ? "zero pixel jitter" : "Halton bases 2,3; indices 1..samples"},
        {"history", "Rendered snapshot only; input history, external textures and GPU state are not archived"}
    };
    record.units = {
        {"length", "3D world units (profile Rs scale), not metres"},
        {"secondary_disk_and_jet_sizes", "multiples of secondary radius"},
        {"profile_mass", "solar masses; visual merger growth does not update the profile mass"},
        {"temperature", "K"}, {"camera_fov", "deg"}, {"camera_roll", "rad"},
        {"pixel_values", "display-transformed RGBA8, not absolute radiance"}
    };
    return record;
}

inline bool saveBeautyShotImage(const std::string& filename, const sf::Image& image,
                               const provenance::Record& record) {
    auto doc = provenance::document(record, "PNG", "beauty_shot", provenance::Json::object());
    doc["data"]["width_px"] = image.getSize().x;
    doc["data"]["height_px"] = image.getSize().y;
    doc["data"]["pixel_format"] = "RGBA8";
    return provenance::writeWithSidecar(filename, doc, [&] {
        return image.saveToFile(filename) ? true : provenance::fail(filename, "could not save PNG");
    });
}

} 
