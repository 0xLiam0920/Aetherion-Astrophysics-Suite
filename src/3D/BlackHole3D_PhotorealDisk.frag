// BlackHole3D_PhotorealDisk.frag
// Physics implemented:
//   - Novikov-Thorne relativistic Kerr disk (Page & Thorne 1974): spin-dependent
//     flux F(r,a*) with exact Bardeen ISCO; T(r) ∝ F(r,a*)^(1/4)
//   - Keplerian orbital velocity: v/c = √(Rs/(2r))
//   - Special relativistic Doppler factor: D = 1/(γ(1 - v·cosθ))
//   - Doppler surface brightness: I ∝ D^3 (relativistic beaming, full strength)
//   - Gravitational redshift: g = √(1 - Rs/r) applied as Planck temperature shift
//   - Kerr geodesic deflection: velocity Verlet integrator, Schwarzschild 1/r²
//     + Lense-Thirring frame-dragging a*(Rs²/r³)(ω̂×r̂)
//   - Photon ring step refinement near r
//   - Disk self-shadowing via near-plane optical depth accumulation
//   - Beer-Lambert volumetric absorption for BLR and jets
//   - Synchrotron jet with spectral aging, expansion, and exponential fade
//   - Relativistic jet with bulk Lorentz factor Γ
// ============================================================================

#version 330 core

in vec2 fragUV;
out vec4 FragColor;

uniform sampler2D backgroundTex;
uniform sampler2D diskTex;       // Unused (kept for compatibility)
// resolution, spinParameter, blackHoleRadius, blackHolePos, disk radii,
// showDoppler, uTime, getRayDir() and hash12() live in bh3d_physics.glsl
// (injected after #version by initShaders(); QUALITY is 1 for this shader).
uniform vec2 pixelJitter;         // Sub-pixel ray offset [px] for progressive/SSAA accumulation
uniform vec3 cameraPos;
uniform vec3 cameraDir;
uniform vec3 cameraUp;
uniform float fov;
uniform int   horizonlessObject;

uniform float diskHalfThickness;

uniform vec3  jetColor;

uniform int showBlueshift;      // Toggle gravitational blueshift of background (U key)

// BLR (Broad Line Region) parameters

// Per-preset disk color parameters
// diskPeakTemp (physical peak temperature [K]) lives in bh3d_physics.glsl.
uniform float diskDisplayTempInner;  // Display temp at inner disk [K]
uniform float diskDisplayTempOuter;  // Display temp at outer disk [K]
uniform float diskSatBoostInner;     // Saturation multiplier at outer edge
uniform float diskSatBoostOuter;     // Saturation multiplier at inner edge

// Physical colour mode
uniform int         showPhysicalDiskColor; // 1 = NT+Doppler+grav CIE LUT path
uniform sampler2D   blackbodyLUT;         // 256×1 sRGB blackbody, 1000–40000 K
uniform int         showCorona;           // 1 = draw the X-ray corona haze

// Orbiting bodies
const int MAX_ORB_BODIES = 10;
uniform vec3  orbBodyPos[MAX_ORB_BODIES];      // Positions of orbiting bodies [Rs units]
uniform float orbBodyRadius[MAX_ORB_BODIES];   // Radii of the bodies [Rs units]
uniform vec3  orbBodyColor[MAX_ORB_BODIES];    // Base colors of the bodies
uniform int   orbBodyType[MAX_ORB_BODIES];     // Visual archetype (see BODY_* constants)
uniform int   numOrbBodies;                    // Number of active orbiting bodies
uniform int   showOrbBody;                     // Toggle body visibility
uniform int   maxStepsOverride; // Runtime step limit (200=fast, 300=cinematic)

// Body type constants, must mirror profiles::GalaxyBody3DType (presets.hpp).
#define BODY_STAR      0
#define BODY_GASCLOUD  1
#define BODY_CLUSTER   2
#define BODY_DGAL      3
#define BODY_NEUTRON   4
#define BODY_WDWARF    5
#define BODY_COMPANION 6
// Secondary black hole used by the visual merger system. Has no
// GalaxyBody3DType counterpart, it is injected as a transient body
// (type int 7) only while a merger is in progress. Rendered as a dark
// event-horizon silhouette ringed by a bright photon ring.
#define BODY_BLACKHOLE 7

// Large-scale structures
uniform int   showHostGalaxy;                  // Toggle host galaxy visibility
uniform float hostGalaxyRadius;                // Radius of host galaxy [kpc, scaled]
uniform vec3  hostGalaxyColor;                 // Color of host galaxy
uniform int   showLAB;                         // Toggle Lyman-alpha Blob visibility
uniform vec3  labPos;                          // Position of LAB [kpc, scaled]
uniform float labRadius;                       // Radius of LAB [kpc, scaled]
uniform vec3  labColor;                        // Color of LAB
uniform int   showCGM;                         // Toggle Circumgalactic Medium visibility
uniform float cgmRadius;                       // Radius of CGM [kpc, scaled]
uniform vec3  cgmColor;                        // Color of CGM

// ===================== Black hole star (quasi-star) ========================
// DEFINITION: A dense, very red, pseudo-star the size of our solar system cloaking the EH,
// with a dark core where the shadow reads through. It's a replacement for the disk here.
uniform int   showBHStar;              // 1 = render the envelope (MoM-BH*-1 etc.)
uniform float bhStarEnvelopeRadius;    // Outer envelope radius [Rs]
uniform float bhStarCoreRadius;        // Dark inner cavity radius [Rs]
uniform vec3  bhStarColorInner;        // Warm inner glow colour
uniform vec3  bhStarColorOuter;        // Balmer-break deep red edge colour
uniform float bhStarDensity;           // Overall opacity / emission scaler
uniform int   bhStarNeutronCore;        // Cheap fix for TZ object to work
uniform vec3  bhStarCoreColor;          // Hot NS photosphere colour

// Inspiralling secondary black hole's own look (accretion disk / spin / jets)
// so a merger companion matches how it renders as a standalone primary. The
// disk and jet sizes below are ratios of the secondary's radius, scaled here.
uniform int   secBHActive;                     // 1 -> draw the rich secondary disk
uniform vec3  secBHDiskNormal;                 // Secondary disk-plane normal (unit)
uniform float secBHSpin;                       // a* -> photon-ring tightness
uniform float secBHDiskInner;                  // Inner disk radius x secondary radius
uniform float secBHDiskOuter;                  // Outer disk radius x secondary radius
uniform float secBHDiskStrength;               // Overall disk brightness (0 = none)
uniform vec3  secBHColorInner;                 // Precomputed inner disk colour
uniform vec3  secBHColorOuter;                 // Precomputed outer disk colour
uniform int   secBHShowJets;                   // 1 -> draw relativistic jets
uniform vec3  secBHJetColor;                   // Jet colour
uniform float secBHJetRadius;                  // Jet radius x secondary radius
uniform float secBHJetLength;                  // Jet length x secondary radius

// ============================================================================
// PHYSICAL CONSTANTS (in simulation units where Rs = 1)
// ============================================================================
// Photon sphere radius (Schwarzschild): 1.5 Rs
const float PHOTON_SPHERE = 1.5;
// Speed of light = 1 in natural units

const int   MAX_STEPS = 300;  // Compile-time max (cinematic ceiling)
const float MAX_DIST  = 250.0;  // Larger for TON 618 scale (disk 40Rs, BLR 30Rs, jets 40Rs)
const float EPSILON   = 1e-5;
const float PI        = 3.14159265359;

// ============================================================================
// RAY-SPHERE INTERSECTION
// ============================================================================
// Returns t of closest intersection (or -1 if miss)
float intersectSphere(vec3 ro, vec3 rd, vec3 center, float radius) {
    vec3 oc = ro - center;
    float b = dot(oc, rd);
    float c = dot(oc, oc) - radius * radius;
    float disc = b * b - c;
    if (disc < 0.0) return -1.0;
    float sqrtDisc = sqrt(disc);
    float t0 = -b - sqrtDisc;
    float t1 = -b + sqrtDisc;
    if (t0 > EPSILON) return t0;
    if (t1 > EPSILON) return t1;
    return -1.0;
}

// Forward declaration: defined further down (depends on noise utilities).
float fbm3D(vec3 p, int octaves);
float hash13(vec3 p);

// True for body archetypes that have a hard photospheric surface and
// occlude what's behind them. Diffuse / extended objects (gas clouds,
// star clusters, dwarf galaxies) are rendered as additive volumes
// instead, they don't block anything behind them.
bool isOpaqueBody(int t) {
    return t == BODY_STAR     || t == BODY_COMPANION
        || t == BODY_NEUTRON  || t == BODY_WDWARF
        || t == BODY_BLACKHOLE;
}

// Shared helper: classic Eddington-style photosphere shading used for any
// body that is essentially a star with limb darkening + granulation.
// `granScale` controls cell size (smaller = bigger cells), `granAmp` the
// brightness mottling, `tintHot/tintLimb` the centre/limb colour mix, and
// `bright` the HDR multiplier feeding bloom.
vec3 shadeStarSurface(vec3 hitPos, vec3 normal, vec3 bodyCenter,
                      vec3 bodyColor, float granScale, float granAmp,
                      vec3 tintHot, vec3 tintLimb, float bright)
{
    float rBH  = length(hitPos - blackHolePos);
    float rs   = blackHoleRadius;
    float grav = sqrt(max(1.0 - rs / rBH, 0.05));

    vec3  viewDir = normalize(hitPos - cameraPos);
    float mu      = max(dot(normal, -viewDir), 0.0);
    float limb    = 0.4 + 0.6 * mu;                       // Eddington

    vec3  surfP = (hitPos - bodyCenter) * granScale;
    float gran  = fbm3D(surfP, 3);
    float granMod = (1.0 - granAmp) + (2.0 * granAmp) * gran;

    vec3 hot  = mix(bodyColor, tintHot,  0.55);
    vec3 limT = mix(bodyColor, tintLimb, 0.35);
    vec3 photo = mix(limT, hot, mu);

    // Tidal reddening near the BH
    float tidal = smoothstep(3.0, 1.5, rBH / rs);
    photo = mix(photo, vec3(1.0, 0.3, 0.1), tidal * 0.6);

    return photo * (limb * granMod * bright) * grav;
}

// Type-aware surface shading. Dispatches to the right archetype renderer.
// Only called for bodies that actually have a hard surface (see isOpaqueBody).
vec3 shadeOrbBody(int type, vec3 hitPos, vec3 normal,
                  vec3 bodyCenter, vec3 bodyColor)
{
    if (type == BODY_BLACKHOLE) {
        // Secondary event horizon: pure black silhouette. All the visual
        // interest (photon ring, accretion glow) is additive and handled
        // in orbBodyEmission so the shadow itself stays perfectly dark.
        return vec3(0.0);
    }
    if (type == BODY_NEUTRON) {
        // Neutron star surface: ultra-hot fluid crust, sharp limb, no
        // granulation. We keep a hot core glow but let the body's tint
        // dominate so identifying colors (e.g. magenta BLPSR) read clearly.
        vec3  view = normalize(hitPos - cameraPos);
        float mu   = max(dot(normal, -view), 0.0);
        float limb = 0.55 + 0.45 * mu;
        // Soft white core, falling off toward the limb where the body
        // colour saturates, gives a glowing-but-coloured pulsar look.
        vec3  hot  = mix(bodyColor, vec3(1.0), pow(mu, 2.0) * 0.6);
        return hot * limb * 14.0;
    }
    if (type == BODY_WDWARF) {
        // White dwarf: very small, intense blue-white photosphere with
        // mild limb darkening, no visible granulation.
        vec3  view = normalize(hitPos - cameraPos);
        float mu   = max(dot(normal, -view), 0.0);
        float limb = 0.5 + 0.5 * mu;
        vec3  hot  = mix(bodyColor, vec3(1.0), 0.7);
        return hot * limb * 10.0;
    }
    if (type == BODY_COMPANION) {
        // Companion stars: typical late-type giant, bigger granules,
        // stronger limb reddening, slightly cooler.
        return shadeStarSurface(hitPos, normal, bodyCenter, bodyColor,
                                3.0, 0.20,
                                vec3(1.0, 0.95, 0.85),
                                vec3(1.0, 0.55, 0.20),
                                5.0);
    }
    // Default: BODY_STAR, Sun-like main-sequence photosphere.
    return shadeStarSurface(hitPos, normal, bodyCenter, bodyColor,
                            4.0, 0.15,
                            vec3(1.0),
                            vec3(1.0, 0.55, 0.20),
                            6.0);
}

// Analytic accretion disk + photon ring + optional jets for the inspiralling
// secondary black hole, giving it the colour / size / spin / jet identity of
// its standalone profile counterpart. This is NOT a second geodesic re-trace:
// the disk is a tilted billboard annulus, Doppler-shaded, so the secondary
// reads clearly as "that black hole" without doubling the ray-march cost.
vec3 secondaryBHEmission(vec3 ro, vec3 rd, vec3 c, float r) {
    vec3 result = vec3(0.0);
    vec3 n = normalize(secBHDiskNormal);

    // Ray's closest approach to the horizon centre (drives the shadow gate,
    // photon ring and glow).
    vec3  toBody   = c - ro;
    float sClosest = max(dot(toBody, rd), 0.0);
    float dPerp    = length((ro + rd * sClosest) - c);

    // ---- Accretion disk (tilted annulus) ----
    if (secBHDiskStrength > 0.0) {
        float rIn  = r * secBHDiskInner;
        float rOut = r * secBHDiskOuter;
        float denom = dot(rd, n);
        if (abs(denom) > 1e-4) {
            float tHit = dot(c - ro, n) / denom;
            if (tHit > 0.0) {
                vec3  P   = ro + rd * tHit;
                vec3  rel = P - c;
                float rad = length(rel);
                if (rad > rIn * 0.55 && rad < rOut) {
                    float tRad = clamp((rad - rIn) / max(rOut - rIn, 1e-3), 0.0, 1.0);
                    // In-plane basis: radial (u) and prograde tangential (velDir).
                    vec3 u      = normalize(rel - n * dot(rel, n));
                    vec3 velDir = normalize(cross(n, u));
                    // Radial colour gradient (inner hot → outer cool).
                    float gRad = pow(1.0 - tRad, 0.5);
                    vec3  col  = mix(secBHColorOuter, secBHColorInner, gRad);
                    // Locally-measured orbital speed v = sqrt(M/(rad-2M)) = sqrt(r/(2(rad-r))),
                    // not the coordinate-Keplerian sqrt(r/(2 rad)) (diverges from it near the ISCO).
                    float v   = clamp(sqrt(0.5 * r / max(rad - r, 0.05 * r)), 0.0, 0.95);
                    float cth = dot(velDir, -rd);
                    float gam = 1.0 / sqrt(max(1.0 - v * v, 0.01));
                    float D   = 1.0 / (gam * (1.0 - v * cth));
                    if (showDoppler == 0) D = 1.0;
                    D = clamp(D, 0.35, 3.0);
                    // Approaching side shifts blue/bright, receding side red/dim.
                    col = mix(col, vec3(0.60, 0.75, 1.0), clamp((D - 1.0) * 0.5, 0.0, 0.5));
                    col = mix(col, vec3(0.90, 0.35, 0.15), clamp((1.0 - D) * 0.6, 0.0, 0.5));
                    float beam = pow(D, 2.5);
                    // Rotating spiral / brightness structure.
                    float ang    = atan(dot(rel, velDir), dot(rel, u));
                    float omega  = 1.4 * pow(max(rad, rIn), -1.5);
                    float phase  = ang + uTime * omega;
                    float spiral = 0.6 + 0.4 * pow(0.5 + 0.5 * sin(phase * 2.0
                                 - log(max(rad / rIn, 0.01)) * 4.0), 2.0);
                    float bright = 0.35 + 0.65 * pow(1.0 - tRad, 1.3);
                    float edge   = smoothstep(rIn * 0.55, rIn * 0.85, rad)
                                 * smoothstep(rOut, rOut * 0.80, rad);
                    // Keep the shadow core dark: fade the disk out over the
                    // horizon interior so it wraps the rim (lensed look) rather
                    // than painting over the silhouette.
                    float shadowGate = smoothstep(r * 0.5, r * 0.82, dPerp);
                    result += col * (bright * beam * spiral * edge
                                   * shadowGate * secBHDiskStrength * 3.0);
                }
            }
        }
    }

    // ---- Photon ring (spin-tightened) + warm rim glow ----
    {
        float outside = smoothstep(r * 0.82, r * 1.0, dPerp);
        float ringR   = r * mix(1.14, 1.02, clamp(secBHSpin, 0.0, 1.0));
        float dR      = dPerp - ringR;
        float ringW   = r * 0.14;
        float ring    = exp(-dR * dR / (ringW * ringW));
        float glow    = exp(-max(dPerp - r, 0.0) / (r * 0.9));
        vec3  ringCol = mix(vec3(1.0, 0.84, 0.52), secBHColorInner, 0.5);
        result += (ringCol * ring * 3.2 + ringCol * glow * 0.35) * outside;
    }

    // ---- Relativistic jets (two opposed cones along the disk normal) ----
    if (secBHShowJets == 1) {
        float jLen = r * secBHJetLength;
        float jRad = r * secBHJetRadius;
        for (int sgn = 0; sgn < 2; ++sgn) {
            vec3  axis = (sgn == 0) ? n : -n;
            vec3  w    = ro - c;
            float a = dot(rd, rd);
            float b = dot(rd, axis);
            float e = dot(axis, axis);
            float d = dot(rd, w);
            float f = dot(axis, w);
            float denomJ = a * e - b * b;
            if (abs(denomJ) > 1e-4) {
                float tc = (b * f - e * d) / denomJ;   // param along ray
                float sc = (a * f - b * d) / denomJ;   // param along axis
                if (tc > 0.0 && sc > 0.0 && sc < jLen) {
                    vec3  pRay  = ro + rd * tc;
                    vec3  pAxis = c + axis * sc;
                    float dAx   = length(pRay - pAxis);
                    float widen = jRad * (0.5 + 0.8 * (sc / jLen));  // slight flare
                    float prof  = exp(-dAx * dAx / (2.0 * widen * widen));
                    float fade  = 1.0 - sc / jLen;
                    result += secBHJetColor * (prof * fade * 2.0);
                }
            }
        }
    }
    return result;
}

// Additive volumetric / glow contribution from one orbiting body for the
// current ray. Used for both opaque and extended bodies, opaque ones get
// a corona halo, extended ones get a soft Gaussian volume in place of a
// surface. Returns RGB to add to the scene.
vec3 orbBodyEmission(int idx, vec3 ro, vec3 rd) {
    int   type = orbBodyType[idx];
    vec3  c    = orbBodyPos[idx];
    float r    = orbBodyRadius[idx];
    vec3  col  = orbBodyColor[idx];

    // Closest approach of the ray to the body centre.
    vec3  toBody   = c - ro;
    float sClosest = max(dot(toBody, rd), 0.0);
    vec3  closestP = ro + rd * sClosest;
    vec3  delta    = closestP - c;
    float dPerp    = length(delta);

    if (type == BODY_BLACKHOLE) {
        // A linked merger secondary renders with its profile's accretion disk,
        // spin-scaled photon ring and jets so it looks 1:1 with its standalone
        // counterpart. Unlinked / legacy secondaries fall back to the generic
        // gold photon ring below.
        if (secBHActive == 1) {
            return secondaryBHEmission(ro, rd, c, r);
        }
        // Bright photon ring hugging the silhouette of the secondary BH,
        // plus a hot accretion glow and a faint bluish gravitational halo.
        // Everything is gated to the OUTSIDE of the horizon radius so the
        // black silhouette from shadeOrbBody() is never washed out.
        float outside = smoothstep(r * 0.82, r * 1.0, dPerp);
        // Photon ring: a thin bright annulus just outside the horizon.
        float ringR = r * 1.10;
        float dRing = dPerp - ringR;
        float ringW = r * 0.18;
        float ring  = exp(-dRing * dRing / (ringW * ringW));
        // Warm accretion glow falling off with distance from the rim.
        float glow  = exp(-max(dPerp - r, 0.0) / (r * 0.85));
        // Subtle wide blue lensing halo.
        float halo  = exp(-max(dPerp - r, 0.0) / (r * 3.0)) * 0.25;
        vec3  ringCol = vec3(1.0, 0.84, 0.52);   // gold photon ring
        vec3  haloCol = vec3(0.45, 0.62, 1.0);   // cool lensed halo
        return (ringCol * ring * 3.4 + ringCol * glow * 0.45
              + haloCol * halo) * outside;
    }

    if (type == BODY_GASCLOUD) {
        // Diffuse, billowy emission. Soft Gaussian envelope, no hard edge.
        // Modulate by 3D fbm sampled at the closest-approach point so the
        // cloud looks turbulent rather than uniform.
        float sigma = 1.5 * r;
        float env   = exp(-dPerp * dPerp / (2.0 * sigma * sigma));
        float turb  = 0.55 + 0.9 * fbm3D(closestP * 0.6, 4);
        vec3  tint  = mix(col, vec3(1.0, 0.85, 0.7), 0.25);
        return tint * env * turb * 2.2;
    }
    if (type == BODY_CLUSTER) {
        // Stellar cluster: faint diffuse halo + bright sparkle stars
        // sampled stochastically inside the cluster radius.
        float sigma  = 1.2 * r;
        float halo   = exp(-dPerp * dPerp / (2.0 * sigma * sigma));
        // Resolve a few brighter point sources inside the cluster.
        float sparkle = 0.0;
        for (int k = 0; k < 6; ++k) {
            // Pseudo-random offset inside a unit ball, scaled by r.
            vec3 seed = c + vec3(float(k) * 7.13, float(k) * 3.47, float(k));
            vec3 off  = (vec3(hash13(seed),
                              hash13(seed + 11.7),
                              hash13(seed + 23.1)) - 0.5) * 1.6 * r;
            vec3 starPos = c + off;
            vec3 toStar  = starPos - ro;
            float ss     = max(dot(toStar, rd), 0.0);
            float ds     = length(ro + rd * ss - starPos);
            // Tight Gaussian per micro-star.
            float w = 0.18 * r;
            sparkle += exp(-ds * ds / (2.0 * w * w));
        }
        vec3 haloTint    = mix(col, vec3(1.0), 0.4);
        vec3 sparkleTint = vec3(1.0, 0.95, 0.85);
        return haloTint * halo * 0.9 + sparkleTint * sparkle * 2.5;
    }
    if (type == BODY_DGAL) {
        // Dwarf galaxy: oblate (flattened) diffuse smudge with a brighter
        // core. Approximate flattening by squashing along an arbitrary
        // axis derived from the position (deterministic per body).
        vec3 axis = normalize(vec3(0.3, 1.0, 0.2)
                              + 0.4 * vec3(hash13(c),
                                           hash13(c + 5.0),
                                           hash13(c + 11.0)) - 0.2);
        float along = dot(delta, axis);
        vec3  perp  = delta - along * axis;
        float dEff  = sqrt(dot(perp, perp) + (along * along) * 6.0);
        float sigma = 1.4 * r;
        float env   = exp(-dEff * dEff / (2.0 * sigma * sigma));
        // Brighter compact core
        float core  = exp(-dEff * dEff / (2.0 * (0.35 * r) * (0.35 * r)));
        vec3  tint  = mix(col, vec3(0.85, 0.9, 1.0), 0.35);
        return tint * (env * 0.7 + core * 1.6);
    }

    // ── Opaque body types: stellar corona halo ──
    // Inverse-square halo outside the body, soft cutoff at ~6r.
    float halo = r / max(dPerp, 0.5 * r);
    halo = halo * halo;
    halo *= smoothstep(6.0 * r, 1.0 * r, dPerp);

    if (type == BODY_NEUTRON) {
        // Neutron star: tighter, much brighter blue corona, plus a pulsar
        // lighthouse beam aligned with a tilted spin axis.
        // Spin axis is deterministic per body (hash on position) so it
        // doesn't flicker as the body orbits.
        vec3 axis = normalize(vec3(0.3 + 0.7 * hash13(c),
                                   0.2 + 0.6 * hash13(c + 7.1),
                                   0.5 + 0.5 * hash13(c + 13.3)) - 0.5);
        // Magnetic axis tilted from spin axis by ~15°, sweeping with time.
        float spin = uTime * 6.0 + 6.2831 * hash13(c + 19.0);
        vec3  perpA = normalize(cross(axis, vec3(1.0, 0.0, 0.0)
                                        + 0.01 * axis));
        vec3  perpB = normalize(cross(axis, perpA));
        vec3  mag   = normalize(axis * cos(0.26)
                              + (perpA * cos(spin) + perpB * sin(spin)) * sin(0.26));
        // Vector from body to closest-approach point.
        vec3 toClosest = closestP - c;
        float lenC = length(toClosest);
        float beam = 0.0;
        if (lenC > 1e-4) {
            vec3 dirC = toClosest / lenC;
            float ang = abs(dot(dirC, mag));         // 0..1 along axis
            // Two-sided narrow cone (both magnetic poles)
            beam = pow(smoothstep(0.985, 1.0, ang), 2.0);
            // Falloff with distance, beam stays visible far from the star.
            beam *= exp(-lenC * lenC / (60.0 * r * r));
        }
        vec3 coronaCol = mix(col, vec3(1.0), 0.5) * 4.0;
        vec3 beamCol   = vec3(0.7, 0.85, 1.0) * 8.0;
        return coronaCol * halo + beamCol * beam;
    }
    if (type == BODY_WDWARF) {
        vec3 coronaCol = mix(col, vec3(1.0), 0.7) * 2.4;
        return coronaCol * halo;
    }
    if (type == BODY_COMPANION) {
        // Wider, redder corona for a giant.
        halo *= 1.3;
        vec3 coronaCol = mix(col, vec3(1.0, 0.85, 0.55), 0.5) * 2.0;
        return coronaCol * halo;
    }
    // Default: BODY_STAR
    vec3 coronaCol = mix(col, vec3(1.0), 0.6) * 1.8;
    return coronaCol * halo;
}

// ============================================================================
// UTILITY FUNCTIONS
// ============================================================================

// getRayDir() lives in bh3d_physics.glsl (shared with the simple shader).

bool rayHitsSphere(vec3 ro, vec3 rd, vec3 center, float radius) {
    vec3 oc = ro - center;
    float b = dot(oc, rd);
    float c = dot(oc, oc) - radius * radius;
    float h = b * b - c;
    if (h < 0.0) return false;
    return (-b - sqrt(h)) > 0.0;
}

vec3 sampleBackground(vec3 dir) {
    float u = 0.5 + atan(dir.z, dir.x) / (2.0 * PI);
    float v = 0.5 - asin(clamp(dir.y, -1.0, 1.0)) / PI;
    vec3 bg = texture(backgroundTex, vec2(u, v)).rgb;
    // Boost stars without lifting the dark sky: brighten highlights, keep blacks
    float lum = dot(bg, vec3(0.2126, 0.7152, 0.0722));
    float boost = smoothstep(0.05, 0.5, lum) * 1.8 + 1.0;
    bg *= boost;
    return bg;
}

// hash12() lives in bh3d_physics.glsl.

// === 3D HASH & NOISE for volumetric clouds ===
float hash13(vec3 p) {
    p = fract(p * 0.1031);
    p += dot(p, p.zyx + 31.32);
    return fract((p.x + p.y) * p.z);
}

float valueNoise3D(vec3 p) {
    vec3 i = floor(p);
    vec3 f = fract(p);
    vec3 u = f * f * (3.0 - 2.0 * f);
    
    return mix(mix(mix(hash13(i + vec3(0,0,0)), hash13(i + vec3(1,0,0)), u.x),
                   mix(hash13(i + vec3(0,1,0)), hash13(i + vec3(1,1,0)), u.x), u.y),
               mix(mix(hash13(i + vec3(0,0,1)), hash13(i + vec3(1,0,1)), u.x),
                   mix(hash13(i + vec3(0,1,1)), hash13(i + vec3(1,1,1)), u.x), u.y), u.z);
}

// Cheap pseudo-cellular noise: approximates Worley billow structure
// using abs(noise) trick, much faster than real Worley (no 27-cell search)
float billowNoise3D(vec3 p) {
    return abs(valueNoise3D(p) * 2.0 - 1.0);
}

// 3D FBM using value noise
float fbm3D(vec3 p, int octaves) {
    float val = 0.0;
    float amp = 0.5;
    float freq = 1.0;
    for (int i = 0; i < octaves; ++i) {
        val += amp * valueNoise3D(p * freq);
        amp *= 0.5;
        freq *= 2.0;
    }
    return val;
}

// Billow FBM, gives cauliflower-like cumulus structure cheaply
float billowFbm3D(vec3 p, int octaves) {
    float val = 0.0;
    float amp = 0.5;
    float freq = 1.0;
    for (int i = 0; i < octaves; ++i) {
        val += amp * billowNoise3D(p * freq);
        amp *= 0.5;
        freq *= 2.0;
    }
    return val;
}

// Cloud density: billow FBM for cumulus shape (replaces expensive Worley)
float cloudNoise3D(vec3 p) {
    float fbmVal = fbm3D(p, 2);
    float billow = billowFbm3D(p * 1.5, 2);
    // Mix: base shape from FBM, billow adds round cauliflower lumps
    return clamp(fbmVal * 0.65 + billow * 0.35, 0.0, 1.0);
}

// Cheaper single-octave variant used in fast mode to reduce ALU cost on iGPUs.
float cloudNoiseFast3D(vec3 p) {
    float fbmVal = fbm3D(p, 1);
    float billow = billowNoise3D(p * 1.5);
    return clamp(fbmVal * 0.65 + billow * 0.35, 0.0, 1.0);
}

float smoothNoise(vec2 p) {
    vec2 i = floor(p);
    vec2 f = fract(p);
    float a = hash12(i);
    float b = hash12(i + vec2(1.0, 0.0));
    float c = hash12(i + vec2(0.0, 1.0));
    float d = hash12(i + vec2(1.0, 1.0));
    vec2 u = f * f * (3.0 - 2.0 * f);
    return mix(mix(a, b, u.x), mix(c, d, u.x), u.y);
}

float fbm(vec2 p, int octaves) {
    float val = 0.0;
    float amp = 0.5;
    float freq = 1.0;
    for (int i = 0; i < octaves; ++i) {
        val += amp * smoothNoise(p * freq);
        amp *= 0.5;
        freq *= 2.0;
    }
    return val;
}

// ============================================================================
// SPECTRAL FREQUENCY SHIFT, for background starlight and general color
// ============================================================================
// Redistributes RGB energy to approximate a spectral wavelength shift.
// freqRatio > 1: blueshift (light gained energy), < 1: redshift (light lost energy).
// Based on Planck spectrum shifting: when frequency scales by D, the entire
// blackbody curve shifts, moving visible-band energy between RGB channels.
vec3 applyFrequencyShift(vec3 color, float freqRatio) {
    float shift = freqRatio - 1.0;
    vec3 shifted = color;

    if (shift > 0.0) {
        // Blueshift: energy migrates R→G→B (shorter wavelengths)
        // Phase 1 (mild, freqRatio 1–3): visible color shift toward blue
        float s1 = clamp(shift, 0.0, 2.0);
        shifted.r *= (1.0 - s1 * 0.45);
        shifted.g = color.g * (1.0 - s1 * 0.15) + color.r * s1 * 0.25;
        shifted.b = color.b + color.g * s1 * 0.40 + color.r * s1 * 0.10;

        // Phase 2 (strong, freqRatio 3–8): light shifts into UV.
        // Visible light fades to blue-violet, then desaturates toward white
        // as the entire Planck curve floods all visible channels.
        float s2 = clamp(shift - 2.0, 0.0, 5.0) / 5.0; // 0–1 over freqRatio 3–8
        vec3 uvWhite = vec3(0.7, 0.75, 1.0); // UV-tinged white
        shifted = mix(shifted, uvWhite * dot(shifted, vec3(0.33)), s2);

        // Phase 3 (extreme, freqRatio >8): light shifts beyond visible entirely.
        // Observer sees diminishing violet glow, then near-black as all photon
        // energy has been boosted past the visible band into X-ray/gamma.
        float s3 = clamp(shift - 7.0, 0.0, 8.0) / 8.0; // 0–1 over freqRatio 8–15
        float fadeToInvisible = 1.0 - s3 * s3; // Quadratic fade
        shifted *= fadeToInvisible;
    } else {
        // Redshift: energy migrates B→G→R (longer wavelengths)
        float s1 = clamp(-shift, 0.0, 2.0);
        shifted.b *= (1.0 - s1 * 0.45);
        shifted.g = color.g * (1.0 - s1 * 0.15) + color.b * s1 * 0.25;
        shifted.r = color.r + color.g * s1 * 0.40 + color.b * s1 * 0.10;

        // Deep redshift: light fades into infrared, disappearing from visible
        float s2 = clamp(-shift - 2.0, 0.0, 5.0) / 5.0;
        shifted *= (1.0 - s2 * 0.85);
    }

    // Relativistic intensity: I_obs ∝ D^3 (Liouville's theorem)
    // Clamped to prevent HDR blowout while still allowing dramatic brightening
    float brightFactor = pow(clamp(freqRatio, 0.05, 12.0), 2.5);
    brightFactor = min(brightFactor, 50.0); // HDR safety cap
    return max(shifted * brightFactor, vec3(0.0));
}

// ============================================================================
// BLACKBODY & DISK PHYSICS, TON 618
// ============================================================================

vec3 kelvinToRGB(float K) {
    // Tanner Helland polynomial approximation (used for legacy / non-disk paths)
    K = clamp(K, 1000.0, 40000.0) / 100.0;
    float r, g, b;
    if (K <= 66.0) {
        r = 1.0;
        g = clamp(0.39008157877 * log(K) - 0.63184144378, 0.0, 1.0);
        b = (K <= 19.0) ? 0.0 : clamp(0.54320678911 * log(K - 10.0) - 1.19625408914, 0.0, 1.0);
    } else {
        float t = K - 60.0;
        r = clamp(1.29293618606 * pow(t, -0.1332047592), 0.0, 1.0);
        g = clamp(1.12989086089 * pow(t, -0.0755148492), 0.0, 1.0);
        b = 1.0;
    }
    return vec3(r, g, b);
}

// CIE-accurate lookup: samples the 256×1 LUT built by createBlackbodyLUT()
vec3 kelvinToRGBLUT(float K) {
    float u = (clamp(K, 1000.0, 40000.0) - 1000.0) / 39000.0;
    return texture(blackbodyLUT, vec2(u, 0.5)).rgb;
}

// Exact Kerr prograde ISCO radius in Rs (Bardeen, Press & Teukolsky 1972).
// a is the dimensionless spin a*. 3 Rs at a=0, shrinking toward 0.5 Rs at the
// prograde extremal limit.
float computeISCO(float a) {
    a = clamp(a, 0.0, 0.9999);
    float a2 = a * a;
    float Z1 = 1.0 + pow(1.0 - a2, 1.0/3.0) *
                     (pow(1.0 + a, 1.0/3.0) + pow(1.0 - a, 1.0/3.0));
    float Z2 = sqrt(3.0 * a2 + Z1 * Z1);
    float rMsOverM = 3.0 + Z2 - sqrt((3.0 - Z1) * (3.0 + Z1 + 2.0 * Z2));
    return 0.5 * rMsOverM;   // Rs = 2M, so r/Rs = (r/M)/2
}

// ptFluxShape() lives in bh3d_physics.glsl (shared with the simple shader).

// Normalised relativistic Novikov-Thorne temperature in [0,1] (T proportional
// to F^(1/4)), peaking at 1.0 at the hottest annulus. Mirrors the CPU reference
// in bh3d_blackbody.hpp; the normalising peak is found with a short scan here
// (coarser than the CPU) since the absolute disk scale is set per-preset.
float novikovThorneProfile(float rRs, float a) {
    a = clamp(a, 0.0, 0.9999);
    float rin = computeISCO(a);
    float x0  = sqrt(2.0 * rin);
    float ac  = acos(a);
    float x1  =  2.0 * cos(ac / 3.0 - 1.0471975512);  // -pi/3
    float x2  =  2.0 * cos(ac / 3.0 + 1.0471975512);  // +pi/3
    float x3  = -2.0 * cos(ac / 3.0);
    // c2 is a 0/0 as a->0 (x2->0); the limit is 0.
    float c1 = 3.0 * (x1 - a) * (x1 - a) / (x1 * (x1 - x2) * (x1 - x3));
    float c2 = (abs(x2) < 1e-5) ? 0.0
             : 3.0 * (x2 - a) * (x2 - a) / (x2 * (x2 - x1) * (x2 - x3));
    float c3 = 3.0 * (x3 - a) * (x3 - a) / (x3 * (x3 - x1) * (x3 - x2));

    // Hottest annulus sits within ~1.5*rISCO; scan [rISCO, 2.2*rISCO] to normalise.
    float peak = 1e-20;
    for (int i = 1; i <= 16; ++i) {
        float rr = rin * (1.0 + 1.2 * float(i) / 16.0);
        peak = max(peak, ptFluxShape(sqrt(2.0 * rr), x0, a, x1, x2, x3, c1, c2, c3));
    }
    float F = ptFluxShape(sqrt(2.0 * rRs), x0, a, x1, x2, x3, c1, c2, c3);
    return clamp(pow(F / peak, 0.25), 0.0, 1.0);
}

// Photon angular momentum of the current pixel's ray (Rs units), set once in
// main(). Conserved along the geodesic, so it is valid at every disk crossing.
float gDiskLz = 0.0;

// Disk emission with physically-motivated Doppler shift for TON 618
vec3 diskEmission(float r, float rIn, float rOut, vec3 hitPos, vec3 rayDir, vec3 bhPos) {
    if (r < rIn || r > rOut) return vec3(0.0);
    // Scientific mode: exact Kerr redshift + Novikov-Thorne + blackbody radiance.
    // None of the artistic layers below (pulse, spirals, hotspot, boosts) apply.
    if (scientificMode == 1) return diskEmissionPhysical(r, gDiskLz, cameraPos);
    
    float tRad = (r - rIn) / (rOut - rIn);
    vec3 rel = hitPos - bhPos;
    float angleRaw = atan(rel.z, rel.x);

    // === KEPLERIAN DIFFERENTIAL ROTATION ===
    // Angular velocity: ω(r) ∝ r^(-3/2)  (Kepler's 3rd law)
    // Inner disk orbits much faster than outer disk.
    // Speed tuned so inner edge (~2 Rs) completes one revolution in ~12s.
    float omega = 1.5 * pow(max(r, rIn), -1.5);
    float angle = angleRaw + uTime * omega;

    // === DISK PULSATION & WOBBLE ===
    // MHD-driven breathing modes: the disk is a turbulent fluid, not a solid.
    // Radial pulsation (breathing): inner disk pulses faster than outer
    float pulseFreq = 2.5 * pow(max(r / rIn, 1.0), -0.8);
    float pulse = 1.0 + 0.12 * sin(uTime * pulseFreq + r * 1.2)
                      + 0.06 * sin(uTime * pulseFreq * 1.7 + angle * 3.0);
    // Azimuthal wobble: disk surface undulates like waves on water
    float wobble = 0.08 * sin(angle * 4.0 + uTime * 1.8 - r * 0.5)
                 + 0.05 * sin(angle * 7.0 - uTime * 2.3 + r * 0.3);
    
    // === ISCO & TEMPERATURE (Novikov-Thorne for TON 618) ===
    float rISCO = computeISCO(spinParameter);
    // Physical peak temperature for TON 618 (M = 6.6×10¹⁰ M☉):
    //   T_eff,max ≈ 2×10⁵ × (M/10⁸ M☉)^(-1/4) ≈ 30,000 K
    //   Peak emission is UV (Wien λ_max ≈ 97 nm), NOT optical.
    //   Visible light comes from the Rayleigh-Jeans tail.
    float T_peak = diskPeakTemp;  // Per-preset Novikov-Thorne peak [K]
    float Tprofile = novikovThorneProfile(r, spinParameter);
    
    // Floor temperature from X-ray irradiation and viscous dissipation
    // Outer disk reprocesses inner UV/X-ray emission → warm extended disk
    float T_floor_inner = diskDisplayTempInner * 0.78;  // Scale floor from display temps
    float T_floor_outer = diskDisplayTempOuter;
    float T_floor = mix(T_floor_inner, T_floor_outer, pow(tRad, 0.6));
    float T = max(T_peak * Tprofile, T_floor);
    
    // === LOCALLY-MEASURED ORBITAL VELOCITY ===
    // v = √(M/(r-2M)), the speed measured by a local static observer, NOT
    // the coordinate-Keplerian √(Rs/(2r)). The two diverge near the ISCO
    // (correct value at r=3Rs is v=0.5c) and this feeds the Doppler beaming
    // below, so the coordinate speed under-states approaching-side brightening.
    float rs = blackHoleRadius;
    float rOrbit = max(r, rISCO);
    float v = sqrt(rs / (2.0 * max(rOrbit - rs, 0.05 * rs)));
    v = clamp(v, 0.0, 0.95);  // Cap as r approaches the photon sphere
    
    // Tangential velocity direction (prograde, counter-clockwise in XZ plane)
    vec3 velDir = normalize(vec3(-rel.z, 0.0, rel.x));
    float cosTheta = dot(velDir, -rayDir);
    
    // === SPECIAL RELATIVISTIC DOPPLER FACTOR ===
    // D = 1 / (γ × (1 - β·cosθ))
    // γ = 1/√(1 - β²), β = v/c
    float gamma = 1.0 / sqrt(max(1.0 - v * v, 0.01));
    float D = 1.0 / (gamma * (1.0 - v * cosTheta));
    D = clamp(D, 0.15, 5.0);  // Wider range for full relativistic Doppler
    // When Doppler is toggled off, disable velocity-dependent shift
    if (showDoppler == 0) D = 1.0;
    
    // === GRAVITATIONAL REDSHIFT (observer-corrected) ===
    // Full GR frequency ratio: f_obs/f_emit = √((1 - Rs/r_emit) / (1 - Rs/r_obs))
    // When observer is far: reduces to standard √(1 - Rs/r)
    // When observer is close to BH: redshift is reduced (observer also in the well)
    float rObs = length(cameraPos - bhPos);
    float gEmit = sqrt(max(1.0 - rs / r, 0.01));
    float gObs  = sqrt(max(1.0 - rs / rObs, 0.01));
    float grav  = gEmit / max(gObs, 0.05);
    
    // Combined frequency shift: Doppler × gravitational
    // Observed temperature: T_obs = T_emit × D × g
    // This is the physically correct Planck spectrum shift:
    //   Redshift uniformly scales frequency → shifts the blackbody peak.
    //   kelvinToRGB(T_obs) then maps the shifted Planck spectrum to visible color.
    //   No per-channel RGB hack needed, the Planck function handles it.
    float freqShift = D * grav;

    // ── Disk colour ──────────────────────────────────────────────────────────
    vec3 color;
    if (showPhysicalDiskColor == 1) {
        // Original issue (2026-07-20): The disk was mostly a solid, gradient color; there was no functional color scaling (i.e, phoenix A had a fully white accretion disk)
        //
        //SOLUTION:
        // The Novikov-Thorne profile (AKA T(r) ∝ r^(-3/4)) sets the SHAPE of 
        // radial falloff. Since we anchor it to diskDisplayTempInner (the disk's
        // characteristic VISIBLE-band colour temperature) instead of
        // the var. diskPeakTemp, the gradient actually stays visible. diskPeakTemp is the
        // *bolometric* effective temperature (~28000 K for NGC 1277), and its
        // Planck peak sits deep in the UV. Given that, any disk anchored there
        // ends up uniformly blue-white across the whole rendered radius (nothing
        // falls below ~7000 K within 20 Rs), which is technically the true
        // colour but it erases all the radial structure we actually want to see.
        // diskPeakTemp still drives luminosity / flux / relativistic beaming
        // below, so only the HUE uses the visible characteristic temperature,
        // and that's what lets the physical r^(-3/4) gradient read in this
        // order: gold(inner), orange, then red(outer).
        //
        // T_obs = T_colour(r) times D times g_grav, so the Doppler and gravitational
        // frequency shift together produce the correct blue(approaching) and
        // red(receding) asymmetry. Changing spin (rISCO) or the per-preset
        // temperatures will visibly change the disk colour as a result.
        float T_emit = diskDisplayTempInner * Tprofile;
        float T_obs  = T_emit * clamp(freqShift, 0.08, 6.0);
        color = kelvinToRGBLUT(T_obs);
    } else {
        // Legacy artistic path: interpolate displayTempInner/Outer, boost sat.
        float radialColorGradient = pow(1.0 - tRad, 0.4);
        float T_display = mix(diskDisplayTempOuter, diskDisplayTempInner, radialColorGradient);
        // Doppler + gravitational shift affects observed blackbody color
        // Wide range allows dramatic visual asymmetry: approaching side blazes blue-white,
        // receding side dims to deep red as photons lose energy fighting gravity + recession.
        T_display *= clamp(freqShift, 0.3, 3.0);
        T_display = clamp(T_display, 600.0, 25000.0);
        color = kelvinToRGB(T_display);
        // Boost saturation, per-preset values
        float radialColorGradient2 = pow(1.0 - tRad, 0.4);
        float satBoost = mix(diskSatBoostInner, diskSatBoostOuter, radialColorGradient2);
        float lum = dot(color, vec3(0.2126, 0.7152, 0.0722));
        color = max(mix(vec3(lum), color, satBoost), 0.0);
    }
    
    // === BEAM STRUCTURE (spiral arms + radial streaks + filaments) ===
    // Prominent logarithmic spiral arms, the dominant rotating feature.
    // Two-arm pattern (m=2) like simulated MHD turbulence.
    float spiralPhase = angle * 2.0 - log(max(r / rIn, 0.01)) * 5.0;
    float spiralArm = 0.35 + 0.65 * pow(0.5 + 0.5 * sin(spiralPhase), 3.0);
    // Add a brighter "hotspot" clump orbiting in the inner disk
    float hotspotAngle = angle - uTime * 1.5 * pow(rIn * 1.5, -1.5);
    float hotspot = exp(-pow(r - rIn * 2.0, 2.0) * 0.5) *
                    exp(-pow(mod(hotspotAngle, 6.2832) - 3.14159, 2.0) * 2.0) * 2.0;
    // Radial streaks emanating outward (rotate with disk)
    float streaks = 0.55 + 0.45 * pow(abs(sin(angle * 6.0)), 2.5);
    // Fine filaments from MHD turbulence, slowly evolving in time
    float turbTime = uTime * 0.35;  // Turbulent evolution rate
    float filaments = 0.70 + 0.30 * fbm(vec2(angle * 6.0 + turbTime * 0.7, r * 2.0 + turbTime * 0.3), 2);
    /*
    // The below is my Magneto-rotational instability (MRI) texture. The disk plasma orbits
    // differentially, inner rings lap the outer ones, so the turbulence gets
    // sheared out azimuthally by an amount that grows with radius. We sample a
    few octaves of FBM in that sheared frame and drift it inward over time,
   which is what gives the mottled, filamentary look real MHD disks have
    // instead of a smooth Novikov-Thorne gradient. Kept low-amplitude so it
modulates the existing structure rather than fighting it.
    float mriShear = angle * 3.0 - log(max(r / rIn, 0.01)) * 7.0 + uTime * 0.9;
    float mri = fbm(vec2(mriShear, r * 3.5 - uTime * 0.4), 3);
    mri += 0.5 * fbm(vec2(mriShear * 2.3 + 11.0, r * 7.0 + uTime * 0.25), 2);
    mri = 0.78 + 0.34 * clamp(mri / 1.5, 0.0, 1.0);   // settle into ~[0.78, 1.12]
    */
    // Concentric density waves, spiral inward over time
    float wavePropagation = uTime * 0.5;  // Inward-propagating density waves
    float waves = 0.82 + 0.18 * sin(r * 5.0 + angle * 2.0 - wavePropagation) * sin(r * 3.0 + wavePropagation * 0.5);
    
    // === RADIAL INTENSITY (Novikov-Thorne luminosity + floor) ===
    // Primary: σT⁴ Stefan-Boltzmann from Novikov-Thorne
    // Secondary: irradiation floor keeps outer disk visible
    float innerFade = smoothstep(rIn, rIn * 1.15, r);
    float outerFade = smoothstep(rOut, rOut * 0.90, r);
    
    // Physical Novikov-Thorne flux + floor contribution
    float ntFlux = Tprofile * Tprofile * Tprofile * Tprofile;
    float floorFlux = pow(T_floor / T_peak, 4.0);
    float flux = max(ntFlux, floorFlux * 0.4);
    // Compress dynamic range: sqrt mapping preserves more brightness than pow(0.4)
    flux = mix(flux, sqrt(flux), 0.65);
    
    // ── Beaming / surface brightness ─────────────────────────────────────────
    // Physical: bolometric I_obs ∝ g^4  (g = D × grav_factor)
    // Legacy:   monochromatic I_obs ∝ D^3
    float dopplerBright;
    if (showPhysicalDiskColor == 1) {
        // g^4 bolometric beaming; partial compression (0.7) avoids over-contrast.
        float g4 = pow(clamp(freqShift, 0.15, 4.0), 4.0);
        dopplerBright = mix(1.0, g4, 0.7);
    } else {
        dopplerBright = pow(clamp(D, 0.2, 4.0), 3.0);
        dopplerBright = mix(1.0, dopplerBright, 0.65);  // Stronger asymmetry (was 0.35)
    }
    
    // Inner hot region boost, TON 618 is hyperluminous, ISCO region blazing
    float innerBoost = 1.0 + 5.0 * exp(-(r - rISCO * 1.36) * (r - rISCO * 1.36) * 0.3);
    // Additional broad inner glow out to ~5 Rs
    innerBoost += 1.5 * smoothstep(6.0, rISCO, r);
    
    float I = flux * innerFade * outerFade * spiralArm * streaks * filaments * waves * dopplerBright * innerBoost * pulse;
    I += hotspot * innerFade * dopplerBright;  // Orbiting hotspot adds on top
    // I *= mri;   // FIXME/INVESTIGATE: When enabled, this MRI texture makes any other visual settings other than default fail
    // Wobble slightly modulates brightness (surface normal tilts toward/away from viewer)
    I *= (1.0 + wobble);
    
    // Power-law compression to prevent ACES white crush
    I = pow(max(I, 0.0), 0.42) * 3.0;

    if (showPhysicalDiskColor == 1) {
        // Hue-preserving luminance compression.
        // Without this, the downstream ACES filmic tonemapper crushes every
        // bright disk pixel down to featureless white. Once all three channels
        // exceed about 2, they all clamp to 1.0 the same way, which erases
        // whatever blackbody chroma we worked out above. Compressing the
        // brightness here instead (it asymptotes to about 2) leaves the
        // normalized blackbody colour ratios intact, so the physically-derived
        // blue(inner), white, orange(outer) gradient actually survives tonemapping.
        // The genuine inner core still exceeds 1.0, so it still blooms and
        // whitens the way you'd expect near the ISCO.
        float Lt = I / (1.0 + 0.5 * I);   // asymptote about 2.0
        return color * Lt;
    }

    return color * I;
}

// === VOLUMETRIC "PUFFING" - atmospheric glow around outer disk ===
// Sampled continuously during ray march for a soft halo effect
vec3 diskAtmosphere(vec3 pos, vec3 bhPos, float rIn, float rOut) {
    vec3 rel = pos - bhPos;
    float rXZ = length(rel.xz);
    float y = abs(rel.y);
    
    // Only active in the outer 60% of the disk range, extending above/below
    float outerStart = mix(rIn, rOut, 0.4);
    if (rXZ < outerStart || rXZ > rOut * 1.3) return vec3(0.0);
    
    // Puff height: thinner, more disk-like atmosphere (reduced from 2.5)
    float tRad = (rXZ - outerStart) / (rOut * 1.3 - outerStart);
    float puffHeight = mix(0.15, 0.9, pow(tRad, 0.7));
    if (y > puffHeight) return vec3(0.0);
    
    // Vertical density falloff, tighter Gaussian for thinner profile
    float verticalDensity = exp(-y * y / (puffHeight * puffHeight * 0.2));
    
    // Radial density: peaks in mid-outer region, fades at edge
    float radialDensity = smoothstep(outerStart, outerStart + 1.5, rXZ) 
                        * smoothstep(rOut * 1.3, rOut * 0.85, rXZ);
    
    // Turbulent puffing structure, rotates with Keplerian flow and evolves
    float angle = atan(rel.z, rel.x);
    float atmoOmega = 1.5 * pow(max(rXZ, rIn), -1.5);
    float rotatedAngle = angle + uTime * atmoOmega;
    float puffTime = uTime * 0.28;  // Turbulent evolution
    float puffNoise = fbm(vec2(rotatedAngle * 4.0 + rXZ * 0.3 + puffTime * 0.4, y * 2.0 + rXZ * 0.5 + puffTime * 0.2), 2);
    // Pulsating atmosphere: breathing mode makes the glow throb
    float atmoPulse = 1.0 + 0.2 * sin(uTime * 1.5 + rXZ * 0.4)
                          + 0.1 * sin(uTime * 2.8 - rotatedAngle * 2.0);
    float puff = verticalDensity * radialDensity * (0.6 + 0.4 * puffNoise) * atmoPulse;
    
    // Color gradient: warm (inner atmosphere) → cool (outer)
    // Reflects the temperature gradient of the underlying disk (per-preset)
    float T = mix(diskDisplayTempInner, diskDisplayTempOuter, tRad);
    vec3 glowColor = kelvinToRGB(T);
    
    return glowColor * puff * 0.10;  // Reduced opacity so thin disk shows through
}

// ============================================================================
// BROAD LINE REGION, volumetric storm-cloud torus
// Uses 3D noise (FBM + Worley) for realistic cumulus structure,
// density remapping for hard cloud edges, Beer-powder lighting,
// and time-based animation for slow churning motion.
// ============================================================================

vec3 blrDensity(vec3 pos, vec3 bhPos) {
    if (showBLR == 0) return vec3(0.0);

    vec3 rel = pos - bhPos;
    float rXZ = length(rel.xz);
    float y   = rel.y;

    float t = uTime * 0.07;

    float torusMajorR = (blrInnerRadius + blrOuterRadius) * 0.5;
    float torusMinorR = (blrOuterRadius - blrInnerRadius) * 0.5;

    float distFromRing = rXZ - torusMajorR;
    if (abs(distFromRing) > torusMinorR * 1.7) return vec3(0.0);
    if (abs(y) > blrThickness * 1.5) return vec3(0.0);

    float phi = atan(rel.z, rel.x);

    // Continuous azimuthal storm modulation: ring is always present, but density
    // varies ~3x between weather cells. Three incommensurate frequencies produce
    // an irregular, non-repeating pattern. Floor of 0.35 prevents any arc
    // going completely dark so the torus remains a connected halo.
    float storm = 0.52 * sin(phi * 1.7 + t * 0.09 + 2.1)
                + 0.30 * sin(phi * 3.3 - t * 0.06 + 0.7)
                + 0.18 * sin(phi * 6.1 + t * 0.13 + 4.3);
    float stormFactor = 0.35 + 0.65 * (storm * 0.5 + 0.5);  // [0.35, 1.0]

    // Vertical thickness varies independently per sector (different frequencies)
    float thickBias = 1.0 + 0.28 * sin(phi * 2.4 + t * 0.07 + 1.3)
                          + 0.14 * sin(phi * 5.7 - t * 0.04 + 3.1);

    float vertScale = (blrThickness / torusMinorR) * max(thickBias, 0.35);
    float dTorus    = sqrt(distFromRing * distFromRing + (y * y) / (vertScale * vertScale));

    if (dTorus > torusMinorR * 1.5) return vec3(0.0);
    float tNorm = dTorus / torusMinorR;

    // Dense arcs extend further radially; thin arcs taper faster
    float edgeRamp = mix(0.55, 1.15, stormFactor);
    float coverage = (1.0 - smoothstep(0.08, edgeRamp, tNorm)) * stormFactor;
    if (coverage < 0.012) return vec3(0.0);

    vec3 noisePos = rel * 0.25;
    noisePos.xz  += vec2(cos(t), sin(t)) * 0.3;
    noisePos.y   += sin(t * 0.7) * 0.1;

    bool hiQuality = (maxStepsOverride >= 300);

    // Domain warp (cinematic only): slow FBM displacement makes clouds look like
    // storm systems, irregular overhangs and tendrils without extra march steps.
    if (hiQuality) {
        vec3 wp = noisePos * 0.5 + vec3(t * 0.025);
        vec3 warp = vec3(
            fbm3D(wp,             1),
            fbm3D(wp + vec3(0.6), 1),
            fbm3D(wp + vec3(1.3), 1)
        ) - 0.5;
        noisePos += warp * 0.55;
    }

    float cloudShape = hiQuality ? cloudNoise3D(noisePos * 0.8)
                                 : cloudNoiseFast3D(noisePos * 0.8);
    float detail     = fbm3D(noisePos * 2.5 + vec3(t * 0.5, 0.0, t * 0.3),
                             hiQuality ? 2 : 1);
    float fineDetail = hiQuality ? valueNoise3D(noisePos * 5.0 + vec3(0.0, t * 0.2, 0.0))
                                 : detail;

    float rawDensity = cloudShape * 0.55 + detail * 0.30 + fineDetail * 0.15;
    float remapped   = clamp((rawDensity - (1.0 - coverage)) / max(coverage, 0.05), 0.0, 1.0);
    remapped = pow(remapped, 1.8);

    float erosion = 1.0 - smoothstep(0.0, 0.25, remapped) * (1.0 - fineDetail) * 0.35;
    float density = remapped * erosion;

    float wispZone = smoothstep(0.7, 1.2, tNorm);
    float wisps    = valueNoise3D(noisePos * 3.0 + vec3(t * 0.4)) * wispZone * 0.20;
    density += wisps;

    if (density < 0.005) return vec3(0.0);

    float beer        = exp(-density * 3.0);
    float powder      = 1.0 - exp(-density * 6.0);
    float lightEnergy = mix(beer, beer * powder * 2.0, 0.5);

    float topLight   = smoothstep(-blrThickness * 0.8, blrThickness * 0.6, y);
    float innerLight = smoothstep(blrOuterRadius, blrInnerRadius * 0.8, rXZ);
    float totalLight = (mix(0.25, 1.0, topLight) + innerLight * 0.5) * lightEnergy;

    float tRadial = clamp((rXZ - blrInnerRadius) / (blrOuterRadius - blrInnerRadius), 0.0, 1.0);

    vec3 brightColor = vec3(1.0, 0.88, 0.62);
    vec3 midColor    = vec3(0.78, 0.55, 0.28);
    vec3 darkColor   = vec3(0.30, 0.18, 0.08);
    vec3 rimColor    = vec3(1.0, 0.75, 0.45);

    vec3 cloudColor = mix(brightColor, midColor, tRadial * 0.7);
    cloudColor = mix(darkColor, cloudColor, clamp(totalLight + 0.15, 0.0, 1.0));

    float rimFactor = smoothstep(0.15, 0.02, density) * innerLight;
    cloudColor += rimColor * rimFactor * 0.6;
    cloudColor *= 0.9 + 0.1 * fineDetail;

    return cloudColor * density * 0.18;
}
// ============================================================================
// JET EMISSION, wide volumetric conical jets
// ============================================================================

// Relativistic jet emission for TON 618
// TON 618 jets: bulk Lorentz factor Γ ≈ 5-15 (we use Γ ≈ 10)
// Synchrotron emission temperature: ~10^8 K+ at base, ~10^6 K at edges
// Relativistic beaming: I_obs = D^(2+α) × I_emit, where α ≈ 0.7 (synchrotron index)
vec3 jetEmission(vec3 pos, vec3 bhPos) {
    if (showJets == 0) return vec3(0.0);
    
    vec3 rel = pos - bhPos;
    float ay = abs(rel.y);
    if (ay < diskHalfThickness * 2.0 || ay > jetLength) return vec3(0.0);
    
    float radial = length(rel.xz);
    
    // MHD-collimated jet: parabolic expansion near base, conical at distance
    // Matches VLBI observations of M87 jet profile
    float tHeight = ay / jetLength;
    float coneRadius = jetRadius * (1.0 + 3.0 * pow(tHeight, 0.6) + tHeight * 5.0);
    
    if (radial > coneRadius * 1.2) return vec3(0.0);
    
    float rNorm = radial / max(coneRadius, 0.001);
    
    // Bright synchrotron core with soft falloff
    float core = exp(-rNorm * rNorm * 3.0);
    float envelope = smoothstep(1.2, 0.7, rNorm);
    
    // Longitudinal: strong near base (magneto-centrifugal launch region)
    // Exponential radial falloff models synchrotron + adiabatic losses
    float along = pow(smoothstep(jetLength, 0.0, ay), 0.3) * exp(-ay * 0.08);
    float baseBoost = exp(-tHeight * 1.5);  // Blandford-Znajek power concentrated at base
    
    // Kelvin-Helmholtz & kink instabilities at jet boundary
    float angle = atan(rel.z, rel.x);
    float turb = fbm(vec2(angle * 6.0 + ay * 0.5, ay * 1.5 + radial), 2);
    float edgeNoise = mix(1.0, 0.3 + 0.7 * turb, smoothstep(0.3, 0.9, rNorm));
    
    // Internal shock structure (colliding shells)
    float filaments = 0.8 + 0.2 * sin(angle * 8.0 + ay * 3.0) * sin(ay * 5.0 + radial * 2.0);
    
    float density = (core * 0.7 + envelope * 0.3) * along * edgeNoise * filaments;
    density += baseBoost * core * 0.5;
    
    // Synchrotron color with spectral aging:
    // Near base: fresh acceleration → white-blue (~10⁸ K equivalent)
    // Far from base: synchrotron cooling → redder (high-E electrons radiate away)
    vec3 coreColor = mix(vec3(1.0, 0.95, 0.9), vec3(1.0, 0.8, 0.6), tHeight * 0.7);
    vec3 edgeColor = mix(vec3(0.3, 0.5, 1.0), vec3(0.5, 0.3, 0.8), tHeight * 0.5);
    vec3 color = mix(coreColor, edgeColor, rNorm * 0.6);
    
    // Relativistic beaming: Doppler factor for bulk jet flow
    // Jet velocity β_jet ≈ 0.995 → Γ ≈ 10
    // D_jet = 1/(Γ(1 - β cos θ_obs))
    // This makes approaching jet much brighter than receding one
    float betaJet = 0.95;  // Bulk jet velocity (β = v/c)
    float gammaJet = 1.0 / sqrt(1.0 - betaJet * betaJet);  // Γ ≈ 3.2
    float jetSign = sign(rel.y);  // +1 for north jet, -1 for south jet
    vec3 jetAxis = vec3(0.0, jetSign, 0.0);
    // Approximate: use camera direction to estimate viewing angle
    float cosObs = dot(normalize(cameraPos - bhPos), jetAxis);
    float Djet = 1.0 / (gammaJet * (1.0 - betaJet * cosObs));
    Djet = clamp(Djet, 0.1, 5.0);
    
    // Beaming: I_obs ∝ D^(2+α) where α ≈ 0.7 (synchrotron spectral index)
    float beamFactor = pow(Djet, 2.7);
    beamFactor = mix(1.0, beamFactor, 0.6);  // Partially apply to avoid extreme asymmetry
    
    return color * density * 4.5 * beamFactor;
}

// ============================================================================
// LARGE-SCALE STRUCTURES
// ============================================================================

// Host Galaxy: faint disk centered on BH
vec3 hostGalaxyEmission(vec3 pos, vec3 bhPos) {
    if (showHostGalaxy == 0) return vec3(0.0);
    
    vec3 rel = pos - bhPos;
    float r = length(rel.xz);
    float h = abs(rel.y);
    
    // Scale: assume hostGalaxyRadius is in kpc, but we scale it down for visibility
    // In simulation units, 1 kpc ≈ 2.37e8 Rs, but that's too big, so scale to ~1000 Rs
    float scale = hostGalaxyRadius * 1000.0;  // Arbitrary scaling for visibility
    
    float diskDensity = exp(-r * r / (scale * scale)) * exp(-h * h / (scale * 0.1 * scale * 0.1));
    return hostGalaxyColor * diskDensity * 0.1;  // Faint
}

// Lyman-alpha Blob: large glowing cloud
vec3 labEmission(vec3 pos, vec3 bhPos) {
    if (showLAB == 0) return vec3(0.0);
    
    vec3 rel = pos - bhPos - labPos * 1000.0;  // Scale position
    float r = length(rel);
    
    float scale = labRadius * 1000.0;  // Scale for visibility
    float density = exp(-r * r / (scale * scale));
    return labColor * density * 0.05;  // Very faint
}

// Circumgalactic Medium: diffuse halo
vec3 cgmEmission(vec3 pos, vec3 bhPos) {
    if (showCGM == 0) return vec3(0.0);
    
    vec3 rel = pos - bhPos;
    float r = length(rel);
    
    float scale = cgmRadius * 1000.0;  // Scale for visibility
    float density = exp(-r * r / (scale * scale * 4.0));  // Wider distribution
    return cgmColor * density * 0.02;  // Very faint halo
}

// == Black hole star envelope: radial density of the hydrogen pseudo-photosphere.
// clumpy, filamentary shell in between.
float bhStarDensityAt(vec3 pos, vec3 bhPos) {
    if (showBHStar == 0) return 0.0;
    vec3  rel = pos - bhPos;
    float r   = length(rel);
    // Cheap bounding reject with head-room for the wavy boundary.
    if (r <= bhStarCoreRadius * 0.85 || r >= bhStarEnvelopeRadius * 1.18) return 0.0;

    vec3 dir = rel / max(r, 1e-4);
    // Amorphous, billowing boundaries: perturb the core and envelope radii by
    // direction noise so neither area is a smooth sphere or anything.
    float envR  = bhStarEnvelopeRadius * (0.80 + 0.34 * fbm3D(dir * 2.3 + vec3(0.0, uTime * 0.02, 0.0), 3));
    float coreR = bhStarCoreRadius     * (0.90 + 0.20 * fbm3D(dir * 3.3 + 7.0, 2));
    if (r <= coreR || r >= envR) return 0.0;

    // Dense just outside the dark core, tapering to the wispy rim.
    float inner = smoothstep(coreR, coreR * 1.25, r);
    float outer = 1.0 - smoothstep(envR * 0.5, envR, r);
    float base  = inner * outer;

    // Domain-warped turbulence is somewhat relative to the billowy filaments and knots.
    vec3  q    = pos * 0.30 + vec3(0.0, uTime * 0.025, 0.0);
    vec3  warp = vec3(fbm3D(q, 2), fbm3D(q + 13.7, 2), fbm3D(q + 27.1, 2)) - 0.5;
    float n    = fbm3D(q + warp * 2.0, 4);
    n = pow(clamp(n, 0.0, 1.0), 1.35);            
    float clumps = mix(0.30, 1.65, n);

    // Faint convective striations radiating outward.
    float ang  = atan(rel.z, rel.x);
    float stri = 0.86 + 0.14 * sin(ang * 8.0 + r * 0.8 + uTime * 0.05);

    return base * clumps * stri * bhStarDensity;
}

// Envelope emission colour: warm just outside the core, plunging to a deep
// Balmer-break red at the rim (the deepest such break ever observed).
vec3 bhStarColorAt(vec3 pos, vec3 bhPos) {
    vec3  rel = pos - bhPos;
    float r  = length(rel);
    float t  = clamp((r - bhStarCoreRadius) /
                     max(bhStarEnvelopeRadius - bhStarCoreRadius, 1e-3), 0.0, 1.0);
    vec3 col = mix(bhStarColorInner, bhStarColorOuter, pow(t, 0.55));
   
    col = mix(col, vec3(0.40, 0.028, 0.02), smoothstep(0.55, 1.0, t) * 0.55);
    return col;
}

// ============================================================================
// RAY MARCHING WITH MULTI-CROSSING DISK ACCUMULATION
// ============================================================================

void traceRay(
    in vec3 ro,
    in vec3 rd,
    in vec3 bhPos,
    in float bhRadius,
    out vec3 outColor,
    out float outAlpha,
    out bool absorbed,
    out vec3 outAbsorbPos)
{
    vec3 pos = ro;
    vec3 dir = normalize(rd);
    
    absorbed = false;
    outAbsorbPos = bhPos;
    outColor = vec3(0.0);
    outAlpha = 0.0;
    
    // Accumulated disk emission
    vec3 accumulatedColor = vec3(0.0);
    float accumulatedAlpha = 0.0;
    bool diskHit = false;  // First disk crossing
    int diskCrossings = 0; // Count disk plane crossings for photon ring
    
    // Orbiting bodies, pre-compute intersections along initial ray
    // (We test against the straight-line ray; lensing will be minor at body distance)
    float orbBodyDist = -1.0;
    vec3 orbBodyHitColor = vec3(0.0);
    float orbBodyHitAlpha = 0.0;
    bool orbBodyHit = false;
    int hitBodyIndex = -1;
    // Stellar corona accumulation (additive, applied even when the ray misses
    // the body's geometric disk). This is what makes a star actually look
    // like a star instead of a flat-shaded sphere.
    vec3 coronaAcc = vec3(0.0);
    if (showOrbBody != 0) {
        for (int i = 0; i < numOrbBodies; ++i) {
            // Opaque body types occlude what's behind them, test the
            // straight ray for a hard surface hit. Extended types (gas
            // clouds, clusters, dwarf galaxies) skip this and contribute
            // purely additively below.
            if (isOpaqueBody(orbBodyType[i])) {
                float t = intersectSphere(ro, rd, orbBodyPos[i], orbBodyRadius[i]);
                if (t > 0.0 && (orbBodyDist < 0.0 || t < orbBodyDist)) {
                    orbBodyDist  = t;
                    hitBodyIndex = i;
                }
            }

            // Per-type additive emission (corona for stars, volumetric
            // glow for clouds/clusters/galaxies, lighthouse beam for
            // neutron stars).
            coronaAcc += orbBodyEmission(i, ro, rd);
        }
        // Pre-shade the nearest opaque body using the straight-ray hit. The
        // straight ray is what determines screen-space visibility from the
        // camera, gravitational lensing of the body itself is a secondary
        // effect we ignore here so the body never appears transparent
        // through lensed disk/photon-ring features.
        if (hitBodyIndex >= 0) {
            vec3 bodyHitPos = ro + rd * orbBodyDist;
            vec3 bodyNormal = normalize(bodyHitPos - orbBodyPos[hitBodyIndex]);
            orbBodyHitColor = shadeOrbBody(orbBodyType[hitBodyIndex],
                                           bodyHitPos, bodyNormal,
                                           orbBodyPos[hitBodyIndex],
                                           orbBodyColor[hitBodyIndex]);
            orbBodyHitAlpha = 1.0;
        }
    }
    float totalDist = 0.0;  // Track total ray distance marched
    
    // Jet + BLR volumetric accumulation
    vec3 jetAcc = vec3(0.0);
    float jetTau = 0.0;        // Jet optical depth (synchrotron self-absorption)
    vec3 blrAcc = vec3(0.0);
    float blrAlphaAcc = 0.0;

    // Black hole star envelope accumulation (front:back ratio).
    vec3  bhStarAcc   = vec3(0.0);
    float bhStarAlpha = 0.0;
    // Straight-ray closest approach to the BH: rays plunging toward the centre
    // get their envelope suppressed so the dark core reads through.
    float bhStarCoreDark = 1.0;
    {
        float tcaBHS  = max(dot(bhPos - ro, dir), 0.0);
        float dperpBHS = length((ro + dir * tcaBHS) - bhPos);
        bhStarCoreDark = smoothstep(bhStarCoreRadius * 0.80, bhStarCoreRadius * 1.05, dperpBHS);
    }
    
    // Disk self-shadowing: accumulate optical depth near disk plane
    float diskShadowTau = 0.0;
    
    float baseStep = MAX_DIST / float(MAX_STEPS);
    
    // Lensing strength: Schwarzschild geodesic deflection
    // For a photon at distance r from mass M:
    //   deflection angle dα = 2Rs/r per unit path length
    // Our parameter k controls the acceleration toward BH
    // k = Rs² × 2.0 gives correct 1/r² force law (Newtonian + GR correction)
    float k = bhRadius * bhRadius * 2.0;
    
    // Track which side of disk plane we're on
    float lastSide = (pos - bhPos).y;
    
    // Small jitter to reduce banding
    float jitter = (hash12(fragUV * resolution + 0.5) - 0.5) * baseStep * 0.1;
    pos += dir * jitter;

    // Scientific mode: exact Schwarzschild geodesic (bh3d_physics.glsl) in units
    // of Rs. x is relative to the hole, v starts as the unit camera ray and is
    // never renormalised; h = |x cross v| is conserved along the whole path.
    float rsG = max(bhRadius, 1e-6);
    vec3  gx  = (pos - bhPos) / rsG;
    vec3  gv  = dir;
    vec3  ghv = cross(gx, gv);
    float gh2 = dot(ghv, ghv);
    vec3  ga  = geoAccel(gx, gh2);
    float escapeR = geoEscapeRadius();
    float dtG = 0.0;
    
    for (int i = 0; i < MAX_STEPS; ++i) {
        // Runtime step limit (200 for fast, 300 for cinematic)
        if (i >= maxStepsOverride) break;
        
        vec3 toBH = bhPos - pos;
        float rBH = length(toBH);

        // Scientific: an outgoing ray past the scene radius has escaped.
        if (scientificMode == 1 && rBH > escapeR && dot(-toBH, dir) > 0.0) break;
        
        // Check absorption
        if (horizonlessObject == 0 && rBH < bhRadius * (scientificMode == 1 ? 1.0 : 1.01)) {
            absorbed = true;
            outAbsorbPos = pos;
            break;
        }
        
        // Adaptive step size: smaller near the black hole for accuracy
        float stepLen = baseStep * mix(0.4, 1.0, smoothstep(bhRadius * 2.0, bhRadius * 15.0, rBH));
        
        // Tighten step near photon sphere (1.5 Rs) for sharper photon ring
        if (abs(rBH - PHOTON_SPHERE) < 0.3)
            stepLen *= 0.5;

        if (scientificMode == 1) {
            // Step proportional to r, capped so thin volumes are not skipped.
            // stepLen is the world-space path length this step will cover
            // (|v| grows near the hole, so dt is not distance); it weights
            // every volume integral below.
            dtG = min(geoStep(rBH / rsG), volumeStepCap(pos - bhPos) / (rsG * max(length(gv), 1e-3)));
            if (i == 0) dtG *= 0.5 + hash12(fragUV * resolution + 0.5);   // jitter hides banding
            stepLen = dtG * length(gv) * rsG;
        }
        
        // Check if we've reached the orbiting body depth.
        // The body has already been pre-shaded from the straight-ray hit;
        // here we just stop the march so nothing behind it (including
        // strongly-lensed disk emission and the photon ring) gets
        // composited on top.
        if (orbBodyDist > 0.0 && !orbBodyHit && totalDist + stepLen >= orbBodyDist) {
            orbBodyHit = true;
            break;
        }
        totalDist += stepLen;
        
        // Accumulate jet emission with Beer-Lambert optical depth
        // Cheap bounding check: only evaluate when inside jet cone
        {
            vec3 relJet = pos - bhPos;
            float ayJet = abs(relJet.y);
            float radJet = length(relJet.xz);
            float maxConeR = jetRadius * (1.0 + 3.0 * pow(ayJet / max(jetLength, 0.001), 0.6) + ayJet / max(jetLength, 0.001) * 5.0);
            if (showJets != 0 && ayJet > diskHalfThickness * 2.0 && ayJet < jetLength && radJet < maxConeR * 1.3) {
                vec3 jetSample = jetEmission(pos, bhPos);
                float jetTransmit = exp(-jetTau);
                jetAcc += jetSample * stepLen * 0.5 * jetTransmit;
                jetTau += length(jetSample) * stepLen * 0.08; // Synchrotron self-absorption
            }
        }
        
        // Accumulate volumetric disk atmosphere ("puffing")
        if (!diskHit) {
            if (scientificMode == 0) {   // artistic haze: off in scientific mode
                vec3 atmo = diskAtmosphere(pos, bhPos, diskInnerRadius, diskOuterRadius);
                jetAcc += atmo * stepLen;
            }
            
            // Disk self-shadowing: accumulate optical depth near disk plane
            vec3 relSh = pos - bhPos;
            float rSh = length(relSh.xz);
            float ySh = abs(relSh.y);
            float shThick = max(diskHalfThickness * 5.0, 0.25); // Effective disk atmosphere thickness
            if (rSh > diskInnerRadius && rSh < diskOuterRadius && ySh < shThick) {
                float shDensity = exp(-ySh * ySh / (shThick * shThick));
                float shRadial = smoothstep(diskInnerRadius, diskInnerRadius * 1.2, rSh)
                               * smoothstep(diskOuterRadius, diskOuterRadius * 0.85, rSh);
                diskShadowTau += shDensity * shRadial * stepLen * 0.5;
            }
        }
        
        // Accumulate Broad Line Region storm cloud torus
        // Cheap bounding check: skip expensive noise if clearly outside torus volume
        if (blrAlphaAcc < 0.55 && showBLR != 0) {
            vec3 relBLR = pos - bhPos;
            float rBLR = length(relBLR.xz);
            float torusMajor = (blrInnerRadius + blrOuterRadius) * 0.5;
            float torusMinor = (blrOuterRadius - blrInnerRadius) * 0.5;
            float dRing = abs(rBLR - torusMajor);
            float vertScale = blrThickness / torusMinor;
            float dApprox = sqrt(dRing * dRing + (relBLR.y * relBLR.y) / (vertScale * vertScale));
            if (dApprox < torusMinor * 1.6) {
                vec3 blrSample = blrDensity(pos, bhPos);
                float blrLum = length(blrSample);
                if (blrLum > 0.001) {
                    float blrStepAlpha = clamp(blrLum * stepLen * 0.4, 0.0, 1.0);
                    blrAcc += blrSample * stepLen * 0.3 * (1.0 - blrAlphaAcc);
                    blrAlphaAcc += blrStepAlpha * (1.0 - blrAlphaAcc);
                }
            }
        }

        // Accumulate the black hole star hydrogen envelope (emissivity AND/OR absorbing).
        if (showBHStar != 0 && bhStarAlpha < 0.99) {
            float densBHS = bhStarDensityAt(pos, bhPos);
            if (densBHS > 0.0) {
                vec3  ecolBHS = bhStarColorAt(pos, bhPos);
                float aBHS = clamp(densBHS * stepLen * 0.28, 0.0, 1.0);
                bhStarAcc   += ecolBHS * 1.6 * aBHS * (1.0 - bhStarAlpha);
                bhStarAlpha += aBHS * (1.0 - bhStarAlpha);
            }
        }
        
        // ================================================================
        // Kerr geodesic, velocity Verlet (symplectic) integrator
        // ================================================================
        // Verlet is 2nd-order and symplectic: conserves phase-space volume,
        // eliminates the systematic energy drift of Euler integration.
        // This matters near the photon sphere where photons nearly orbit.
        //
        // Force model: Schwarzschild 1/r² + Lense-Thirring frame-dragging.
        // This is NOT full Kerr geodesic integration in Boyer-Lindquist
        // coordinates, it's an effective-potential approximation that
        // captures the correct qualitative behavior (lensing, frame-dragging
        // asymmetry, photon sphere) at real-time shader cost.
        // ================================================================
        
        // Compute acceleration at current position
        vec3 newPos;
        vec3 newDir;
        if (scientificMode == 1) {
            // Exact geodesic step (RK4 at high quality, Verlet at low).
            geoAdvance(gx, gv, ga, gh2, dtG);
            newPos = bhPos + gx * rsG;
            newDir = normalize(gv);   // direction only; gv itself is never renormalised
        } else {
        vec3 pullDir = toBH / rBH; // Direction toward BH
        float strength = k / (rBH * rBH + bhRadius * bhRadius * 0.25);
        
        // Kerr frame-dragging: Lense-Thirring precession
        // a_drag ∝ a* × Rs² / r³ × (ω̂ × r̂)
        vec3 spinAxis = vec3(0.0, 1.0, 0.0); // this will not work well during the disk crossing, but it's a simple approximation for the effect
        vec3 frameDrag = spinParameter * bhRadius * bhRadius
                       * cross(spinAxis, -pullDir)
                       / (rBH * rBH * rBH + bhRadius * bhRadius * bhRadius * 0.125);
        
        // Photon sphere enhancement
        float photonSphereBoost = 1.0 + 2.0 * exp(-(rBH - PHOTON_SPHERE) * (rBH - PHOTON_SPHERE) * 4.0);
        
        vec3 accel = (pullDir * strength + frameDrag) * photonSphereBoost;
        
        // Velocity Verlet step 1: half-kick + drift
        //   v_{1/2} = v_n + a_n × dt/2
        //   x_{n+1} = x_n + v_{1/2} × dt
        vec3 halfDir = normalize(dir + accel * (stepLen * 0.5));
        newPos = pos + halfDir * stepLen;
        
        // Recompute acceleration at new position
        vec3 toBH2 = bhPos - newPos;
        float rBH2 = length(toBH2);
        vec3 pullDir2 = toBH2 / max(rBH2, EPSILON);
        float strength2 = k / (rBH2 * rBH2 + bhRadius * bhRadius * 0.25);
        vec3 frameDrag2 = spinParameter * bhRadius * bhRadius
                        * cross(spinAxis, -pullDir2)
                        / (rBH2 * rBH2 * rBH2 + bhRadius * bhRadius * bhRadius * 0.125);
        float psBoost2 = 1.0 + 2.0 * exp(-(rBH2 - PHOTON_SPHERE) * (rBH2 - PHOTON_SPHERE) * 4.0);
        vec3 accel2 = (pullDir2 * strength2 + frameDrag2) * psBoost2;
        
        // Velocity Verlet step 2: second half-kick
        //   v_{n+1} = v_{1/2} + a_{n+1} × dt/2
        newDir = normalize(halfDir + accel2 * (stepLen * 0.5));
        }   // end legacy (non-scientific) propagation
        
        // === DISK PLANE CROSSING TEST ===
        // Accumulate ALL crossings, secondary/tertiary images
        // create the iconic Einstein ring from Interstellar.
        float newSide = (newPos - bhPos).y;
        if (sign(newSide) != sign(lastSide)) {
            float t = abs(lastSide) / max(abs(lastSide - newSide), EPSILON);
            vec3 hitPos = mix(pos, newPos, clamp(t, 0.0, 1.0));
            
            vec3 rel = hitPos - bhPos;
            float r = length(rel.xz);
            
            // Scientific: the disk is an infinitely thin, exact-radius annulus.
            bool inDisk = (scientificMode == 1)
                ? (r > diskInner() && r < diskOuterRadius)
                : (r > diskInner() * 0.95 && r < diskOuterRadius * 1.05);
            if (inDisk) {
                vec3 emission = diskEmission(r, diskInner(), diskOuterRadius, hitPos, newDir, bhPos);
                
                float tRad = clamp((r - diskInner()) / (diskOuterRadius - diskInner()), 0.0, 1.0);
                float tau = mix(10.0, 3.0, tRad);
                float alpha = (scientificMode == 1) ? 1.0 : 1.0 - exp(-tau);
                
                // === PHOTON RING ===
                // Rays grazing the photon sphere (1.5 Rs) orbit the BH
                // and cross the disk multiple times, creating thin bright
                // rings, the n=1,2,3... photon sub-rings.
                diskCrossings++;
                float rPhoton = 1.5 * blackHoleRadius;  // Photon sphere
                // How close this crossing is to the photon sphere radius
                float proximityToPhoton = exp(-pow((r - rPhoton) / (0.8 * blackHoleRadius), 2.0));
                // Base proximity boost (all crossings near photon sphere)
                float naturalRingBoost = 1.0 + 10.0 * proximityToPhoton;
                // Higher-order crossings (n>=2) are the actual photon ring:
                // exponentially demagnified sub-images of the full disk.
                if (diskCrossings >= 2) {
                    // Strong boost for secondary+ images near photon sphere
                    float orderBoost = 18.0 / float(diskCrossings);
                    naturalRingBoost += orderBoost * proximityToPhoton;
                    // Moderate boost even at larger radii (lensed secondary image)
                    naturalRingBoost += 4.0 / float(diskCrossings);
                }
                // These boosts are artistic; scientific mode keeps pure radiance.
                if (scientificMode == 1) naturalRingBoost = 1.0;
                
                // Apply disk self-shadowing attenuation
                float selfShadow = (scientificMode == 1) ? 1.0 : exp(-diskShadowTau);
                vec3 crossEmission = emission * selfShadow * naturalRingBoost;
                
                // Composite this crossing over previous ones (front-to-back)
                accumulatedColor += crossEmission * (1.0 - accumulatedAlpha);
                accumulatedAlpha += alpha * (1.0 - accumulatedAlpha);
                diskHit = true;
                // Scientific: an optically thick disk stops the ray at its first
                // in-disk crossing. Secondary / photon-ring images still appear
                // because those rays first cross the plane outside rIn..rOut.
                if (scientificMode == 1) break;
            }
        }
        
        pos = newPos;
        dir = newDir;
        lastSide = newSide;
        
        // Early exit if disk fully opaque or all volumes saturated
        if (accumulatedAlpha > 0.98 && blrAlphaAcc > 0.85) break;
        // Skip remaining march for rays that have left the scene
        if (totalDist > MAX_DIST * 0.85 && accumulatedAlpha > 0.5) break;
    }
    
    // Sample background: black if absorbed by BH, otherwise bent-ray skybox
    vec3 bgColor = absorbed ? vec3(0.0) : sampleBackground(dir);

    // Add large-scale structures as distant emission
    vec3 distantPos = ro + dir * MAX_DIST * 2.0;  // Approximate distant position
    vec3 hostEmission = hostGalaxyEmission(distantPos, bhPos);
    vec3 labEmission = labEmission(distantPos, bhPos);
    vec3 cgmEmission = cgmEmission(distantPos, bhPos);
    bgColor += hostEmission + labEmission + cgmEmission;

    // === GRAVITATIONAL BLUESHIFT OF BACKGROUND STARLIGHT ===
    // An observer at radius r_obs from the BH measures photons arriving from
    // infinity (distant stars) with a frequency ratio:
    //   f_obs / f_∞ = 1 / √(1 - Rs/r_obs)
    // Deep in the gravitational well, the entire external universe appears as a
    // warped, blue-shifted halo, background stars become brighter and bluer.
    // Near the event horizon, this blueshift becomes extreme and light shifts
    // beyond the visible spectrum into UV/X-ray.
    if (!absorbed && showBlueshift != 0) {
        float rCamera = length(cameraPos - bhPos);
        float gCamera = sqrt(max(1.0 - bhRadius / rCamera, 0.001));
        if (gCamera < 0.98) {
            // At r = 1.01 Rs: gCamera ≈ 0.1 → freqShift ≈ 10 (extreme UV)
            // At r = 2 Rs: gCamera ≈ 0.71 → freqShift ≈ 1.41 (mild blue)
            // At r = 10 Rs: gCamera ≈ 0.95 → freqShift ≈ 1.05 (barely visible)
            float bgFreqShift = 1.0 / max(gCamera, 0.02);
            bgColor = applyFrequencyShift(bgColor, bgFreqShift);
        }
    }

    // Composite layers: body acts as opaque "background" when hit (the
    // ray-march already stopped at the body, so BLR/disk/jet accumulators
    // only contain emission BETWEEN camera and body, i.e. in front of it).
    vec3 result = bgColor;

    // Layer opaque orbiting body over the sky/BH background first
    if (orbBodyHit) {
        result = mix(result, orbBodyHitColor, orbBodyHitAlpha);
    }

    // Stellar corona, additive halo around every body, visible whether or
    // not the ray hits the body's surface. This is what gives stars their
    // characteristic glow and makes them readable as suns rather than spheres.
    result += coronaAcc;

    // Layer BLR storm clouds (in front of body, behind the thin disk)
    if (blrAlphaAcc > 0.0) {
        result = result * (1.0 - blrAlphaAcc) + blrAcc;
    }

    // Layer primary thin accretion disk over
    result = mix(result, accumulatedColor, accumulatedAlpha);

    // Add jets on top (additive)
    result += jetAcc;

    // Composite the black hole star envelope over everything (it wraps the BH,
    // darkened toward the centre so the horizon shadow reads as a dark core).
    float bhStarAlphaOut = bhStarAlpha * bhStarCoreDark;
    if (showBHStar != 0 && bhStarAlphaOut > 0.0) {
        result = result * (1.0 - bhStarAlphaOut) + bhStarAcc * bhStarCoreDark;
    }

    outColor = result;
    outAlpha = max(max(accumulatedAlpha, blrAlphaAcc), bhStarAlphaOut);
}

/*----------------------Main function-----------------------*/
void main() {
    vec2 juv = fragUV + pixelJitter / resolution; // sub-pixel jitter for still-frame / beauty-shot accumulation (0 while navigating)
    vec3 rayDir = getRayDir(juv, cameraPos, cameraDir, cameraUp, fov); // Compute initial ray direction from camera through pixel
    vec3 rayOrigin = cameraPos;
    gDiskLz = photonLz(cameraPos, rayDir);
    
    // No early sphere test here, the ray marcher handles absorption
    // after accumulating any disk/BLR/jet emission in front of the BH.
    
    vec3 color; // Nothing beats a jet 2 holiday - I mean the color of a ray after tracing through the scene
    float alpha;
    bool absorbed; // Whether the ray is to be absorbed/terminated by the event horizon (for the tangential rays that skim the photon sphere, we still want to accumulate the disk emission before absorption)
    vec3 absorbPos;
    
    traceRay(rayOrigin, rayDir, blackHolePos, blackHoleRadius, color, alpha, absorbed, absorbPos);
    
    // ================================================================
    // PHOTON RING, thin bright ring at the black hole shadow boundary.
    // The shadow edge corresponds to the critical impact parameter:
    //   b_crit = 3√3/2 × Rs ≈ 2.598 Rs  (Schwarzschild)
    // Light at this impact parameter orbits the BH multiple times,
    // creating a bright thin ring of stacked disk images. A buried neutron
    // star doesn't produce this: skip it entirely for bhStarNeutronCore.
    // This MUST apply to both absorbed and non-absorbed rays since the ring
    // straddles the shadow boundary.
    // ================================================================
    if (bhStarNeutronCore == 0 && horizonlessObject == 0 && scientificMode == 0) {
        // Project BH center to screen-space for proper ring placement
        vec3 toBH = blackHolePos - cameraPos;
        vec3 camRight = normalize(cross(cameraDir, cameraUp));
        vec3 camUpN   = normalize(cross(camRight, cameraDir));
        float zDist = dot(toBH, cameraDir);
        
        if (zDist > 0.0) {
            float xProj = dot(toBH, camRight);
            float yProj = dot(toBH, camUpN);
            
            // Convert to normalized screen coordinates
            float tanHalfFov = tan(radians(fov) * 0.5);
            float aspect = resolution.x / resolution.y;
            vec2 bhScreen = vec2(
                0.5 + (xProj / zDist) / (2.0 * tanHalfFov * aspect),
                0.5 + (yProj / zDist) / (2.0 * tanHalfFov)
            );
            
            // Distance from this pixel to the BH center in screen space
            vec2 pixDelta = (fragUV - bhScreen) * vec2(aspect, 1.0);
            float distFromBH = length(pixDelta);
            
            // Critical impact parameter: shadow edge radius
            // b_crit = 3√3/2 × Rs ≈ 2.598 Rs for Schwarzschild
            // Enlarged for a more prominent visual photon ring
            float bCrit = 3.4 * blackHoleRadius;
            float shadowAngular = bCrit / zDist;
            float shadowScreen = shadowAngular / (2.0 * tanHalfFov);
            
            // Bright ring at the shadow edge, razor-thin photon ring
            float ringDist = abs(distFromBH - shadowScreen);
            float ringWidth = shadowScreen * 0.04;  // Thin, physically correct
            float ring = exp(-ringDist * ringDist / (ringWidth * ringWidth));
            
            // Subtle secondary glow just outside shadow edge
            float glowWidth = shadowScreen * 0.15;
            float glow = exp(-ringDist * ringDist / (glowWidth * glowWidth)) * 0.3;
            
            // Only brighten at/outside the shadow edge, NO bleed inside
            float insideShadow = smoothstep(shadowScreen * 0.92, shadowScreen, distFromBH);
            float outerFalloff = smoothstep(shadowScreen * 1.25, shadowScreen * 1.02, distFromBH);
            float edgeBright = insideShadow * outerFalloff;
            
            vec3 ringColor = vec3(1.0, 0.85, 0.55); // Warm gold matching inner disk
            color += ringColor * (ring * 1.8 + glow) * edgeBright;

            /* THis is the toggle for the X-ray corona: the compact, hot (kT ~ 100 keV) Comptonizing cloud
            // that sits just above the inner disk and up-scatters disk photons
            // into hard X-rays. Nearly every AGN and X-ray binary has one, so
            without it the inner region looks a bit bare. We draw it as a soft
             blue-white haze hugging the shadow, a few Rs across, and keep it
             out of the shadow interior so it doesn't fill the hole in.*/
            if (showCorona != 0) {
                float coronaScreen = shadowScreen * 1.9;
                float cd = distFromBH / max(coronaScreen, 1e-4);
                float corona = exp(-cd * cd * 2.2);
                corona *= smoothstep(shadowScreen * 0.85, shadowScreen * 1.05, distFromBH);
                vec3 coronaCol = vec3(0.72, 0.86, 1.05); // hard X-ray blue-white
                color += coronaCol * corona * 0.30;
            }
        }
    }
    
    if (absorbed) { 
        // A buried neutron star (Thorne-Zytkow style core) shades as a hot
        // limb-darkened surface, reusing the orbiting NeutronStar body technique.
        // Regular black holes keep the original behaviour untouched: the
        // traceRay/ring compositing already produced the correct result in
        // `color`, so just output it as-is (nothing escapes the horizon, but
        // the ring/corona glow right at the boundary is part of that output).
        vec3 result = color;
        if (bhStarNeutronCore != 0) {
            vec3 n  = normalize(absorbPos - blackHolePos);
            vec3 vw = normalize(cameraPos - absorbPos);
            float mu = max(dot(n, vw), 0.0);
            vec3 hot = mix(bhStarCoreColor, vec3(1.0), pow(mu, 2.0) * 0.6);
            result = hot * (0.5 + 0.5 * mu) * 2.4;
        }
        FragColor = vec4(result, 1.0);
        return;
    }
    
    // Output linear HDR (post-processing handles tonemapping and bloom)
    FragColor = vec4(color, 1.0);
}
