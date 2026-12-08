// ============================================================
// observables.hpp: what a distant telescope would measure
// ============================================================
// Header-only with no GUI/GL/JSON deps, so the bare-compiler CI job can build
// it. Might move into the UAP core at some point.
//
//   - angular-diameter distance D_A(z), flat LambdaCDM (Planck 2018)
//   - Schwarzschild shadow angular diameter, theta = 2 * sqrt(27) * GM / (c^2 D_A)
//
// Spin: a Kerr shadow shrinks and gets flattened, but the mean diameter stays
// within ~4% of the Schwarzschild one for any spin/inclination (Johannsen &
// Psaltis 2010, roughly). So we just report the Schwarzschild number and say
// so in the UI. PHYSICS.md ch. 7 has the full Kerr contour if anyone cares.
// TODO: double check that 4% figure against the paper, going from memory here
#pragma once
#include <cmath>
#include "../2D/2D-physics/units.hpp"

namespace observables {

constexpr double PARSEC_M     = 3.0856775814913673e16;   // IAU 2015
constexpr double RAD_TO_UAS   = 180.0 / 3.14159265358979323846 * 3600.0 * 1.0e6;

/*--------- Cosmology: flat LambdaCDM, Planck 2018 (TT,TE,EE+lowE+lensing+BAO) ---------*/
// Agrees with astropy's Planck18 to about 0.16% in D_A out to z = 10.1. The
// leftover is the massive neutrino term, which astropy models separately and
// we just lump into matter + radiation.
struct Cosmology {
    double H0_kms_Mpc = 67.66;
    double OmegaM     = 0.30966;
    double Tcmb_K     = 2.7255;
    double Neff       = 3.046;

    // Photons + relativistic neutrinos: Omega_r h^2 = 2.469e-5 (Tcmb/2.7255)^4 (1 + 0.2271 Neff)
    double omegaR() const {
        const double h = H0_kms_Mpc / 100.0;
        const double t = Tcmb_K / 2.7255;
        return 2.469e-5 * t * t * t * t * (1.0 + 0.2271 * Neff) / (h * h);
    }
    double E(double z) const {           // H(z) / H0
        const double a1 = 1.0 + z;
        const double Or = omegaR();
        const double OL = 1.0 - OmegaM - Or;
        return std::sqrt(Or * a1 * a1 * a1 * a1 + OmegaM * a1 * a1 * a1 + OL);
    }
    // Comoving distance [m]: D_C = (c/H0) * integral_0^z dz'/E(z'), Simpson's rule.
    double comovingDistance_m(double z) const {
        if (z <= 0.0) return 0.0;
        const int n = 4000;                // has to be even for Simpson. way overkill honestly
        const double h = z / n;
        double sum = 1.0 / E(0.0) + 1.0 / E(z);
        for (int i = 1; i < n; ++i)
            sum += (i % 2 ? 4.0 : 2.0) / E(i * h);
        const double hubbleDistance_m = units::c_SI / (H0_kms_Mpc * 1000.0) * 1.0e6 * PARSEC_M;
        return hubbleDistance_m * sum * h / 3.0;
    }
    // Angular-diameter distance [m]: D_A = D_C / (1 + z) in a flat universe.
    double angularDiameterDistance_m(double z) const {
        return comovingDistance_m(z) / (1.0 + z);
    }
};

/*--------- Distance to an object: either a direct distance or a redshift ---------*/
// Nearby stuff (Milky Way, Local Group, M87) has a direct distance. Don't use
// redshift for those, peculiar velocity dominates it.
inline double angularDiameterDistance_m(double distancePc, double redshift,
                                        const Cosmology& cosmo = {}) {
    if (distancePc > 0.0) return distancePc * PARSEC_M;
    if (redshift   > 0.0) return cosmo.angularDiameterDistance_m(redshift);
    return 0.0;
}

/*--------- Shadow angular diameter ---------*/
// Critical impact parameter is b_c = sqrt(27) GM/c^2, so the shadow diameter is
// 2 b_c / D_A (small angle, D_A >> b_c). Returns 0 if we don't know the distance.
inline double shadowAngularDiameter_uas(double massSolar, double distance_m) {
    if (massSolar <= 0.0 || distance_m <= 0.0) return 0.0;
    const double b_crit_m = std::sqrt(27.0) * units::solarMassToGeomMeters(massSolar);
    return 2.0 * b_crit_m / distance_m * RAD_TO_UAS;
}

// prediction vs measurement, within n sigma?
inline bool withinSigma(double predicted, double measured, double sigma, double n = 1.0) {
    return sigma > 0.0 && std::abs(predicted - measured) <= n * sigma;
}

} // namespace observables
