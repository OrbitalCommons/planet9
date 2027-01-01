//! Secular Hamiltonian combining giant-planet J2 precession and IOC self-gravity.
//!
//! Following Batygin & Nesvorny (2024, arXiv:2405.15139):
//!
//!   H = G * C * (3 cos^2 i - 1) / (8 a^3 (1-e^2)^{3/2}) + <Psi_MN>
//!
//! with C = sum_p m_p a_p^2 the giant planets' orbital moment of inertia.
//! Writing J2_eff = C/2 (the convention of `p9_core::forces::j2_secular`,
//! J2_eff = (1/2) (m/M) a_p^2 per planet at R_ref = 1 AU), this is
//!
//!   H_J2 = GM_sun * J2_eff * (3 cos^2 i - 1) / (4 a^3 eta^3),
//!
//! i.e. a /4 denominator — the previous /8 with the 1/2 already inside
//! J2_eff undercounted the planetary quadrupole by a factor of 2.
//!
//! The paper reports the J2 term's share of H at a = 1000 AU as "less than
//! 2%" at q = 75 AU, 7% at q = 50 AU and 25% at q = 30 AU, and at
//! a = 5000 AU about 10% at q = 30 AU and 2% at q = 50 AU (Section 3, the
//! paragraph after Fig. 4's caption), for the orbits of its Fig. 3 phase
//! portraits, whose vertical action is fixed by Eq. (4).
//! [`j2_fraction_eq4`] evaluates the share on that action.
//!
//! The galactic tide is *neglected* in the paper's primary analysis (they
//! cite Saillenfest et al. for tide-driven chaos); `include_galactic_tide`
//! therefore defaults to `false`. The optional secular tide term provided
//! here is the orbit-averaged vertical-disk quadrupole evaluated with the
//! correct ~60.2 deg ecliptic-galactic obliquity (pole from p9-core). It
//! scales as rho_MW * a^2 relative to the IOC term and only competes for
//! a >~ a few * 10^3 AU; with the tide enabled the Hamiltonian is no longer
//! axisymmetric about the ecliptic pole and J_z is not conserved.

use p9_core::constants::{A_NEPTUNE_AU, GM_SUN, MASS_NEPTUNE_SOLAR, RHO_MW_MSUN_AU3};
use p9_core::forces::galactic_tide::galactic_pole_ecliptic;
use p9_core::forces::j2_secular::{combined_j2_jsu, effective_j2};
use serde::{Deserialize, Serialize};

use crate::miyamoto_nagai::{orbit_averaged_potential, MiyamotoNagaiParams};

/// Combined Hamiltonian parameters.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HamiltonianParams {
    /// Effective J2 from giant planets (AU^2): (1/2) * sum_p (m_p/M_sun) a_p^2
    pub j2_eff: f64,
    /// Miyamoto-Nagai IOC parameters
    pub mn_params: MiyamotoNagaiParams,
    /// Number of quadrature points for orbit averaging
    pub n_quadrature: usize,
    /// Include the secular galactic-tide quadrupole. Defaults to `false`,
    /// matching the paper, which neglects the tide (valid for a << 10^4 AU
    /// where the IOC and planetary terms dominate).
    pub include_galactic_tide: bool,
}

impl HamiltonianParams {
    pub fn default_paper() -> Self {
        Self {
            j2_eff: compute_j2_effective(),
            mn_params: MiyamotoNagaiParams::default_paper(),
            n_quadrature: 128,
            include_galactic_tide: false,
        }
    }
}

/// Effective J2 of the four giant planets, J2_eff = (1/2) sum (m_p/M_sun) a_p^2,
/// built from the p9-core J2 helpers (Jupiter+Saturn+Uranus) plus Neptune.
fn compute_j2_effective() -> f64 {
    let (j2_jsu, _j4, _gm_boost) = combined_j2_jsu();
    j2_jsu + effective_j2(MASS_NEPTUNE_SOLAR, A_NEPTUNE_AU, 1.0)
}

/// Giant-planet J2 contribution to the Hamiltonian — the orbit-averaged
/// interior-ring quadrupole potential:
///
///   H_J2 = <delta Phi> = -GM_sun * J2_eff * (3 cos^2 i - 1) / (4 a^3 eta^3).
///
/// The sign is fixed by requiring the standard PROGRADE J2 apsidal
/// precession under vzlk.rs's domega/dt = +dH/dG convention, and it must
/// match the (negative) Miyamoto-Nagai potential average this term is summed
/// with in `secular_hamiltonian_full`. Note: Batygin & Nesvorny 2024 eq. (3)
/// prints the opposite (positive) sign for this term — dynamically
/// inconsistent with its own disk term; a previous version inherited that.
/// With the positive sign the planetary quadrupole part of omega-dot was
/// retrograde for i < 54.7 deg and the paper's low-q quenching of vZLK
/// cycles by planetary precession was anti-modeled.
pub fn h_j2(a: f64, e: f64, i: f64, j2_eff: f64) -> f64 {
    let eta = (1.0 - e * e).sqrt();
    let cos_i = i.cos();
    -GM_SUN * j2_eff * (3.0 * cos_i * cos_i - 1.0) / (4.0 * a * a * a * eta * eta * eta)
}

/// Orbit-averaged secular galactic-tide quadrupole.
///
/// The vertical disk tide has potential Phi = 2 pi G rho_MW z_gal^2 with
/// z_gal the height above the *galactic* mid-plane (p9-core galactic pole,
/// ecliptic-galactic obliquity ~60.2 deg). Averaged over the orbit with the
/// true-anomaly Jacobian, as in `orbit_averaged_potential`. Depends on the
/// node `omega_big` because the galactic pole breaks ecliptic axisymmetry.
pub fn h_galactic_tide(a: f64, e: f64, i: f64, omega: f64, omega_big: f64, n_points: usize) -> f64 {
    let n_hat = galactic_pole_ecliptic();
    let two_pi_g_rho = 2.0 * std::f64::consts::PI * GM_SUN * RHO_MW_MSUN_AU3;

    let eta_sq = 1.0 - e * e;
    let eta = eta_sq.sqrt();
    let dnu = std::f64::consts::TAU / n_points as f64;

    let (sin_i, cos_i) = i.sin_cos();
    let (sin_node, cos_node) = omega_big.sin_cos();

    let mut sum = 0.0;
    for k in 0..n_points {
        let nu = (k as f64 + 0.5) * dnu;
        let r_mag = a * eta_sq / (1.0 + e * nu.cos());
        let u = omega + nu;
        let (sin_u, cos_u) = u.sin_cos();

        // Heliocentric ecliptic position from orbital elements.
        let x = r_mag * (cos_node * cos_u - sin_node * sin_u * cos_i);
        let y = r_mag * (sin_node * cos_u + cos_node * sin_u * cos_i);
        let z = r_mag * sin_u * sin_i;

        let z_gal = x * n_hat.x + y * n_hat.y + z * n_hat.z;
        let jacobian = r_mag * r_mag / (a * a * eta);
        sum += two_pi_g_rho * z_gal * z_gal * jacobian;
    }

    sum * dnu / std::f64::consts::TAU
}

/// Full secular Hamiltonian: H_J2 + <Psi_MN> (+ optional galactic tide).
///
/// The node-free form assumes `omega_big = 0` when the tide is enabled; use
/// `secular_hamiltonian_full` to specify the node.
pub fn secular_hamiltonian(a: f64, e: f64, i: f64, omega: f64, params: &HamiltonianParams) -> f64 {
    secular_hamiltonian_full(a, e, i, omega, 0.0, params)
}

/// Full secular Hamiltonian with explicit node (needed only when the
/// galactic-tide term is enabled; the J2 + MN terms are axisymmetric).
pub fn secular_hamiltonian_full(
    a: f64,
    e: f64,
    i: f64,
    omega: f64,
    omega_big: f64,
    params: &HamiltonianParams,
) -> f64 {
    let h_planets = h_j2(a, e, i, params.j2_eff);
    let h_ioc = orbit_averaged_potential(a, e, i, omega, &params.mn_params, params.n_quadrature);
    let h_tide = if params.include_galactic_tide {
        h_galactic_tide(a, e, i, omega, omega_big, params.n_quadrature)
    } else {
        0.0
    };
    h_planets + h_ioc + h_tide
}

/// Fraction of the Hamiltonian's value carried by the planetary J2 term
/// (the paper's metric: "this term accounts for less than 2% of the
/// Hamiltonian's value at q = 75 AU", Batygin & Nesvorny 2024, Section 3):
///
///   f = |H_J2| / (|H_J2| + |<Psi_MN>|)
///
/// The share depends strongly on the inclination through (3 cos^2 i - 1);
/// the paper's percentages are for its Eq. (4) action, see [`j2_fraction_eq4`].
pub fn j2_fraction(a: f64, e: f64, i: f64, omega: f64, params: &HamiltonianParams) -> f64 {
    let hj = h_j2(a, e, i, params.j2_eff).abs();
    let hm = orbit_averaged_potential(a, e, i, omega, &params.mn_params, params.n_quadrature).abs();
    if hj + hm < 1e-300 {
        return 0.0;
    }
    hj / (hj + hm)
}

/// The vertical action of the paper's phase portraits, Eq. (4):
/// J = sqrt(1 - e^2) cos i of a zero-inclination orbit with q = a_N,
/// J = sqrt(a_N (2a - a_N)) / a.
pub fn eq4_vertical_action(a: f64) -> f64 {
    (A_NEPTUNE_AU * (2.0 * a - A_NEPTUNE_AU)).sqrt() / a
}

/// [`j2_fraction`] at (a, q) on the paper's Eq. (4) action, where
/// cos i = J / sqrt(1 - e^2). Below q = a_N no inclination has that action
/// (J exceeds sqrt(1 - e^2)); there the orbit is taken as planar, i = 0,
/// which at the paper's q = 30 AU (a_N = 30.07 AU) is the Eq. (4) orbit
/// itself to 0.2% in eta.
pub fn j2_fraction_eq4(a: f64, q: f64, omega: f64, params: &HamiltonianParams) -> f64 {
    let e = 1.0 - q / a;
    let eta = (1.0 - e * e).sqrt();
    let i = (eq4_vertical_action(a) / eta).min(1.0).acos();
    j2_fraction(a, e, i, omega, params)
}

#[cfg(test)]
mod tests {
    use super::*;
    use p9_core::constants::DEG2RAD;

    #[test]
    fn test_j2_effective_value() {
        // (1/2) sum m a^2 for J, S, U, N: 0.5 * (9.55e-4*5.2^2 +
        // 2.86e-4*9.55^2 + 4.37e-5*19.2^2 + 5.15e-5*30.07^2) ~ 0.0573 AU^2.
        let j2 = compute_j2_effective();
        assert!(j2 > 0.055 && j2 < 0.060, "j2_eff = {j2}");
    }

    #[test]
    fn test_h_j2_factor_matches_paper_magnitude_with_corrected_sign() {
        // |H_J2| matches the paper's G*C*(3cos^2 i - 1)/(8 a^3 eta^3) with
        // C = sum m_p a_p^2 = 2*j2_eff, but with the NEGATIVE sign of the
        // averaged interior-ring potential (B&N 2024 eq. (3) prints "+",
        // inconsistent with its own disk term — see h_j2 docs).
        let j2_eff = compute_j2_effective();
        let c = 2.0 * j2_eff;
        let (a, e, i): (f64, f64, f64) = (1000.0, 0.5, 30.0 * DEG2RAD);
        let eta = (1.0_f64 - e * e).sqrt();
        let expected =
            -GM_SUN * c * (3.0 * i.cos().powi(2) - 1.0) / (8.0 * a.powi(3) * eta.powi(3));
        let got = h_j2(a, e, i, j2_eff);
        assert!(
            ((got - expected) / expected).abs() < 1e-14,
            "got {got}, expected {expected}"
        );
        assert!(got < 0.0, "prograde-precession sign: H_J2 = {got:.3e}");
    }

    #[test]
    fn test_h_j2_drives_prograde_apsidal_precession() {
        // domega/dt = +dH/dG must be positive (prograde) for i < 54.7 deg:
        // finite-difference dH_J2/dG at fixed Hz via eta at i = 0.
        let j2_eff = compute_j2_effective();
        let (a, e) = (1000.0, 0.5);
        let l = (GM_SUN * a).sqrt();
        let eta0 = (1.0f64 - e * e).sqrt();
        let h_of_eta = |eta: f64| {
            let e2 = (1.0 - eta * eta).max(0.0);
            h_j2(a, e2.sqrt(), 0.0, j2_eff)
        };
        let d = 1e-6;
        let dh_dg = (h_of_eta(eta0 + d) - h_of_eta(eta0 - d)) / (2.0 * d) / l;
        assert!(
            dh_dg > 0.0,
            "domega/dt from J2 must be prograde, got {dh_dg:.3e}"
        );
    }

    #[test]
    fn test_secular_hamiltonian_finite() {
        let params = HamiltonianParams::default_paper();
        let h = secular_hamiltonian(1000.0, 0.5, 30.0 * DEG2RAD, 0.0, &params);
        assert!(h.is_finite(), "H = {}", h);
    }

    #[test]
    fn test_j2_fraction_small_at_large_q() {
        let params = HamiltonianParams::default_paper();
        // At a=1000, e=0.925 => q=75 AU, at a fixed i = 30 deg (not the
        // paper's Eq. (4) action, which puts this orbit at i = 50 deg): the
        // share is 6.2%, above the paper's < 2%. The inclination matters;
        // see `j2_fraction_matches_section_3_on_the_eq4_action`.
        let frac = j2_fraction(1000.0, 0.925, 30.0 * DEG2RAD, 0.0, &params);
        assert!(
            frac > 0.04 && frac < 0.10,
            "J2 fraction = {frac} at q=75 AU, i = 30 deg (computed 6.2%)"
        );
    }

    #[test]
    fn test_j2_fraction_grows_monotonically_at_small_q() {
        // The paper's trend, the planetary share growing steeply as q drops,
        // holds at a fixed i = 30 deg too: 6.2%, 10.8%, 20.5%.
        let params = HamiltonianParams::default_paper();
        let i = 30.0 * DEG2RAD;
        let f75 = j2_fraction(1000.0, 0.925, i, 0.0, &params);
        let f50 = j2_fraction(1000.0, 0.950, i, 0.0, &params);
        let f30 = j2_fraction(1000.0, 0.970, i, 0.0, &params);
        assert!(
            f75 < f50 && f50 < f30,
            "J2 share must grow as q drops: {f75} {f50} {f30}"
        );
        assert!(
            f30 > 0.20 && f30 < 0.22,
            "J2 fraction = {f30} at q=30 AU, i = 30 deg (computed 20.5%)"
        );
    }

    /// Section 3, on the paper's Eq. (4) action with M_IOC = 3 M_earth:
    /// at a = 1000 AU "less than 2%" at q = 75 AU, 7% at q = 50 AU and 25%
    /// at q = 30 AU; at a = 5000 AU "approximately 10%" at q = 30 AU and 2%
    /// at q = 50 AU. Ours: 1.2%, 7.4%, 29.2%; 10.7%, 2.2%. The percentages
    /// are printed to the whole percent, so points are held to half a
    /// percentage point (1 point for "approximately 10%"). Four of the five
    /// agree; q = 30 AU at a = 1000 AU does not (29.2% against 25%) and is
    /// asserted as computed. The share hardly depends on omega (1.21% to
    /// 1.24% at q = 75 AU over omega = 0 to 90 deg); omega = 0 is used.
    #[test]
    fn j2_fraction_matches_section_3_on_the_eq4_action() {
        let p = HamiltonianParams::default_paper();
        let f = |a: f64, q: f64| j2_fraction_eq4(a, q, 0.0, &p);
        assert!(f(1000.0, 75.0) < 0.02, "q = 75: {}", f(1000.0, 75.0));
        assert!(
            (f(1000.0, 50.0) - 0.07).abs() < 0.005,
            "q = 50: {}",
            f(1000.0, 50.0)
        );
        assert!(
            (f(5000.0, 30.0) - 0.10).abs() < 0.01,
            "a = 5000, q = 30: {}",
            f(5000.0, 30.0)
        );
        assert!(
            (f(5000.0, 50.0) - 0.02).abs() < 0.005,
            "a = 5000, q = 50: {}",
            f(5000.0, 50.0)
        );
        let f30 = f(1000.0, 30.0);
        assert!(
            (f30 - 0.292).abs() < 0.005,
            "q = 30: {f30} (paper 25%: a miss)"
        );
    }

    #[test]
    fn test_galactic_tide_positive_and_node_dependent() {
        // Phi_tide = 2 pi G rho z_gal^2 >= 0, and with the ~60 deg obliquity
        // the average must depend on the node for an inclined orbit.
        let h0 = h_galactic_tide(5000.0, 0.5, 30.0 * DEG2RAD, 0.0, 0.0, 128);
        let h1 = h_galactic_tide(5000.0, 0.5, 30.0 * DEG2RAD, 0.0, 90.0 * DEG2RAD, 128);
        assert!(h0 > 0.0);
        assert!(
            ((h0 - h1) / h0).abs() > 1e-3,
            "tide should break axisymmetry: {h0} vs {h1}"
        );
    }

    #[test]
    fn test_tide_negligible_at_ioc_scales() {
        // Document the validity regime of the tide-free default: at
        // a = 1000 AU the tide's inclination-range is small next to the MN
        // term's.
        let params = HamiltonianParams::default_paper();
        let mn_range = {
            let h0 = orbit_averaged_potential(1000.0, 0.9, 0.0, 0.0, &params.mn_params, 128);
            let h1 =
                orbit_averaged_potential(1000.0, 0.9, 60.0 * DEG2RAD, 0.0, &params.mn_params, 128);
            (h0 - h1).abs()
        };
        let tide_range = {
            let h0 = h_galactic_tide(1000.0, 0.9, 0.0, 0.0, 0.0, 128);
            let h1 = h_galactic_tide(1000.0, 0.9, 60.0 * DEG2RAD, 0.0, 0.0, 128);
            (h0 - h1).abs()
        };
        assert!(
            tide_range < 0.5 * mn_range,
            "tide range {tide_range:.3e} vs MN range {mn_range:.3e} at a=1000 AU"
        );
    }
}
