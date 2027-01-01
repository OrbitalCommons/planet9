//! Reproduction of Kenyon & Bromley (2015), "Formation of Super-Earth Mass
//! Planets at 125–250 AU from a Solar-type Star", ApJ 806, 42
//! (arXiv:1501.05659).
//!
//! # What the paper does
//!
//! The paper runs a suite of single-annulus coagulation calculations
//! (the *Orchestra* code: particle-in-a-box collision rates, Fokker–Planck
//! stirring and damping, fragmentation with a power-law debris spectrum) for a
//! ring of width δa = 0.2a at 125 AU and 250 AU around a 1 M⊙ star. Swarms of
//! 1 cm–10 m planetesimals grow into super-Earths on 1–3 Gyr time scales; the
//! key ingredient is collisional damping of the small debris, which triggers a
//! second runaway growth phase.
//!
//! Two things are reproduced here. The closed-form numbers the paper derives
//! from its stated set-up (first table), and the coagulation calculations
//! themselves, with a single-annulus code written from the paper's §3 and
//! Appendix and the references it cites ([`coag`], [`rates`], [`stirring`];
//! second table). Orchestra is not public, so the code follows the printed
//! equations; each formula's source is named where it is used. Nothing is
//! tuned to a published result. Every published value below is quoted from
//! the arXiv v2 text.
//!
//! # Coagulation runs: published against ours
//!
//! The current film uses the paper's δ = 2^(1/4) for 60 Myr. With distinct-body
//! stirring/damping (same-bin partners N−1, not N), it reaches 1 km at
//! 19.8496 Myr, versus the paper's ~3 Myr. The old coarse-bin film value
//! 24.5932 Myr is superseded, not silently recalibrated. Seeds 1–3 give
//! 19.45–19.85 Myr to 1 km but 438–1514 km at 60 Myr; halving the step
//! tolerance gives 20.0605 Myr and 1179 km. Later sizes are not converged.
//! A one-body regression exposed the self-stirring error, but correcting it
//! does not explain the early growth-time miss. See
//! `reports/numerics/super-earths-resolution.md` and its raw summary CSV.
//!
//! The table below records **historical pre-fix runs**, not freshly measured
//! outputs. Its 10 Gyr cases use δ = 2, four times coarser in log mass than
//! the paper. The audit report records current reruns separately and
//! supersedes those historical values. Neither the old nor current coarse
//! cases establish a paper-resolution super-Earth formation result.
//!
//! | quantity | published | ours | verdict |
//! |---|---|---|---|
//! | equilibrium i/e, mono-disperse ring (App. A.2) | 0.55 | 0.546 | reproduced |
//! | equilibrium e_eq (App. A.2) | 2.38 × 10⁻⁴ (R/1 km) | 5.28 × 10⁻⁴ (R/1 km) | ratio 2.22 |
//! | time to e_eq/e from 10⁻² e_eq (Fig. 22) | 1.67 (R/1 km) Myr | 1.11 Myr | ratio 0.67 |
//! | Levison–Morbidelli damping test, t_e, t_i (App. A.2) | 350, 400 yr | 410, 410 yr | ratios 1.17, 1.03 |
//! | 1 cm → 10 cm (§4.1.1) | ∼10⁵ yr | 4.2 × 10⁴ yr (6.6 × 10⁴ at δ = 2) | reproduced (order of magnitude quoted) |
//! | 10 cm → 1 m | another ∼10⁶ yr | 0.65 Myr (0.73 Myr at δ = 2) | reproduced |
//! | r_max = 10 m | 1 Myr | 7.1 Myr (8.3 Myr at δ = 2) | ratio 7 |
//! | r_max = 1 km | 3 Myr | 19.9 Myr (25 Myr at δ = 2) | ratio 7 |
//! | r_max = 10 km | 30 Myr | 20.7 Myr (30 Myr at δ = 2) | ratio 0.7 |
//! | r_max = 100 km | 200–300 Myr | 21.6 Myr (88 Myr at δ = 2) | ratio 0.09 (0.35) |
//! | e_rel of small bodies at r_max = 1 km, 30 km (§4.1.2) | ≈10, ≈10 | 5.1, 0.39 (10.7, 4.7 at δ = 2) | not at 30 km |
//! | r_max = 1000 km | "300–500 Myr", "roughly 1 Gyr" | 345 Myr at δ = 2 | in range at δ = 2 only |
//! | r_max at 10 Gyr, q = 3.5, b = 9/8 | 3000–4500 km, median 3500 | 4470 km at δ = 2 | in range |
//! | mass lost below 1 µm, r₀ = 1 cm | 80% | 84% at δ = 2 | reproduced |
//! | b = 1 against b = 9/8, r_max | 10–15% smaller | 26% smaller (3330 km) | direction only |
//! | q = 4.5, r_max at 10 Gyr | median 9000–12000 km | 6760 km (0.33 M⊕) | trend only; no super-Earth |
//! | time to 1 M⊕ | 1–3 Gyr (abstract) | never reached | not reproduced |
//! | r₀ = 1 km, r_max at 10 Gyr | median 6900 km | 2930 km | ratio 0.42 |
//! | r₀ = 100 km, 1000 km, r_max at 10 Gyr | 500 km, 1500 km | 327 km, 2350 km | ratios 0.65, 1.57 |
//! | time to 100/1000 km at 250 AU / at 125 AU | "roughly 3" for super-Earth formation (§4.2) | 14.8 (100 km), 13.0 (1000 km) | different milestones; not like-for-like |
//!
//! Interpretation of the historical misses (not a quantitative attribution):
//!
//! - **The first runaway and everything timed after it.** At the paper's
//!   spacing our largest bodies detach from the swarm at ~20 Myr and grow
//!   from 1 km to 100 km in under 2 Myr, because the small bodies are not
//!   heated as fast as the largest grow (e_rel 0.4 at r_max = 30 km against
//!   the published ≈10). In the paper the runaway ends at 0.1–0.3 km. The
//!   exact stirring implementation Orchestra uses, including how its singly
//!   tracked bodies stir the swarm, is not available. The cited theoretical
//!   rates are published; the missing implementation is not evidence that
//!   it alone explains this discrepancy. Our δ = 2 times sit closer to the paper only
//!   because coarse bins smear the runaway; they are not converged in δ.
//! - **e_eq.** Our stirring (Ohtsuki et al. 2002) balances our damping
//!   (eqs. A3–A4) at 2.22 times the published eccentricity. The integrals
//!   I_e, I_i of Hornung et al. (1985) in eqs. A3–A4 are not reprinted and
//!   are set to their isotropic value here.
//! - **250 AU.** The coarse runs give ratios of early 100/1000 km milestone
//!   times, not the paper's super-Earth formation times. Neither ring reaches
//!   an Earth mass, so those ratios cannot test the published factor ~3.
//!   The particle-in-a-box rate Σ Ω alone does not determine the later,
//!   nonlinear fragmentation and damping history.
//! - **Super-Earths.** With b = 1 the printed eqs. 3–6 make every small
//!   impactor on a body larger than 7120 km remove more mass than it brings
//!   ([`accretion_limit_radius_km`]), yet
//!   the paper's b = 1 planets reach 7500–10000 km, so Orchestra's outcome
//!   rule differs from the printed one for large targets. With b = 9/8 our
//!   cascade removes the small bodies within ~100 Myr of the first 1000 km
//!   bodies, before the planets grow past 4500–6800 km.
//!
//! # Closed-form headline numbers
//!
//! | quantity | published | where |
//! |---|---|---|
//! | MMSN Σ at 125 AU, Σ = 30 g cm⁻² (a/AU)^(−3/2) | 0.0215 g cm⁻² | §4 |
//! | ring mass at 125 AU, δa = 0.2a | M0 = 15.8 M⊕ | §4 (15.79 M⊕, Appendix) |
//! | Σ at 250 AU for the same M0 | 5.37 × 10⁻³ g cm⁻² | §4 |
//! | that Σ relative to the MMSN at 250 AU | "roughly 70%" | §4 |
//! | debris split (m_esc, m_max,d)/m_c at Q_c/Q*_D = 0.5, b = 1 | (0.25, 0.05) | §3.3, eqs. 5–6 |
//! | same, b = 9/8 | (0.23, 0.045) | §3.3 |
//! | same at Q_c/Q*_D = 1.5, b = 1 | (0.75, 0.15) | §3.3 |
//! | same at Q_c/Q*_D = 1.5, b = 9/8 | (0.79, 0.16) | §3.3 |
//! | radius of the weakest planetesimal (min Q*_D, eq. 4) | "r ≈ 30 m" | §4.1.2 (also "10–100 m", §3.3); see below |
//! | impact speed that shatters 30 m bodies (and with Q*_D/10) | 400 (125) cm s⁻¹ | §5.1 |
//! | planet escape velocity, ρ = 1.5 g cm⁻³ | 9 (R/10⁴ km) km s⁻¹ | eq. 10 |
//! | Solar-System escape speed at 125–250 AU | "roughly 2.5–4 km s⁻¹" | §4.3.4 |
//! | radius above which 0.6 v_esc exceeds that | "R_p ≳ 5000 km" | §4.3.4 |
//! | Hill radius of 2 (4) isolated oligarchs, eqs. 1–2 | 0.028a (0.014a) | §4.3.4 |
//! | corresponding planet masses | ~20 M⊕ (3 M⊕) | §4.3.4 |
//! | mass of R = 9000–12000 km planets, ρ = 1.5 | 0.75–1.8 M⊕ | §4.1.1 |
//! | radius 10⁴ km ↔ mass | "m ≳ 1 M⊕" | §4.1.1 |
//! | formation-time ratio 250 AU / 125 AU, from eq. 11 | "roughly 3 times" | §4.2, §5 |
//! | super-Earths within 3–4 Gyr with M0 ≈ 15 M⊕ | a ≲ 300 AU | §5.4, eq. 11 |
//! | gravitational-stability eccentricity at 125–250 AU | e_s ≈ 10⁻⁴ | Appendix, eq. A6 |
//!
//! # Model and simplifications
//!
//! - Ring mass uses the paper's convention M0 = 2π a δa Σ(a): Σ evaluated at the
//!   ring centre, not integrated across the annulus (integrating the r^(−3/2)
//!   law raises M0 by 0.13% for δa = 0.2a).
//! - Q*_D = Q_b r^β_b + Q_g ρ_p r^β_g (eq. 4) with the paper's §3.3 parameters;
//!   its minimum is found analytically.
//! - The "30 m". The minimum of eq. 4 as printed is at 12.6 m, and at 16.0 m
//!   if the ρ_p factor is dropped; neither is 30 m. The radius where the
//!   strength and gravity terms are equal is 25.2 m as printed (32.0 m
//!   without ρ_p). The paper's own §5.1 arithmetic, 400 cm s⁻¹ to shatter a
//!   30 m body and 125 cm s⁻¹ with Q*_D/10, comes out at 390 and 123 cm s⁻¹
//!   from eq. 4 as printed and at 351 and 111 cm s⁻¹ without ρ_p. So the
//!   printed form and constants are the ones the paper used, and "r ≈ 30 m
//!   have the smallest Q*_D" refers to the strength–gravity transition, not
//!   to the exact minimum.
//! - The coagulation model, its sources and the choices the text leaves open
//!   are documented in [`coag`]; the stirring rates in [`stirring`]; cross
//!   sections, focusing and collision outcomes in [`rates`].
//! - Isolation (eqs. 1–2) is evaluated for n equal oligarchs on circular orbits
//!   (e = 0), so n K a R_H = δa with K = 2√3. The conversion of R_H to a planet
//!   mass uses the single-body Hill radius R_H = a (m / 3M⊙)^(1/3); with the
//!   mutual Hill radius of eq. 1 the masses are half as large (12 and 1.5 M⊕),
//!   which does not match the paper's "20 (3) M⊕". The single-body form
//!   matches, so it is the one the paper used for that sentence.
//! - Eq. 11, t_SE ≈ 1 Gyr (M0 / 15 M⊕)⁻¹ (a / 125 AU)^(3/2), is the paper's own
//!   scaling of its runs; we evaluate it, we do not re-derive it.
//! - Physical constants: G is derived from p9-core's DE440 GM☉ and the solar
//!   mass in kg, so the cgs numbers here share p9-core's mass and length scale.

pub mod coag;
pub mod rates;
pub mod stirring;

use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, GM_SUN};
use p9_core::units::SOLAR_MASS_KG;

/// Planetesimal bulk density ρ_p (g cm⁻³), §3.2.
pub const RHO_P: f64 = 1.5;
/// MMSN normalisation beyond the snow line (g cm⁻² at 1 AU), §4.
pub const SIGMA_MMSN_1AU: f64 = 30.0;
/// Ring width as a fraction of its semimajor axis, δa = 0.2a, §1 and §4.
pub const RING_WIDTH_FRAC: f64 = 0.2;
/// Bulk binding-energy coefficient Q_b (erg g⁻¹ cm^0.4), §3.3.
pub const Q_B: f64 = 2.0e5;
/// Bulk binding-energy exponent β_b, §3.3.
pub const BETA_B: f64 = -0.40;
/// Gravity binding-energy coefficient Q_g (erg g⁻² cm^1.7), §3.3.
pub const Q_G: f64 = 0.22;
/// Gravity binding-energy exponent β_g, §3.3.
pub const BETA_G: f64 = 1.30;
/// Isolation constant K = 2√3 in eq. 1.
pub const K_ISOLATION: f64 = 3.464_101_615_137_754_6;
/// Largest-fragment fraction m_max,d = 0.2 m_esc, §3.3.
pub const LARGEST_FRAGMENT_FRAC: f64 = 0.2;
/// Fraction of the escape velocity that stirred small particles reach, §4.3.4.
pub const STIRRED_FRACTION_OF_VESC: f64 = 0.6;

/// One AU in cm.
pub const AU_CM: f64 = AU_M * 100.0;

/// Gravitational constant in cgs (cm³ g⁻¹ s⁻²), from p9-core's GM☉.
pub fn g_cgs() -> f64 {
    let gm_sun_cgs = GM_SUN * AU_CM.powi(3) / (DAY_S * DAY_S);
    gm_sun_cgs / solar_mass_g()
}

/// Solar mass in grams.
pub fn solar_mass_g() -> f64 {
    SOLAR_MASS_KG * 1.0e3
}

/// Earth mass in grams (p9-core's Earth/Sun ratio times the solar mass).
pub fn earth_mass_g() -> f64 {
    EARTH_MASS_SOLAR * solar_mass_g()
}

/// Minimum-mass solar nebula solid surface density (g cm⁻²) at `a_au`, §4.
pub fn mmsn_sigma(a_au: f64) -> f64 {
    SIGMA_MMSN_1AU * a_au.powf(-1.5)
}

/// Area (cm²) of a ring of width `RING_WIDTH_FRAC · a` centred on `a_au`.
fn ring_area_cm2(a_au: f64) -> f64 {
    let a = a_au * AU_CM;
    2.0 * std::f64::consts::PI * a * RING_WIDTH_FRAC * a
}

/// Mass (M⊕) of a δa = 0.2a ring at `a_au` with surface density `sigma` (g cm⁻²).
pub fn ring_mass_earth(a_au: f64, sigma: f64) -> f64 {
    ring_area_cm2(a_au) * sigma / earth_mass_g()
}

/// Surface density (g cm⁻²) that puts `m_earth` M⊕ in a δa = 0.2a ring at `a_au`.
pub fn ring_sigma_for_mass(a_au: f64, m_earth: f64) -> f64 {
    m_earth * earth_mass_g() / ring_area_cm2(a_au)
}

/// Binding energy Q*_D (erg g⁻¹) of a planetesimal of radius `r_cm`, eq. 4.
pub fn q_star_d(r_cm: f64) -> f64 {
    Q_B * r_cm.powf(BETA_B) + Q_G * RHO_P * r_cm.powf(BETA_G)
}

/// Radius (cm) at which Q*_D is smallest: dQ*_D/dr = 0 in eq. 4.
pub fn weakest_radius_cm() -> f64 {
    (-BETA_B * Q_B / (BETA_G * Q_G * RHO_P)).powf(1.0 / (BETA_G - BETA_B))
}

/// Radius (cm) at which the bulk and gravity terms of eq. 4 are equal,
/// Q_b r^β_b = Q_g ρ_p r^β_g: the strength–gravity transition. With
/// `with_density = false` the gravity coefficient Q_g ρ_p is read as 0.22
/// instead of 0.22 × 1.5.
pub fn strength_gravity_crossover_cm(with_density: bool) -> f64 {
    let qg = if with_density { Q_G * RHO_P } else { Q_G };
    (Q_B / qg).powf(1.0 / (BETA_G - BETA_B))
}

/// Impact speed (cm s⁻¹) at which two equal bodies of radius `r_cm` reach
/// Q_c = `q_scale` · Q*_D(r), i.e. lose half their mass (eq. 6), from eq. 3
/// with μ/m_c = 1/4 and the escape-velocity term (2.7 cm s⁻¹ at 30 m) dropped:
/// v = √(8 Q*_D).
pub fn shatter_speed_cms(r_cm: f64, q_scale: f64) -> f64 {
    (8.0 * q_scale * q_star_d(r_cm)).sqrt()
}

/// Radius (km) above which a body loses more mass than it gains from every
/// small impactor when b = 1, even at zero approach speed.
///
/// For m₁ ≪ m₂ eqs. 3 and 6 with b = 1 give m_esc = 0.25 m₁ (V² + v_esc²)/Q*_D,
/// so accretion needs v_esc² < 4 Q*_D. With eq. 4 that fails for
/// r > [4 Q_g ρ_p / (8πGρ_p/3)]^(1/(2−β_g)), about 7100 km. The paper's b = 1
/// runs nevertheless report planets of 7500–10000 km and 2–3 M⊕, so its code
/// must treat such collisions differently from the printed equations.
pub fn accretion_limit_radius_km() -> f64 {
    let vesc2_per_r2 = 8.0 * std::f64::consts::PI * g_cgs() * RHO_P / 3.0;
    (4.0 * Q_G * RHO_P / vesc2_per_r2).powf(1.0 / (2.0 - BETA_G)) / 1.0e5
}

/// Debris split for a collision, eqs. 5–6 and §3.3: returns
/// `(m_esc, m_max_d)` as fractions of the combined mass m_c.
pub fn debris_split(qc_over_qd: f64, b: f64) -> (f64, f64) {
    let m_esc = 0.5 * qc_over_qd.powf(b);
    (m_esc, LARGEST_FRAGMENT_FRAC * m_esc)
}

/// Surface escape velocity (km s⁻¹) of a body of radius `r_km` at ρ_p, eq. 10.
pub fn planet_escape_velocity_kms(r_km: f64) -> f64 {
    let r = r_km * 1.0e5;
    (8.0 * std::f64::consts::PI * g_cgs() * RHO_P / 3.0).sqrt() * r / 1.0e5
}

/// Escape speed (km s⁻¹) from the Sun at heliocentric distance `a_au`, §4.3.4.
pub fn solar_escape_speed_kms(a_au: f64) -> f64 {
    (2.0 * g_cgs() * solar_mass_g() / (a_au * AU_CM)).sqrt() / 1.0e5
}

/// Smallest planet radius (km) whose stirred particles (0.6 v_esc) reach the
/// Solar-System escape speed at `a_au`, §4.3.4.
pub fn ejecting_radius_km(a_au: f64) -> f64 {
    let v_per_km = planet_escape_velocity_kms(1.0);
    solar_escape_speed_kms(a_au) / (STIRRED_FRACTION_OF_VESC * v_per_km)
}

/// Hill radius (in units of a) at which `n` equal oligarchs on circular orbits
/// exactly fill a δa = 0.2a ring: eqs. 1–2 with e = 0, n K R_H = δa / a.
pub fn isolation_hill_fraction(n: u32) -> f64 {
    RING_WIDTH_FRAC / (f64::from(n) * K_ISOLATION)
}

/// Planet mass (M⊕) whose single-body Hill radius a (m / 3M⊙)^(1/3) is
/// `rh_over_a` · a.
pub fn hill_mass_earth(rh_over_a: f64) -> f64 {
    3.0 * rh_over_a.powi(3) / EARTH_MASS_SOLAR
}

/// Mass (M⊕) of a sphere of radius `r_km` at density ρ_p.
pub fn planet_mass_earth(r_km: f64) -> f64 {
    let r = r_km * 1.0e5;
    4.0 / 3.0 * std::f64::consts::PI * RHO_P * r.powi(3) / earth_mass_g()
}

/// Super-Earth formation time (Gyr) from 1–10 cm pebbles, eq. 11.
pub fn t_super_earth_gyr(m0_earth: f64, a_au: f64) -> f64 {
    (m0_earth / 15.0).recip() * (a_au / 125.0).powf(1.5)
}

/// Largest semimajor axis (AU) at which eq. 11 gives t_SE ≤ `t_gyr`.
pub fn max_a_for_time_au(m0_earth: f64, t_gyr: f64) -> f64 {
    125.0 * (t_gyr * m0_earth / 15.0).powf(2.0 / 3.0)
}

/// Ring mass (M⊕) eq. 11 needs to make a super-Earth at `a_au` in `t_gyr`.
pub fn required_ring_mass_earth(a_au: f64, t_gyr: f64) -> f64 {
    15.0 * (a_au / 125.0).powf(1.5) / t_gyr
}

/// Minimum eccentricity for a gravitationally stable swarm (eq. A6 setup):
/// c_p Ω > π G Σ with c_p = e v_K gives e_s = π Σ a² / M⊙.
pub fn stability_eccentricity(a_au: f64, sigma: f64) -> f64 {
    let a = a_au * AU_CM;
    std::f64::consts::PI * sigma * a * a / solar_mass_g()
}
