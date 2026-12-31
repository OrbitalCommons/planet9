//! Headline numbers of Kenyon & Bromley (2015), arXiv:1501.05659, computed
//! from the paper's stated set-up and compared with the published values.
//!
//! Tolerances follow the precision the paper prints: a value quoted to three
//! significant figures gets 0.5% (one unit in the last place plus constant
//! differences); a value the paper calls "roughly" or "≈" gets the slack its
//! own rounding implies, stated at each assertion.

use p9_2015_super_earths::{
    accretion_limit_radius_km, debris_split, ejecting_radius_km, hill_mass_earth,
    isolation_hill_fraction, max_a_for_time_au, mmsn_sigma, planet_escape_velocity_kms,
    planet_mass_earth, ring_mass_earth, ring_sigma_for_mass, shatter_speed_cms,
    solar_escape_speed_kms, stability_eccentricity, strength_gravity_crossover_cm,
    t_super_earth_gyr, weakest_radius_cm,
};

fn assert_rel(ours: f64, published: f64, tol: f64, what: &str) {
    let rel = (ours / published - 1.0).abs();
    assert!(
        rel <= tol,
        "{what}: ours {ours} vs published {published} (rel {rel:.4} > {tol})"
    );
}

/// §4: Σ = 30 g cm⁻² (a/1 AU)^(−3/2) "implies Σ = 0.0215 g cm⁻² at a = 125 AU".
/// Three significant figures: 0.5%. Ours 0.02147.
#[test]
fn mmsn_sigma_at_125_au() {
    assert_rel(mmsn_sigma(125.0), 0.0215, 0.005, "Sigma(125 AU)");
}

/// §4: "In an annulus with δa = 0.2a, the total mass is M0 = 15.8 M⊕"
/// (Appendix: 15.79 M⊕). Ours 15.79 M⊕; 0.5%.
#[test]
fn ring_mass_at_125_au() {
    let m0 = ring_mass_earth(125.0, mmsn_sigma(125.0));
    assert_rel(m0, 15.8, 0.005, "M0");
}

/// §4: the same M0 at 250 AU has "Σ = 5.37 × 10⁻³ g cm⁻², roughly 70% of the
/// surface density of a minimum mass solar nebula extrapolated to 250 AU".
/// Σ to 0.5%; the 70% ("roughly") to 2% (ours 0.707 = 2^(−1/2)).
#[test]
fn sigma_at_250_au_and_mmsn_fraction() {
    let m0 = ring_mass_earth(125.0, mmsn_sigma(125.0));
    let sigma250 = ring_sigma_for_mass(250.0, m0);
    assert_rel(sigma250, 5.37e-3, 0.005, "Sigma(250 AU)");
    assert_rel(
        sigma250 / mmsn_sigma(250.0),
        0.70,
        0.02,
        "Sigma/MMSN at 250 AU",
    );
}

/// §3.3, eqs. 5–6 with m_max,d = 0.2 m_esc: "(m_esc, m_max,d) = (0.25, 0.05) m_c
/// when b = 1 and (0.23, 0.045) m_c when b = 9/8" at Q_c/Q*_D = 0.5, and
/// "(0.75, 0.15) m_c when b = 1 and (0.79, 0.16) m_c when b = 9/8" at 1.5.
/// The paper prints two significant figures, so each value is checked to half
/// a unit in its last printed place (absolute 0.005, or 0.0025 for 0.045).
#[test]
fn debris_split_examples() {
    let cases = [
        (0.5, 1.0, 0.25, 0.05, 0.005),
        (0.5, 9.0 / 8.0, 0.23, 0.045, 0.0025),
        (1.5, 1.0, 0.75, 0.15, 0.005),
        (1.5, 9.0 / 8.0, 0.79, 0.16, 0.005),
    ];
    for (x, b, esc_pub, max_pub, max_tol) in cases {
        let (esc, max_d) = debris_split(x, b);
        assert!((esc - esc_pub).abs() <= 0.005, "m_esc at {x}, b={b}: {esc}");
        assert!(
            (max_d - max_pub).abs() <= max_tol,
            "m_max,d at {x}, b={b}: {max_d}"
        );
    }
}

/// §4.1.2: "For our adopted parameters, particles with r ≈ 30 m have the
/// smallest Q*_D"; §3.3 calls the "weakest objects" r ≈ 10–100 m.
///
/// The 30 m is not the minimum of eq. 4. With the constants exactly as
/// printed (Q_b = 2 × 10⁵, β_b = −0.40, Q_g = 0.22, β_g = 1.30, ρ_p = 1.5):
///
/// | reading of eq. 4 | minimum of Q*_D | bulk term = gravity term |
/// |---|---|---|
/// | Q_b r^β_b + Q_g ρ_p r^β_g (as printed) | 12.6 m | 25.2 m |
/// | Q_b r^β_b + Q_g r^β_g (ρ_p dropped) | 16.0 m | 32.0 m |
///
/// No reading puts the minimum at 30 m; it is the radius where the strength
/// and gravity terms cross that is ≈ 30 m (25 m as printed, 32 m without
/// ρ_p). The constants and the ρ_p factor are confirmed by the paper's own
/// arithmetic in §5.1 (`shatter_speeds`), so "r ≈ 30 m have the smallest
/// Q*_D" is the strength–gravity transition quoted loosely as the minimum.
/// We assert the exact minimum (ratio 0.42 to the quoted 30 m), that it lies
/// in the paper's 10–100 m "weakest" range, and that the crossover as
/// printed is within 20% of 30 m.
#[test]
fn weakest_planetesimal_radius() {
    let r_m = weakest_radius_cm() / 100.0;
    assert_rel(r_m, 12.6, 0.01, "analytic Q*_D minimum");
    assert!((10.0..=100.0).contains(&r_m), "outside 10-100 m: {r_m}");
    let ratio = r_m / 30.0;
    assert!(
        (ratio - 0.42).abs() < 0.01,
        "ratio to published 30 m: {ratio}"
    );
    let with_rho = strength_gravity_crossover_cm(true) / 100.0;
    let without_rho = strength_gravity_crossover_cm(false) / 100.0;
    assert_rel(with_rho, 25.2, 0.01, "crossover as printed");
    assert_rel(without_rho, 32.0, 0.01, "crossover without rho_p");
    assert_rel(with_rho, 30.0, 0.2, "crossover vs published 30 m");
}

/// §5.1: "collisions with impact velocities v ≳ 400 cm s⁻¹ shatter 30 m
/// particles" and, with Q*_D a factor of ten smaller, "v ≳ 125 cm s⁻¹".
///
/// Reproduced from eqs. 3, 4 and 6 for equal 30 m bodies losing half their
/// mass: ours 390 and 123 cm s⁻¹ (2.5%, 1.2%; the paper rounds). Without the
/// ρ_p factor in eq. 4 the speeds would be 351 and 111 cm s⁻¹, so this
/// sentence fixes the reading of eq. 4 as printed.
#[test]
fn shatter_speeds() {
    assert_rel(shatter_speed_cms(3000.0, 1.0), 400.0, 0.03, "v_shatter");
    assert_rel(
        shatter_speed_cms(3000.0, 0.1),
        125.0,
        0.03,
        "v_shatter, Q*/10",
    );
}

/// §4.1.1 and Fig. 8: b = 1 calculations reach "r_max ≈ 7500–10000 km".
///
/// The printed eqs. 3–6 do not allow that. For a small impactor on a large
/// target with b = 1, m_esc/m₁ = (V² + v_esc²)/(4 Q*_D), which exceeds 1 at
/// any approach speed once v_esc² > 4 Q*_D, i.e. for r > 7120 km: every
/// impact removes more mass than it brings. Ours asserts that limit; the
/// coagulation runs with b = 1 stall below it (see `tests/coagulation.rs`).
#[test]
fn b1_accretion_limit() {
    assert_rel(
        accretion_limit_radius_km(),
        7120.0,
        0.01,
        "b = 1 accretion limit",
    );
}

/// Eq. 10: v_esc ≈ 9 (R_p / 10⁴ km) km s⁻¹ for ρ = 1.5 g cm⁻³. The paper rounds
/// to one significant figure; ours 9.16 km s⁻¹, so 5%.
#[test]
fn planet_escape_velocity_eq10() {
    assert_rel(
        planet_escape_velocity_kms(1.0e4),
        9.0,
        0.05,
        "v_esc(1e4 km)",
    );
}

/// §4.3.4: "At 125–250 AU, the escape velocity from the Solar System is
/// roughly 2.5–4 km s⁻¹ ... Thus, planets with R_p ≳ 5000 km can eject small
/// particles" (stirred to 60% of v_esc). Ours 2.66–3.77 km s⁻¹ lies inside the
/// quoted range; the ejecting radius is 4850 km at 250 AU and 6860 km at
/// 125 AU, so "≳ 5000 km" is the 250 AU end, checked to 5%.
#[test]
fn solar_escape_and_ejecting_radius() {
    let (v250, v125) = (solar_escape_speed_kms(250.0), solar_escape_speed_kms(125.0));
    assert!(v250 >= 2.5 && v125 <= 4.0, "escape speeds {v250}-{v125}");
    assert_rel(ejecting_radius_km(250.0), 5000.0, 0.05, "ejecting radius");
}

/// §4.3.4: "two (four) equal-mass oligarchs on roughly circular orbits are
/// isolated from one another when they have R_H ≈ 0.028a (0.014a). These
/// limits correspond to planets with masses of roughly 20 M⊕ (3 M⊕)."
///
/// R_H from eqs. 1–2 (e = 0): ours 0.0289a and 0.0144a, 3.5% above the printed
/// values (the paper truncates). Masses use the single-body Hill radius; ours
/// 24.0 and 3.0 M⊕. "Roughly 20" allows the 20% we see (with the printed
/// 0.028 the mass is 21.9 M⊕), and 3 M⊕ is reproduced to 5%.
#[test]
fn isolated_oligarchs() {
    let rh2 = isolation_hill_fraction(2);
    let rh4 = isolation_hill_fraction(4);
    assert_rel(rh2, 0.028, 0.04, "R_H for two oligarchs");
    assert_rel(rh4, 0.014, 0.04, "R_H for four oligarchs");
    assert_rel(hill_mass_earth(rh2), 20.0, 0.21, "mass for two oligarchs");
    assert_rel(hill_mass_earth(rh4), 3.0, 0.05, "mass for four oligarchs");
}

/// §4.1.1: "median maximum sizes r_max ≈ 9000–12000 km (m ≈ 0.75–1.8 M⊕)" and
/// "sizes exceeding 10⁴ km (m ≳ 1 M⊕)", ρ = 1.5 g cm⁻³. Ours 0.77, 1.82 and
/// 1.05 M⊕; the paper gives two significant figures, so 3%.
#[test]
fn radius_to_mass() {
    assert_rel(planet_mass_earth(9000.0), 0.75, 0.03, "m(9000 km)");
    assert_rel(planet_mass_earth(12000.0), 1.8, 0.03, "m(12000 km)");
    assert!(planet_mass_earth(1.0e4) >= 1.0);
}

/// §4.2: "planets at 250 AU take roughly 3 times longer to form than those at
/// 125 AU" (time ∝ orbital period); §5: "Doubling the initial semimajor axis
/// nearly triples the formation times". Eq. 11 gives 2^(3/2) = 2.83; "roughly
/// 3" is allowed 6%.
#[test]
fn formation_time_ratio_250_vs_125() {
    let ratio = t_super_earth_gyr(15.0, 250.0) / t_super_earth_gyr(15.0, 125.0);
    assert_rel(ratio, 3.0, 0.06, "t(250)/t(125)");
}

/// §5.4, eq. 11: "Requiring planet formation to conclude within 3–4 Gyr allows
/// super-Earths in annuli with M0 ≈ 15 M⊕ at a ≲ 300 AU." Ours 260–315 AU;
/// the 300 AU limit lies inside that interval.
#[test]
fn super_earth_semimajor_axis_limit() {
    let lo = max_a_for_time_au(15.0, 3.0);
    let hi = max_a_for_time_au(15.0, 4.0);
    assert!(lo <= 300.0 && 300.0 <= hi, "a_max range {lo}-{hi}");
}

/// Appendix, eq. A6: "For our initial surface density at 125–250 AU, the
/// minimum e for gravitational stability is e_s ≈ 10⁻⁴." Both rings give
/// e_s = 1.19 × 10⁻⁴ (equal because Σ a² is equal); the paper gives one
/// significant figure, so 25%.
#[test]
fn stability_eccentricity_a6() {
    let sigma125 = mmsn_sigma(125.0);
    let sigma250 = ring_sigma_for_mass(250.0, ring_mass_earth(125.0, sigma125));
    assert_rel(
        stability_eccentricity(125.0, sigma125),
        1.0e-4,
        0.25,
        "e_s 125",
    );
    assert_rel(
        stability_eccentricity(250.0, sigma250),
        1.0e-4,
        0.25,
        "e_s 250",
    );
}
