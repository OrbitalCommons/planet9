//! Headline numbers of Chen et al. (2022), arXiv:2209.13089, against the
//! model in this crate. Published values are quoted with their location in
//! the paper; see the crate doc for the full list and the misses.

use p9_2022_low_inclination::clones::{integrate_clones, sample_clones, DT_DAYS};
use p9_2022_low_inclination::orbit::{
    delta_varpi_deg, diameter_km, nominal_elements, perihelion_au, ALBEDO_HIGH, ALBEDO_LOW, H_TABLE,
};
use p9_2022_low_inclination::secular::{
    ecliptic_inclination_range, inclination_to_pole, invariable_pole, quadrupole_nodal_period_yr,
};
use p9_core::analysis::resonance::resonance_semi_major_axis;
use p9_core::constants::{A_NEPTUNE_AU, RAD2DEG};
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::types::P9Params;

/// Abstract / §1: q = 42.6 au from a = 354.23, e = 0.87973 (§2).
/// Tolerance 0.05 au: the published value is given to one decimal.
#[test]
fn perihelion_is_42_6_au() {
    let q = perihelion_au(&nominal_elements());
    assert!((q - 42.6).abs() < 0.05, "q = {q:.3} au");
}

/// §3: "the longitude of perihelion of 2016 SD106 (ϖ ∼ 22°)".
/// Ours Ω + ω = 22.53°. Tolerance 1°: published to the nearest degree with "∼".
#[test]
fn longitude_of_perihelion_is_22_deg() {
    let varpi = nominal_elements().longitude_of_perihelion() * RAD2DEG;
    assert!((varpi - 22.0).abs() < 1.0, "ϖ = {varpi:.2}°");
}

/// §3: ϖ "lies within the predicted cluster of Δϖ" for the Brown & Batygin
/// (2021) planet (a = 380 au, e = 0.21, i = 16°, ω = 150°, Ω = 100°,
/// 6.2 M⊕ — `P9Params::mcmc_2021`). The paper gives no number; we check the
/// object sits in the anti-aligned half (|Δϖ| > 90°). Ours: Δϖ = 132.5°.
#[test]
fn varpi_is_anti_aligned_with_hypothetical_planet() {
    let hp = P9Params::mcmc_2021();
    // The planet the paper used (§3).
    assert_eq!(
        (hp.a, hp.e, hp.mass_earth),
        (380.0, 0.21, 6.2),
        "mcmc_2021 no longer matches the paper's HP"
    );
    let dv = delta_varpi_deg(&nominal_elements(), &hp);
    assert!(dv.abs() > 90.0, "Δϖ = {dv:.1}°");
}

/// §2: "If ... p ≃ 0.51 ... the estimation of size is ∼ 80 km; ... ∼ 250 km
/// with general low albedo of p = 0.05". With Table 1's H = 6.8 we get 81.2
/// and 259.4 km (ratios 1.015 and 1.038). Tolerance 5%: the published sizes
/// are rounded ("∼") and the H used is not stated (H_r = 6.46 from §2 would
/// give 95 and 303 km, so the paper evidently used H = 6.8).
#[test]
fn diameters_are_80_and_250_km() {
    let d_hi = diameter_km(H_TABLE, ALBEDO_HIGH);
    let d_lo = diameter_km(H_TABLE, ALBEDO_LOW);
    assert!((d_hi / 80.0 - 1.0).abs() < 0.05, "D(p=0.51) = {d_hi:.1} km");
    assert!(
        (d_lo / 250.0 - 1.0).abs() < 0.05,
        "D(p=0.05) = {d_lo:.1} km"
    );
}

/// §4 (Kozai resonance in MMR): "The closest possible MMRs to 2016 SD106 are
/// 1:40 (∼ 351 au) and 1:41 (∼ 357 au)". Ours 351.70 and 357.54 au with
/// a_N = 30.07 au. Tolerance 1 au: published to the nearest au with "∼".
#[test]
fn nearest_neptune_resonances_bracket_the_orbit() {
    let a40 = resonance_semi_major_axis(40, 1, A_NEPTUNE_AU);
    let a41 = resonance_semi_major_axis(41, 1, A_NEPTUNE_AU);
    assert!((a40 - 351.0).abs() < 1.0, "1:40 at {a40:.2} au");
    assert!((a41 - 357.0).abs() < 1.0, "1:41 at {a41:.2} au");
    let a = nominal_elements().a;
    assert!(a40 < a && a < a41, "a = {a} not between the 1:40 and 1:41");
}

/// §3: inclination oscillates "between 4° and 7°". Our secular geometry:
/// free inclination to the giant planets' invariable plane is 5.59°, the
/// invariable plane is tilted 1.58° to the ecliptic, so the ecliptic i
/// sweeps 4.01°–7.17°. Tolerance 0.5°: published as whole degrees.
#[test]
fn inclination_swings_between_4_and_7_deg() {
    let bodies = giant_planets_j2000();
    let pole = invariable_pole(&bodies);
    let i_free = inclination_to_pole(&nominal_elements(), &pole);
    let (lo, hi) = ecliptic_inclination_range(i_free, pole.z.acos());
    let (lo, hi) = (lo * RAD2DEG, hi * RAD2DEG);
    assert!((lo - 4.0).abs() < 0.5, "i_min = {lo:.2}°");
    assert!((hi - 7.0).abs() < 0.5, "i_max = {hi:.2}°");
}

/// §3: "an oscillating period of ∼100 Myr". NOT reproduced by the
/// quadrupole ring model: it gives 498 Myr (ratio 5.0). The quadrupole is
/// a lower bound on the rate here because q/a_N ≈ 1.4 makes Neptune's
/// higher multipoles matter; the N-body runs (`nbody_*` below) give a
/// faster precession, but still slower than ~100 Myr. We assert what the
/// model gives (±5%, the J2000 planet a's vs mean a's).
#[test]
fn quadrupole_nodal_period_misses_100_myr() {
    let el = nominal_elements();
    let bodies = giant_planets_j2000();
    let pole = invariable_pole(&bodies);
    let p = quadrupole_nodal_period_yr(&el, &bodies, inclination_to_pole(&el, &pole)) / 1e6;
    assert!(
        (p / 498.0 - 1.0).abs() < 0.05,
        "quadrupole period = {p:.1} Myr"
    );
}

/// §3 / Fig. 2, reduced scale: "all clones survived", "∆q < 1 au". The
/// paper ran 1000 clones for 1 Gyr; here 4 clones for 1 Myr (about 15 s).
/// Over 1 Myr we also measure the nodal precession rate about the
/// invariable plane; a straight-line fit over 1 Myr gives ~300 Myr
/// (ratio ~3 to the published ~100 Myr). Asserted range 200–450 Myr covers
/// the fit noise of a 1 Myr baseline.
#[test]
fn nbody_reduced_clones_survive_with_small_dq() {
    let bodies = giant_planets_j2000();
    let clones = sample_clones(4, 2022, &bodies);
    let hist = integrate_clones(&clones, 1.0e6, DT_DAYS, 200);
    for (k, h) in hist.iter().enumerate() {
        assert!(h.survived, "clone {k} lost");
        assert!(h.max_dq() < 1.0, "clone {k}: Δq = {:.3} au", h.max_dq());
    }
    let p = hist[0].nodal_period_yr() / 1e6;
    assert!((200.0..450.0).contains(&p), "nodal period = {p:.0} Myr");
}

/// §3 at paper-like length for the best-fit orbit: 320 Myr (one full nodal
/// cycle) with the four giant planets, dt = 180 d. About 15 CPU-minutes,
/// hence `#[ignore]`. Measured: survives, max |Δq| = 0.18 au, ecliptic i
/// 4.33°–7.74° (published "between 4° and 7°": osculating values carry
/// short-period terms on top of the secular 4.0°–7.2°), nodal period
/// 262 Myr (published ∼100 Myr: NOT reproduced, ratio 2.6), a diffused
/// 354 → 305 au. Tolerances: i bounds within 1° (published whole degrees
/// plus the short-period terms); period ±10% of our measured 262 Myr.
#[test]
#[ignore = "320 Myr N-body run, ~15 CPU-minutes"]
fn nbody_full_cycle_inclination_and_period() {
    let bodies = giant_planets_j2000();
    let clones = sample_clones(1, 2022, &bodies);
    let h = &integrate_clones(&clones, 3.2e8, DT_DAYS, 200)[0];
    assert!(h.survived);
    assert!(h.max_dq() < 1.0, "Δq = {:.3} au", h.max_dq());
    let (lo, hi) = h.i_range();
    let (lo, hi) = (lo * RAD2DEG, hi * RAD2DEG);
    assert!((lo - 4.0).abs() < 1.0, "i_min = {lo:.2}°");
    assert!((hi - 7.0).abs() < 1.0, "i_max = {hi:.2}°");
    let p = h.nodal_period_yr() / 1e6;
    assert!((p / 262.0 - 1.0).abs() < 0.10, "nodal period = {p:.0} Myr");
}
