//! Headline numbers of Nesvorný et al. (2023), arXiv:2308.11059: ours vs
//! published, one test each.

use p9_2023_radial_distribution::cluster::{
    n_stars_for_chi_ratio, plummer_central_density_pc3, plummer_density_pc3,
    plummer_radius_for_chi_ratio, sun_orbit_radius_pc, CLUSTER_MASS_MSUN, N_STARS,
    PLUMMER_RADIUS_PC, RESIDENCE_TIME_MYR,
};
use p9_2023_radial_distribution::des::{des_a_in_box, des_detached_a};
use p9_2023_radial_distribution::encounter::{
    chi_for_even_odds, expected_encounters, p_close_encounter, CLOSE_ENCOUNTER_AU,
    MEAN_STELLAR_MASS_MSUN, NOMINAL_CHI_MYR_PC3,
};
use p9_2023_radial_distribution::populations::{
    count_d10, mass_mearth, rayleigh_mean, CC_SIGMA_I_DEG, CLUSTER2_OUTER,
    CLUSTER_WHOLE_FERNANDEZ_PCT, GALAXY_OUTER, GALAXY_WHOLE_OORT_PCT,
};
use p9_2023_radial_distribution::stars::{
    kroupa_mean_mass, mc_close_encounter_probability, RELEASE_RADIUS_PC,
};
use p9_core::constants::PC_AU;
use rand::rngs::StdRng;
use rand::SeedableRng;

fn rel(ours: f64, published: f64) -> f64 {
    (ours / published - 1.0).abs()
}

/// Sect. 5: 25% chance of an encounter with d < 200 au in 10 Myr at
/// chi = 10^4 Myr pc^-3. Ours is the Poisson expectation (0.242, ratio
/// 0.97). Tolerance 10%: the paper's value is one Monte Carlo of IMF masses
/// and Maxwellian speeds quoted to two figures.
#[test]
fn close_encounter_probability() {
    let p = p_close_encounter(CLOSE_ENCOUNTER_AU, NOMINAL_CHI_MYR_PC3);
    assert!(rel(p, 0.25) < 0.10, "P = {p:.4} vs 0.25");
}

/// Sect. 5: chi > 2.5 × 10^4 Myr pc^-3 for a >= 50% chance. Quoted to two
/// figures; tolerance 2%.
#[test]
fn chi_for_even_odds_of_close_encounter() {
    let chi = chi_for_even_odds(CLOSE_ENCOUNTER_AU);
    assert!(rel(chi, 2.5e4) < 0.02, "chi_50 = {chi:.4e} vs 2.5e4");
}

/// Sect. 5: at T = 10 Myr, >= 2500 stars (from N = 1000, eta ∝ N).
/// Tolerance 2% (two figures).
#[test]
fn star_count_for_even_odds() {
    let n = n_stars_for_chi_ratio(chi_for_even_odds(CLOSE_ENCOUNTER_AU) / NOMINAL_CHI_MYR_PC3);
    assert!(rel(n, 2500.0) < 0.02, "N = {n:.0} vs 2500");
}

/// Sect. 5: or r_P <= 0.14 pc. NOT reproduced: at fixed N, T and velocity
/// dispersion the density of a Plummer sphere goes as r_P^-3 everywhere
/// (centre, and at the Sun's sqrt(2/3) r_P), so raising chi by 2.5 needs
/// r_P = 0.35 / 2.5^(1/3) = 0.258 pc (ratio 1.84 to 0.14). The paper's value
/// is 0.35 pc / 2.5: N and r_P traded one for one, the way N and R enter the
/// only radius scaling the paper states (Eq. 1). We assert our value, the
/// ratio, and that the one-for-one trade gives the published number.
#[test]
fn plummer_radius_for_even_odds() {
    let ratio = chi_for_even_odds(CLOSE_ENCOUNTER_AU) / NOMINAL_CHI_MYR_PC3;
    let rp = plummer_radius_for_chi_ratio(ratio);
    assert!((rp - 0.258).abs() < 0.003, "r_P = {rp:.4}");
    let vs_published = rp / 0.14;
    assert!(
        (vs_published - 1.84).abs() < 0.03,
        "ratio = {vs_published:.3}"
    );
    // The published number does follow from a linear rescaling.
    assert!(rel(PLUMMER_RADIUS_PC / ratio, 0.14) < 0.02);
}

/// Sect. 2: central number density 1.7 × 10^4 pc^-3 for M = 1200 M_sun,
/// r_P = 0.35 pc, <M*> = 0.38 M_sun. Ours 1.76e4 (ratio 1.03); tolerance 5%
/// for the two-figure quote.
#[test]
fn plummer_central_density() {
    let n = plummer_central_density_pc3(CLUSTER_MASS_MSUN, PLUMMER_RADIUS_PC);
    assert!(rel(n, 1.7e4) < 0.05, "eta_c = {n:.4e} vs 1.7e4");
}

/// Sect. 4: <i> = sqrt(pi/2) sigma_i = 2.1 deg for sigma_i = 1.7 deg.
/// Tolerance 0.05 deg (rounding to one decimal).
#[test]
fn cold_classical_mean_inclination() {
    let i = rayleigh_mean(CC_SIGMA_I_DEG);
    assert!((i - 2.1).abs() < 0.05, "<i> = {i:.3}");
}

/// Sect. 3: ≃ 3% of 4–30 au bodies reach the Oort cloud without a cluster,
/// ≃ 7% reach the Fernández cloud with one. Tolerance 0.5 percentage points
/// (one-figure quotes).
#[test]
fn implantation_fractions() {
    let oort: f64 = GALAXY_WHOLE_OORT_PCT.iter().sum();
    assert!((oort - 3.0).abs() < 0.5, "Oort = {oort}%");
    for f in CLUSTER_WHOLE_FERNANDEZ_PCT {
        assert!((f - 7.0).abs() < 0.5, "Fernandez = {f}%");
    }
}

/// Sect. 3: Cluster2 Fernández cloud ≃ 1.3 M_earth and Oort cloud ≃ 1
/// M_earth from 20 M_earth at 20–30 au. Tolerances 0.05 and 0.1 M_earth
/// (the precision each is quoted to).
#[test]
fn cloud_masses() {
    let fc = mass_mearth(CLUSTER2_OUTER.fernandez_cloud_pct);
    let oc = mass_mearth(CLUSTER2_OUTER.oort_pct());
    assert!((fc - 1.3).abs() < 0.05, "FC = {fc}");
    assert!((oc - 1.0).abs() < 0.1, "OC = {oc}");
}

/// Sect. 3: (5 ± 2) × 10^8 Fernández and (4 ± 2) × 10^8 Oort D > 10 km
/// bodies, (2.4–4) × 10^7 inner SDOs. Central values within 0.5 × 10^8 for
/// the clouds (one-figure quotes) and 5% for the SDO range ends.
#[test]
fn d10_counts() {
    let fc = count_d10(CLUSTER2_OUTER.fernandez_cloud_pct);
    let oc = count_d10(CLUSTER2_OUTER.oort_pct());
    assert!((fc - 5.0e8).abs() < 0.5e8, "FC = {fc:.3e}");
    assert!((oc - 4.0e8).abs() < 0.5e8, "OC = {oc:.3e}");
    let lo = count_d10(GALAXY_OUTER.scattered_disk_pct);
    let hi = count_d10(CLUSTER2_OUTER.scattered_disk_pct);
    assert!(rel(lo, 2.4e7) < 0.05, "SDO low = {lo:.3e}");
    assert!(rel(hi, 4.0e7) < 0.05, "SDO high = {hi:.3e}");
}

/// Sect. 5, the paper's own method: "we randomly generate stellar encounters
/// and establish whether at least one encounter with d < 200 au happens in
/// 10 Myr. This gives the probability of 25%". Ours, from the Sect. 2 recipe
/// with Kroupa (2001) masses: 0.24 (ratio 0.96). Tolerance 10%.
#[test]
fn close_encounter_probability_monte_carlo() {
    let mut rng = StdRng::seed_from_u64(2023);
    let p =
        mc_close_encounter_probability(&mut rng, CLOSE_ENCOUNTER_AU, NOMINAL_CHI_MYR_PC3, 40_000);
    assert!(rel(p, 0.25) < 0.10, "P = {p:.4} vs 0.25");
}

/// Sect. 2: mean stellar mass 0.38 M_sun (Kroupa 2001). The three-segment
/// IMF over 0.01–50 M_sun gives 0.361 (ratio 0.95); tolerance 6%.
#[test]
fn imf_mean_mass() {
    let m = kroupa_mean_mass();
    assert!(rel(m, MEAN_STELLAR_MASS_MSUN) < 0.06, "<M*> = {m:.4}");
}

/// Which density the paper's numbers use. Sect. 2 quotes an average
/// eta = 100 pc^-3 and T = 10 Myr (chi = 10^3), Sect. 5 a nominal
/// chi = 10^4 Myr pc^-3.
///
/// - The 25% of Sect. 5 needs chi = 10^4: at chi = 10^3 the chance is 2.7%.
/// - So does Fig. 3, which shows several hundred passages inside 0.1 pc in
///   10 Myr: the recipe gives 746 at chi = 10^4 and 75 at chi = 10^3.
/// - chi = 10^4 is eta = 10^3 pc^-3. The Plummer density at the Sun's orbit
///   (sqrt(2/3) r_P) is 1.55 × 10^3 pc^-3 for the N = 1000 stars of the
///   simulations and 4.9 × 10^3 pc^-3 for N = M/<M*> = 3158; those would give
///   35% and 74%. Neither is what the paper quotes, so "chi = 10^4" is a
///   round number, not the Plummer value.
#[test]
fn chi_used_downstream() {
    let p_low = p_close_encounter(CLOSE_ENCOUNTER_AU, 100.0 * RESIDENCE_TIME_MYR);
    assert!((p_low - 0.027).abs() < 0.002, "P(chi = 1e3) = {p_low:.4}");
    let r_release_au = RELEASE_RADIUS_PC * PC_AU;
    let n_hi = expected_encounters(r_release_au, NOMINAL_CHI_MYR_PC3);
    let n_lo = expected_encounters(r_release_au, 1.0e3);
    assert!((n_hi - 746.0).abs() < 5.0, "N(< 0.1 pc) = {n_hi:.1}");
    assert!((n_lo - 74.6).abs() < 0.5, "N(< 0.1 pc) = {n_lo:.1}");
    let eta_sim = plummer_density_pc3(N_STARS, PLUMMER_RADIUS_PC, sun_orbit_radius_pc());
    let eta_mass = plummer_density_pc3(
        CLUSTER_MASS_MSUN / MEAN_STELLAR_MASS_MSUN,
        PLUMMER_RADIUS_PC,
        sun_orbit_radius_pc(),
    );
    assert!(rel(eta_sim, 1.55e3) < 0.01, "eta = {eta_sim:.4e}");
    assert!(rel(eta_mass, 4.90e3) < 0.01, "eta = {eta_mass:.4e}");
    let p_sim = p_close_encounter(CLOSE_ENCOUNTER_AU, eta_sim * RESIDENCE_TIME_MYR);
    let p_mass = p_close_encounter(CLOSE_ENCOUNTER_AU, eta_mass * RESIDENCE_TIME_MYR);
    assert!((p_sim - 0.35).abs() < 0.01, "P = {p_sim:.3}");
    assert!((p_mass - 0.74).abs() < 0.01, "P = {p_mass:.3}");
}

/// Figs. 8–10: DES detected 92 detached SDOs with 60 < a < 200 au and
/// 35 < q < 50 au, 99 with 60 < a < 500 au, and 31 scattering SDOs. The
/// public catalogue cut the same way gives 92, 100 and 34 (25 < q < 35 au);
/// the first is exact, the others are asserted as found (the public file is
/// the 2023 re-release with refitted orbits).
#[test]
fn des_sample_counts() {
    assert_eq!(des_detached_a(200.0).len(), 92);
    assert_eq!(des_detached_a(500.0).len(), 100);
    assert_eq!(des_a_in_box(60.0, 500.0, 25.0, 35.0).len(), 34);
}
