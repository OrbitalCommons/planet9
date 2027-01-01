//! Headline reproduction of Siraj, Chyba & Tremaine (2026), arXiv:2612.08196.
//!
//! Tolerances:
//! - Laplace-Lagrange frequencies: the paper prints two significant
//!   figures of the same classical theory, so 5%.
//! - "∼" order-of-magnitude statements of Secs. 2-3 (mass, Σ, stirred
//!   i_rms): a factor of 2. The stirred i_rms scales as (Σρ D³)^{1/4}
//!   (Eq. 3), so a factor of 2 in i_rms is a factor of 16 in mass.
//! - N-body χ²ν: the paper's own 2σ seed noise, a factor
//!   F_SIGMA² ≈ 2.4 (Sec. 6.6), widened by the reduced particle number.

use p9_2026_cold_classical::geometry::{ejection_ceiling, focusing_factor, match_time};
use p9_2026_cold_classical::nbody::{run_belt, BeltConfig, BeltRun, Planet, Scored};
use p9_2026_cold_classical::observed::{bin_index, observed_profile, BIN_CENTRES_AU};
use p9_2026_cold_classical::published::*;
use p9_2026_cold_classical::secular::{
    forced_inclination, giant_nodal_eigenfrequencies, particle_nodal_rates, ring_nodal_rate, s8,
    A_CC_AU,
};
use p9_2026_cold_classical::stirring::{
    hot_stirring_irms_deg, self_stirring_irms_deg, single_bin_irms_deg, size_bins,
    surface_density_cgs, total_mass_earth, ALBEDO_COLD,
};

fn within_factor(ours: f64, published: f64, factor: f64) -> bool {
    let r = ours / published;
    r <= factor && r >= 1.0 / factor
}

fn rel(ours: f64, published: f64) -> f64 {
    (ours / published - 1.0).abs()
}

// --- Sec. 5.2: Laplace-Lagrange ------------------------------------------

#[test]
fn belt_nodal_rate_b() {
    let (b, _) = particle_nodal_rates(A_CC_AU);
    eprintln!("B = {b:.3}″/yr (paper {B_ARCSEC_YR})");
    assert!(rel(b, B_ARCSEC_YR) < 0.05);
}

#[test]
fn neptune_share_b_n() {
    let (_, b_n) = particle_nodal_rates(A_CC_AU);
    eprintln!("B_n = {b_n:.3}″/yr (paper {B_N_ARCSEC_YR})");
    assert!(rel(b_n, B_N_ARCSEC_YR) < 0.05);
}

#[test]
fn neptune_eigenfrequency_s8() {
    let s = giant_nodal_eigenfrequencies();
    eprintln!(
        "s5..s8 sorted by size = {s:?}; s8 = {:.3} (paper {S8_ARCSEC_YR})",
        s[1]
    );
    assert!(s[0].abs() < 1e-6, "s5 should vanish");
    assert!(rel(s8(), S8_ARCSEC_YR) < 0.05);
}

#[test]
fn forced_inclination_without_disk() {
    let (b, b_n) = particle_nodal_rates(A_CC_AU);
    let i = forced_inclination(I_NEPTUNE_DEG, b_n, s8(), b);
    eprintln!("i_forced = {i:.3}° (paper {I_FORCED_DEG})");
    assert!(rel(i, I_FORCED_DEG) < 0.05);
}

#[test]
fn residual_disk_rate_at_belt() {
    // Assumed profile: 15 M⊕, Σ ∝ 1/a, 20-30 AU.
    let s = ring_nodal_rate(A_CC_AU, 20.0, 30.0, 15.0, -1.0, 400);
    eprintln!("s_disk(belt) = {s:.3}″/yr (paper ∼ {S_DISK_BELT_ARCSEC_YR})");
    assert!(within_factor(s, S_DISK_BELT_ARCSEC_YR, 1.5));
}

#[test]
fn forced_inclination_with_disk_bookkeeping() {
    // Bookkeeping: uses the paper's s_disk at Neptune (profile not given).
    let (b, b_n) = particle_nodal_rates(A_CC_AU);
    let s_belt = ring_nodal_rate(A_CC_AU, 20.0, 30.0, 15.0, -1.0, 400);
    let i = forced_inclination(
        I_NEPTUNE_DEG,
        b_n,
        s8() + S_DISK_NEPTUNE_ARCSEC_YR,
        b + s_belt,
    );
    eprintln!("i_forced with disk = {i:.3}° (paper ≈ {I_FORCED_DISK_DEG})");
    assert!(rel(i, I_FORCED_DISK_DEG) < 0.2);
}

// --- Secs. 2-3: size distribution and OSI02 stirring ----------------------

#[test]
fn cold_belt_mass_and_surface_density() {
    let m = total_mass_earth(&size_bins(5.0, 300.0, 14, ALBEDO_COLD, 1.0));
    let s = surface_density_cgs(m);
    eprintln!(
        "M_CC = {m:.2e} M⊕ (paper ∼ {M_CC_EARTH:.0e}, ratio {:.2}); Σ = {s:.2e} g/cm² (paper ∼ {SIGMA_CGS:.0e}, ratio {:.2})",
        m / M_CC_EARTH,
        s / SIGMA_CGS
    );
    assert!(within_factor(m, M_CC_EARTH, 2.0));
    assert!(within_factor(s, SIGMA_CGS, 2.0));
}

#[test]
fn self_stirring_falls_short() {
    let bins = size_bins(5.0, 300.0, 14, ALBEDO_COLD, 1.0);
    let i = self_stirring_irms_deg(&bins);
    eprintln!(
        "self-stirred i_rms = {i:.4}° (paper ∼ {I_SELF_DEG}, ratio {:.2})",
        i / I_SELF_DEG
    );
    assert!(within_factor(i, I_SELF_DEG, 2.0));
    assert!(i < 0.1 * 1.7, "more than an order of magnitude below 1.7°");
}

#[test]
fn self_stirring_single_bin() {
    let bins = size_bins(5.0, 300.0, 14, ALBEDO_COLD, 1.0);
    let i = single_bin_irms_deg(&bins);
    eprintln!(
        "single-bin i_rms = {i:.4}° (paper ∼ {I_SELF_SINGLE_BIN_DEG}, ratio {:.2})",
        i / I_SELF_SINGLE_BIN_DEG
    );
    assert!(within_factor(i, I_SELF_SINGLE_BIN_DEG, 2.0));
}

#[test]
fn hot_population_stirring() {
    let i = hot_stirring_irms_deg(true);
    eprintln!(
        "hot-stirred i_rms = {i:.4}° (paper ∼ {I_HOT_DEG}, ratio {:.2})",
        i / I_HOT_DEG
    );
    assert!(within_factor(i, I_HOT_DEG, 2.0));
}

#[test]
fn hot_population_stirring_without_dwarfs() {
    let i = hot_stirring_irms_deg(false);
    eprintln!(
        "hot-stirred i_rms, no dwarfs = {i:.5}° (paper ∼ {I_HOT_NO_DWARFS_DEG}, ratio {:.2})",
        i / I_HOT_NO_DWARFS_DEG
    );
    assert!(within_factor(i, I_HOT_NO_DWARFS_DEG, 2.0));
}

// --- Secs. 6.7-6.8: bookkeeping -----------------------------------------

#[test]
fn ejection_ceiling_bookkeeping() {
    let inner = ejection_ceiling(50.0, 42.5);
    let outer = ejection_ceiling(50.0, 46.5);
    eprintln!("ceiling {inner:.3} → {outer:.3} (paper {CEILING_INNER} → {CEILING_OUTER})");
    assert!((inner - CEILING_INNER).abs() < 1e-3 && (outer - CEILING_OUTER).abs() < 1e-3);
}

#[test]
fn match_time_bookkeeping() {
    let t = match_time(150.0, 50.0, 55.0, T_BEST_MYR);
    eprintln!("t_match(150 AU) = {t:.0} Myr (paper {T_MATCH_150_MYR})");
    assert!((t - T_MATCH_150_MYR).abs() < 2.0);
}

#[test]
fn focusing_bookkeeping() {
    let f55 = focusing_factor(3.0, 55.0, 50.0, 47.0);
    let f65 = focusing_factor(3.0, 65.0, 50.0, 47.0);
    eprintln!("focusing 55 AU {f55:.2}, 65 AU {f65:.2} (paper {FOCUSING_55}, ≈1)");
    assert!(rel(f55, FOCUSING_55) < 0.05);
    assert!(f65 < 1.1);
}

// --- Sec. 6: the best-fit planet stirs the belt ---------------------------

fn report(run: &BeltRun) {
    for s in run.scored() {
        let (ce, ci) = s.profile.chi2_parts();
        eprintln!(
            "  t = {:5.1} Myr  bound {:.2}  χ²e {ce:5.2} χ²i {ci:5.2}  σe {:?}  σi {:?}",
            s.t_myr,
            s.bound_fraction,
            s.profile.sigma_e.map(|x| (x * 1e3).round() / 1e3),
            s.profile.sigma_i_deg.map(|x| (x * 1e2).round() / 1e2)
        );
    }
}

/// Profile checks that do not depend on the particle number, on the
/// profile averaged over the qualifying snapshots in 40-60 Myr (the
/// paper's best fit is at 59 Myr, its q_p = 50 AU pocket at 50-70 Myr).
fn check_profile(run: &BeltRun) {
    let window: Vec<Scored> = run
        .scored()
        .into_iter()
        .filter(|s| (40.0..=60.0).contains(&s.t_myr))
        .collect();
    assert!(window.len() >= 3, "too few qualifying snapshots");
    let n = window.len() as f64;
    let mut se = [0.0; 5];
    let mut si = [0.0; 5];
    for s in &window {
        for k in 0..5 {
            se[k] += s.profile.sigma_e[k] / n;
            si[k] += s.profile.sigma_i_deg[k] / n;
        }
    }
    let rise = se[4] / se[0];
    let mean_e = se.iter().sum::<f64>() / 5.0;
    let mean_i = si.iter().sum::<f64>() / 5.0;
    let obs = observed_profile();
    let obs_e = obs.sigma_e.iter().sum::<f64>() / 5.0;
    let obs_i = obs.sigma_i_deg.iter().sum::<f64>() / 5.0;
    let last = window.last().expect("window");
    eprintln!(
        "40-60 Myr mean profile: σe {se:.3?} (mean {mean_e:.3}, data {obs_e:.3}); σi {si:.2?} (mean {mean_i:.2}°, data {obs_i:.2}°)"
    );
    eprintln!(
        "σe rise {rise:.2} (paper {SIGMA_E_RISE}, ratio {:.2}); bound at {} Myr {:.2} (paper > {BOUND_FRACTION_MIN})",
        rise / SIGMA_E_RISE,
        last.t_myr,
        last.bound_fraction
    );

    // Level: mean σe and σi within 35% of the data.
    assert!(rel(mean_e, obs_e) < 0.35, "mean σe {mean_e:.3}");
    assert!(rel(mean_i, obs_i) < 0.35, "mean σi {mean_i:.2}°");
    // σe rises outward, within 40% of the paper's factor 2.5 (ratio
    // printed above; a 2 × 160 random-draw run gave ≈ 1.8, the stratified
    // 2 × 30 default run 2.15).
    assert!(rel(rise, SIGMA_E_RISE) < 0.4, "σe rise {rise:.2}");
    // Most of the belt survives (paper: > 3/4 at the best-fit time).
    assert!(
        last.bound_fraction > 0.7,
        "bound {:.2}",
        last.bound_fraction
    );

    // Sec. 6.7: "the outer bin sits at its ceiling while the inner bin lies
    // well below its much higher one". The ceiling q_p/a − 1 acts on the
    // Rayleigh mode, not on every particle: a Rayleigh law with the
    // observed outer mode 0.083 puts 66% of its objects above 0.075, so
    // the per-particle fraction is printed, not asserted.
    let ceil_outer = ejection_ceiling(50.0, BIN_CENTRES_AU[4]);
    let ceil_inner = ejection_ceiling(50.0, BIN_CENTRES_AU[0]);
    eprintln!(
        "σe/ceiling: outer {:.2}, inner {:.2}",
        se[4] / ceil_outer,
        se[0] / ceil_inner
    );
    assert!(rel(se[4], ceil_outer) < 0.25, "outer σe {:.3}", se[4]);
    assert!(se[0] < 0.5 * ceil_inner, "inner σe {:.3}", se[0]);
    let outer: Vec<(f64, f64)> = run
        .snapshots
        .iter()
        .filter(|s| (40.0..=60.0).contains(&s.t_myr))
        .flat_map(|s| s.elements.iter())
        .filter(|(a, _, _)| bin_index(*a) == Some(4))
        .map(|&(a, e, _)| (a, e))
        .collect();
    let above = outer
        .iter()
        .filter(|&&(a, e)| e > ejection_ceiling(50.0, a))
        .count() as f64
        / outer.len() as f64;
    eprintln!(
        "46-47 AU particles above their own ceiling: {:.0}%",
        100.0 * above
    );
}

#[test]
fn best_fit_planet_reduced_scale() {
    // 2 × 30 particles to 60 Myr. χ²ν is printed but not asserted here:
    // its simulated-error term σ/√(2N) grows as the particle number falls,
    // so it is only comparable with the paper at the paper's scale.
    let run = run_belt(&BeltConfig::reduced(Planet::best_fit()));
    report(&run);
    if let Some(b) = run.best() {
        eprintln!(
            "reduced-scale best χ²ν = {:.2} at {} Myr (not comparable)",
            b.chi2_nu, b.t_myr
        );
    }
    check_profile(&run);
}

#[test]
#[ignore = "paper scale: 2 × 800 particles for 100 Myr, ≈ 47 min on 3 threads"]
fn best_fit_planet_paper_scale() {
    let run = run_belt(&BeltConfig::paper_scale(Planet::best_fit()));
    report(&run);
    // Best snapshot after the early oscillations (damped by ∼ 20 Myr,
    // Sec. 6.8).
    let best = run
        .scored()
        .into_iter()
        .filter(|s| s.t_myr >= 20.0)
        .min_by(|a, b| a.chi2_nu.total_cmp(&b.chi2_nu))
        .expect("a qualifying snapshot");
    eprintln!(
        "best χ²ν = {:.2} at t = {} Myr (paper {CHI2_BEST} at {T_BEST_MYR}, ratio {:.2})",
        best.chi2_nu,
        best.t_myr,
        best.chi2_nu / CHI2_BEST
    );
    // Within the paper's own 2σ seed noise, F_SIGMA² ≈ 2.4 (Sec. 6.6).
    assert!(within_factor(best.chi2_nu, CHI2_BEST, F_SIGMA * F_SIGMA));
    check_profile(&run);
}
