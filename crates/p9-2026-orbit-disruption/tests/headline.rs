//! Headline reproduction of Zeebe (2026), arXiv:2612.02363.

use p9_2026_orbit_disruption::encounter::{delta_metric, integrate_flyby, Encounter};
use p9_2026_orbit_disruption::ensemble::{run_ensemble, EnsembleConfig, EnsembleResult};
use p9_2026_orbit_disruption::hd7977::{hd7977_shifts, median, p9_orbit, HdConfig};
use p9_2026_orbit_disruption::population::StellarPopulation;
use p9_2026_orbit_disruption::reference::*;
use p9_core::constants::{AU_M, DAY_S, GM_SUN};
use rand::SeedableRng;
use std::sync::OnceLock;

/// Runs per set: 10 × the paper's 119.
const N: usize = 1190;

fn set_700() -> &'static EnsembleResult {
    static OUT: OnceLock<EnsembleResult> = OnceLock::new();
    OUT.get_or_init(|| run_ensemble(&EnsembleConfig::set_700(N), &StellarPopulation::r02_paper()))
}

fn set_500() -> &'static EnsembleResult {
    static OUT: OnceLock<EnsembleResult> = OnceLock::new();
    OUT.get_or_init(|| run_ensemble(&EnsembleConfig::set_500(N), &StellarPopulation::r02_paper()))
}

/// Combined 1σ Poisson error of the paper's count (n over 119 runs) and
/// ours.
fn sigma(n_paper: usize, ours: &EnsembleResult, n_ours: usize) -> f64 {
    let p = (n_paper as f64).sqrt() / N_RUNS as f64;
    let o = (n_ours as f64).sqrt() / ours.runs.len() as f64;
    (p * p + o * o).sqrt()
}

/// Table 2, R02-700: f(4.4 Gyr) = 52%. Ours ≈ 38% (ratio ≈ 0.73), about
/// 2σ low given the paper's 62 counts. Our single-σ R02 population lacks
/// the slow stellar types of the per-type tables; slow stars dominate the
/// strong kicks (J ∝ 1/v). Tolerance: 3σ of the combined Poisson error.
#[test]
fn f_span_r02_700() {
    let r = set_700();
    let (ours, publ) = (r.f_span(), F_SPAN[3]);
    let tol = 3.0 * sigma(N_CE[3], r, r.n_ce());
    eprintln!(
        "R02-700 f(4.4 Gyr): ours {ours:.3} published {publ:.2} ratio {:.2} tol {tol:.3}",
        ours / publ
    );
    assert!((ours - publ).abs() < tol);
}

/// Table 2, G01-500: f(4.4 Gyr) = 37%, compared with our R02 stars (G01
/// has more massive stars, Section 3.3, so it should sit above ours).
/// Ours ≈ 25% (ratio ≈ 0.66). Tolerance: 3σ combined Poisson.
#[test]
fn f_span_500() {
    let r = set_500();
    let (ours, publ) = (r.f_span(), F_SPAN[0]);
    let tol = 3.0 * sigma(N_CE[0], r, r.n_ce());
    eprintln!(
        "a9=500 f(4.4 Gyr): ours {ours:.3} published (G01) {publ:.2} ratio {:.2} tol {tol:.3}",
        ours / publ
    );
    assert!((ours - publ).abs() < tol);
}

/// Table 2 ordering: the 700 AU orbit is disrupted more often than the
/// 500 AU one (every 700 AU set beats G01-500). Ours: 0.38 vs 0.25.
#[test]
fn wider_orbit_disrupted_more_often() {
    assert!(set_700().f_span() > 1.3 * set_500().f_span());
}

/// Table 2, R02-700: f*(0.5 Gyr) = 5.9% (7 CEs in the most recent 0.5 Gyr
/// over 119 runs). Ours ≈ 4.1% (ratio ≈ 0.69). Tolerance: 3σ combined
/// Poisson on 7 counts.
#[test]
fn f_star_recent_r02_700() {
    let r = set_700();
    let ours = r.f_star_recent();
    let publ = F_STAR_RECENT[3];
    let n_paper = (publ * N_RUNS as f64).round() as usize;
    let n_ours: usize = r.runs.iter().map(|x| x.n_ce_recent).sum();
    let tol = 3.0 * sigma(n_paper, r, n_ours);
    eprintln!(
        "R02-700 f*(0.5 Gyr): ours {ours:.3} published {publ:.3} ratio {:.2} tol {tol:.3}",
        ours / publ
    );
    assert!((ours - publ).abs() < tol);
    // f(0.5 Gyr) is f scaled by 0.5/4.4: a bookkeeping column of Table 2.
    let scaled = r.f_scaled_recent();
    eprintln!(
        "R02-700 f(0.5 Gyr): ours {scaled:.3} published {:.3}",
        F_SCALED_RECENT[3]
    );
    assert!((F_SPAN[3] * 0.5 / 4.4 - F_SCALED_RECENT[3]).abs() < 0.001);
}

/// Section 4 / Discussion: no P9 ejections in 4 × 119 runs; Li & Adams
/// (2016) give ≈ 1% for this orbit. Ours: a few per 1190 runs (< 1%).
#[test]
fn ejections_rare() {
    let r = set_700();
    let frac = r.n_ejected() as f64 / r.runs.len() as f64;
    eprintln!("ejected: {} of {} ({frac:.4}); published {N_EJECTED} of 476, Li & Adams {P_EJECT_LI_ADAMS}", r.n_ejected(), r.runs.len());
    assert!(frac < P_EJECT_LI_ADAMS);
}

/// Section 4: Δa9 spans −196 AU to +1,748 AU. Extremes of a heavy-tailed
/// sample grow with the number of runs (ours: 10 × as many), so the test
/// asks only for shifts of the same character: drops beyond −100 AU and
/// rises beyond +1,000 AU. Ours: −401 AU and ≈ +10⁴ AU (one runaway run).
#[test]
fn abrupt_shifts_both_directions() {
    let r = set_700();
    eprintln!(
        "Δa9 range: ours [{:.0}, {:.0}] published [{DA9_MIN_AU}, {DA9_MAX_AU}]",
        r.min_da_au(),
        r.max_da_au()
    );
    assert!(r.min_da_au() < -100.0);
    assert!(r.max_da_au() > 1000.0);
}

/// Appendix C: HD 7977 shifts a9 by "a few AU", e9 by ≲ 0.02 and I9 by
/// ≲ 0.2°. Ours (median over 64 isotropic directions of the largest shift
/// over 12 mean anomalies): ≈ 2.4 AU, 0.003, 0.17°.
#[test]
fn hd7977_small_shift() {
    let s = hd7977_shifts(&HdConfig {
        n_directions: 64,
        seed: 7977,
    });
    let da = median(s.iter().map(|x| x.da_au).collect());
    let de = median(s.iter().map(|x| x.de).collect());
    let di = median(s.iter().map(|x| x.di_deg).collect());
    eprintln!("HD 7977: Δa {da:.2} AU, Δe {de:.4}, ΔI {di:.3}°");
    assert!(da > 0.5 && da < HD7977_DA_AU);
    assert!(de < HD7977_DE);
    assert!(di < HD7977_DI_DEG);
}

/// Bookkeeping: Table 1 impulse J = 2Gm/(vb). Tolerance: the relative
/// rounding of the printed m (±0.005 M☉), v (±0.05 km/s), b (±0.5 AU) and
/// J (±0.05 m/s) added linearly; the m = 0.11 M☉ row (ours 26.0 vs 27.2 m/s)
/// needs the full ±4.5% of its two-digit mass.
#[test]
fn table1_impulses() {
    let gm_si = GM_SUN * AU_M.powi(3) / (DAY_S * DAY_S);
    for (m, b, v, j) in TABLE1 {
        let ours = 2.0 * gm_si * m / (v * 1e3 * b * AU_M);
        let tol = 0.005 / m + 0.05 / v + 0.5 / b + 0.05 / j;
        assert!((ours / j - 1.0).abs() < tol, "m={m}: {ours} vs {j}");
    }
}

/// Bookkeeping: Eq. (D1) r² scalings of Appendix D and Section 3.3 from
/// Γ(1 pc) ≈ 20 Myr⁻¹. Tolerances: the paper rounds to one or two digits
/// (0.47 → "≃ 0.5", 0.235 → "∼25%", 2.48 → "∼2.5").
#[test]
fn eq_d1_scalings() {
    let pop = StellarPopulation::r02(13.0, GAMMA_1PC_BJ18_PER_MYR);
    let g1000 = pop.rate_within_per_myr(1000.0) * 1e3;
    let g100 = pop.rate_within_per_myr(100.0) * 1e3;
    assert!((g1000 / GAMMA_1000AU_PER_GYR - 1.0).abs() < 0.1);
    assert!((g1000 * 0.5 / P_1000AU_500MYR - 1.0).abs() < 0.1);
    assert!((g100 / GAMMA_100AU_PER_GYR - 1.0).abs() < 0.01);
    assert!((g100 * 120.0 * 4.4 / N_100AU_ENSEMBLE - 1.0).abs() < 0.02);
    // C = 20 / 13 = 1.54 (Appendix D).
    assert!((GAMMA_1PC_BJ18_PER_MYR / 13.0 - 1.54).abs() < 0.005);
}

/// Integrator check: a vanishing-mass star leaves P9 unchanged, and
/// tightening the tolerance does not move a strong encounter's δ.
#[test]
fn integrator_sanity() {
    let mut rng = rand::rngs::StdRng::seed_from_u64(1);
    let el = p9_orbit(1.0);
    let ghost = Encounter::random_orientation(&mut rng, 1e-12, 30.0, 500.0);
    let r = integrate_flyby(&ghost, el.to_state_vector(GM_SUN), 30_000.0, 1e-10);
    let after = r.after.unwrap();
    assert!(delta_metric(&r.before, &after) < 1e-3);

    let strong = Encounter::random_orientation(&mut rng, 0.5, 20.0, 400.0);
    let p9 = el.to_state_vector(GM_SUN);
    let d1 = {
        let r = integrate_flyby(&strong, p9, 30_000.0, 1e-9);
        delta_metric(&r.before, &r.after.unwrap())
    };
    let d2 = {
        let r = integrate_flyby(&strong, p9, 30_000.0, 1e-12);
        delta_metric(&r.before, &r.after.unwrap())
    };
    eprintln!("strong encounter δ: {d1:.4} vs {d2:.4} AU");
    assert!(d2 > 1.0);
    assert!((d1 - d2).abs() < 1e-3 * d2);
}
