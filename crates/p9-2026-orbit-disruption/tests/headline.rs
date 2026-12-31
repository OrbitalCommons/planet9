//! Headline reproduction of Zeebe (2026), arXiv:2612.02363.
//!
//! The default suite runs the four Table 2 sets at the paper's 120 flyby
//! sequences each, integrating every star with b < 2,500 AU. The `#[ignore]`
//! tests are the paper-scale run (every star with b < 10⁴ AU), a
//! ten-times-larger sample that removes our own counting noise, the same
//! sample with every star at its type's mass, and a 100 Myr direct
//! integration of the planets and P9.

use nalgebra::Vector3;
use p9_2026_orbit_disruption::encounter::{delta_metric, integrate_flyby, Encounter};
use p9_2026_orbit_disruption::ensemble::{
    run_ensemble, start_distance_au, EnsembleConfig, EnsembleResult,
};
use p9_2026_orbit_disruption::hd7977::{
    gaia_geometry, hd7977_shifts_rotated, largest_shift, HD7977_B_AU,
};
use p9_2026_orbit_disruption::population::{
    r02_per_log_mass, StellarPopulation, G01_TABLE8, R02_FIG_E9, RHO_MS_MSUN_PC3, RHO_WD_MSUN_PC3,
    ZH25_FIG2_G01_BIN, ZH25_FIG2_G01_MASS, ZH25_FIG2_H87_BIN, ZH25_FIG2_H87_MASS,
};
use p9_2026_orbit_disruption::reference::*;
use p9_2026_orbit_disruption::system::{
    integrate_quiet, integrate_window, invariable_frame, outer_solar_system, p9_elements,
    secular_rates, DT_DAYS, P9_SET_700,
};
use p9_2026_orbit_disruption::table1::{scan_row, RowScan};
use p9_core::constants::{GM_SUN, KMS_TO_AUDAY, PC_AU, RAD2DEG, TWO_PI, YEAR_DAYS};
use p9_core::types::{cartesian_to_elements, MassiveBody, StateVector};
use rand::SeedableRng;
use std::f64::consts::PI;
use std::sync::OnceLock;
use std::time::Instant;

/// Flyby sequences per set, as in the paper (Section 2).
const N_PAPER: usize = 120;
/// Impact-parameter cut of the default suite (AU).
const B_DEFAULT_AU: f64 = 2_500.0;

const LABELS: [&str; 4] = ["G01-500", "G01-700", "H87-700", "R02-700"];

fn run_sets(n: usize, b_max_au: f64, type_masses: bool) -> [EnsembleResult; 4] {
    let rule = |pop: StellarPopulation| {
        if type_masses {
            pop.with_type_masses()
        } else {
            pop
        }
    };
    let (g01, h87, r02) = (
        rule(StellarPopulation::g01()),
        rule(StellarPopulation::h87()),
        rule(StellarPopulation::r02()),
    );
    // A seed per set: with a shared one the four sets would draw the same
    // sequence of geometries and their counts would not be independent.
    let seeded = |k: u64, cfg: EnsembleConfig| EnsembleConfig {
        seed: cfg.seed + 1_000_003 * k,
        ..cfg
    };
    [
        run_ensemble(&seeded(0, EnsembleConfig::set_500(n, b_max_au)), &g01),
        run_ensemble(&seeded(1, EnsembleConfig::set_700(n, b_max_au)), &g01),
        run_ensemble(&seeded(2, EnsembleConfig::set_700(n, b_max_au)), &h87),
        run_ensemble(&seeded(3, EnsembleConfig::set_700(n, b_max_au)), &r02),
    ]
}

fn default_sets() -> &'static [EnsembleResult; 4] {
    static OUT: OnceLock<[EnsembleResult; 4]> = OnceLock::new();
    OUT.get_or_init(|| run_sets(N_PAPER, B_DEFAULT_AU, false))
}

/// 1σ Poisson error of a difference of two fractions n/N.
fn sigma(n_paper: usize, n_ours: usize, runs_ours: usize) -> f64 {
    let p = (n_paper as f64).sqrt() / N_RUNS as f64;
    let o = (n_ours as f64).sqrt() / runs_ours as f64;
    (p * p + o * o).sqrt()
}

fn print_sets(title: &str, sets: &[EnsembleResult; 4]) {
    eprintln!("{title}");
    for (k, r) in sets.iter().enumerate() {
        eprintln!(
            "  {}: n_CE {} / N {} (paper {} / {N_RUNS}; {} with heliocentric elements; {} at b > 2,500 AU) | f {:.3} vs {:.2} (ratio {:.2}) | f(0.5) {:.3} vs {:.3} | f* {:.3} vs {:.3} | discarded {} | ejected {} | q<40 AU {} | widest CE b {:.0} AU | da9 [{:.0}, {:.0}]",
            LABELS[k],
            r.n_ce(),
            r.n_kept(),
            N_CE[k],
            r.n_ce_heliocentric(),
            r.close_encounters().filter(|c| c.b_au > 2_500.0).count(),
            r.f_span(),
            F_SPAN[k],
            r.f_span() / F_SPAN[k],
            r.f_scaled_recent(),
            F_SCALED_RECENT[k],
            r.f_star_recent(),
            F_STAR_RECENT[k],
            r.n_discarded(),
            r.n_ejected(),
            r.n_planet_crossing(),
            r.max_b_ce_au(),
            r.min_da_au(),
            r.max_da_au()
        );
    }
}

// ---------------------------------------------------------------------------
// Stellar populations
// ---------------------------------------------------------------------------

/// Transcription check of García-Sánchez et al. (2001) Table 8: the number
/// densities sum to the printed 68.33 × 10⁻³ pc⁻³, and their Eq. (31),
/// f = π D² √(v⊙² + v*²) n*, returns each printed frequency (to 1% plus
/// 0.008 Myr⁻¹, the table's rounding; the A0 row prints 0.03 where the
/// formula gives 0.023) and the printed total of 10.525 Myr⁻¹ to 1%.
#[test]
fn g01_table8_is_self_consistent() {
    let pc_myr = KMS_TO_AUDAY * 365.25e6 / PC_AU;
    let (mut n_tot, mut f_tot) = (0.0, 0.0);
    for (name, v_star, v_sun, n3, f, _) in G01_TABLE8 {
        let ours = PI * v_sun.hypot(v_star) * pc_myr * n3 * 1e-3;
        eprintln!("G01 {name}: f = {ours:.4} Myr^-1 (printed {f})");
        assert!((ours - f).abs() < 0.008 + 0.01 * f, "{name}: {ours} vs {f}");
        n_tot += n3;
        f_tot += ours;
    }
    assert!((n_tot - 68.33).abs() < 0.005);
    assert!((f_tot / 10.525 - 1.0).abs() < 0.01, "{f_tot}");
}

/// Fig. E.9: both mass functions carry 0.036 M☉ pc⁻³ in main-sequence stars
/// (Section 3.3, Appendix E), white dwarfs 0.005 M☉ pc⁻³, and the R02 points
/// follow Eq. (E2) (α = 1.3, 2.8, 4.8 with breaks at 0.7 and 1.1 M☉) on the
/// equal-log-width bins up to 2.8 M☉. Tolerances: 1% on the densities, 2% on
/// the shape (the masses are read from the figure to four digits and enter
/// as m^-3.8).
#[test]
fn fig_e9_mass_functions() {
    for pop in [StellarPopulation::h87(), StellarPopulation::r02()] {
        let rho = pop.mass_density_of("MS");
        eprintln!(
            "{} main-sequence mass density: {rho:.5} Msun/pc^3",
            pop.label
        );
        assert!((rho / RHO_MS_MSUN_PC3 - 1.0).abs() < 0.01);
        assert!((pop.mass_density_of("WD") / RHO_WD_MSUN_PC3 - 1.0).abs() < 1e-12);
    }
    let ratio: Vec<f64> = R02_FIG_E9[..18]
        .iter()
        .map(|&(m, n)| n / r02_per_log_mass(m))
        .collect();
    let mean = ratio.iter().sum::<f64>() / ratio.len() as f64;
    let worst = ratio
        .iter()
        .map(|r| (r / mean - 1.0).abs())
        .fold(0.0, f64::max);
    eprintln!("R02 points vs Eq. (E2): worst deviation {worst:.4}");
    assert!(worst < 0.02);
    // H87 stops at 0.11 Msun, G01 at 0.21, R02 reaches below 0.08 (Section 3.3).
    assert!((StellarPopulation::h87().types[0].mass_solar - 0.11).abs() < 0.005);
    assert!(StellarPopulation::r02().types[0].mass_solar < 0.08);
    let g01_min = StellarPopulation::g01()
        .types
        .iter()
        .map(|t| t.mass_solar)
        .fold(f64::INFINITY, f64::min);
    assert_eq!(g01_min, 0.21);
}

/// Section 3.3 / Zeebe & Hernandez (2025) Eq. (5): the H87 table gives a
/// standard-model rate of 13.15 Myr⁻¹ within 1 pc. Ours, with the Fig. E.9
/// densities and the dispersions borrowed from the G01 type of nearest mass:
/// 13.08 Myr⁻¹. Tolerance 1%: this is the check that the borrowed
/// dispersions stand in for the unpublished H87 ones.
#[test]
fn h87_standard_rate() {
    let ours = StellarPopulation::h87().standard_rate_1pc_per_myr();
    eprintln!("H87 Eq. (5) rate: ours {ours:.2} published {GAMMA_1PC_H87_STANDARD_PER_MYR}");
    assert!((ours / GAMMA_1PC_H87_STANDARD_PER_MYR - 1.0).abs() < 0.01);
}

/// Expected counts of 1,800 sampled stars in the Zeebe & Hernandez (2025)
/// Fig. 2 mass bins `first..=last`, from 3.6 million draws.
fn expected_counts(pop: &StellarPopulation, bin: (f64, f64), n_bins: usize) -> Vec<f64> {
    let mut rng = rand::rngs::StdRng::seed_from_u64(2506_10158);
    let n_draws = 3_600_000;
    let mut counts = vec![0.0; n_bins];
    for _ in 0..n_draws {
        let m = pop.sample(&mut rng).mass_solar;
        let k = ((m - bin.0) / bin.1).floor();
        if k >= 0.0 && (k as usize) < n_bins {
            counts[k as usize] += 1800.0 / n_draws as f64;
        }
    }
    counts
}

/// The mass rule against the published sample (Zeebe & Hernandez 2025,
/// Fig. 2, 1,800 stars per option).
///
/// G01, bars from 0.20 to 0.82 M☉ (1,465 of the 1,800 stars): spreading
/// each type's mass up to the next type's gives every bar within 2σ of the
/// published count; at fixed type masses the first bar would hold 1,090
/// stars against the published 378.
///
/// Known misses, asserted as they are: the 0.82–0.93 M☉ bar (white dwarfs,
/// 0.9 M☉) holds 228 stars against our 159, and the H87 white-dwarf bar
/// holds 126 against our 228: the white-dwarf weights of the paper's tables
/// are not those assumed here (G01 Table 8 as printed; 0.005 M☉ pc⁻³ with
/// the G01 white-dwarf dispersion for H87).
#[test]
fn mass_rule_matches_published_sample() {
    let observed = |hist: &[(usize, usize)], k: usize| {
        hist.iter()
            .find(|&&(i, _)| i == k)
            .map_or(0.0, |&(_, c)| c as f64)
    };
    let g01 = expected_counts(&StellarPopulation::g01(), ZH25_FIG2_G01_BIN, 8);
    let g01_type = expected_counts(
        &StellarPopulation::g01().with_type_masses(),
        ZH25_FIG2_G01_BIN,
        8,
    );
    for k in 0..8 {
        let obs = observed(&ZH25_FIG2_G01_MASS, k);
        eprintln!(
            "G01 bar {k}: published {obs:.0}, spread rule {:.0} ({:+.1} sigma), type masses {:.0}",
            g01[k],
            (obs - g01[k]) / g01[k].sqrt(),
            g01_type[k]
        );
    }
    for (k, &ours) in g01.iter().enumerate().take(6) {
        let obs = observed(&ZH25_FIG2_G01_MASS, k);
        assert!((obs - ours).abs() < 2.0 * ours.sqrt(), "bar {k}");
    }
    assert!(g01_type[0] > 1000.0 && observed(&ZH25_FIG2_G01_MASS, 0) < 400.0);
    // White-dwarf bar: published 228, ours about 160.
    assert!((g01[6] - 160.0).abs() < 8.0, "{}", g01[6]);

    let h87 = expected_counts(&StellarPopulation::h87(), ZH25_FIG2_H87_BIN, 13);
    let mut low = (0.0, 0.0);
    for (k, &ours) in h87.iter().enumerate() {
        let obs = observed(&ZH25_FIG2_H87_MASS, k);
        eprintln!(
            "H87 bar {k}: published {obs:.0}, spread rule {ours:.0} ({:+.1} sigma)",
            (obs - ours) / ours.sqrt()
        );
        if k < 12 {
            low = (low.0 + obs, low.1 + ours);
            assert!((obs - ours).abs() < 3.0 * ours.sqrt(), "bar {k}");
        }
    }
    // Below the white-dwarf bar the published sample has 1,420 stars; ours
    // has fewer because its white-dwarf share is larger.
    eprintln!(
        "H87 below 0.63 Msun: published {:.0}, ours {:.0}",
        low.0, low.1
    );
    assert!(low.1 / low.0 > 0.90 && low.1 / low.0 < 0.96);
    assert!((h87[12] - 228.0).abs() < 10.0, "{}", h87[12]);
}

/// The speed sampler against the published sample (Zeebe & Hernandez 2025,
/// Fig. 2, speed histograms of 1,800 stars): mean 51.2 km/s (H87) and
/// 50.9 km/s (G01), standard deviation 20.6 and 20.7 km/s. Ours: 51.0 and
/// 21.2 km/s for G01, 52.2 and 22.3 km/s for H87. Tolerance on the mean
/// 1.5 km/s, three standard errors of the published sample mean; on the
/// standard deviation 1.5 km/s for G01 and 2 km/s for H87, whose spread is
/// too wide here because the white dwarfs (fast, and over-weighted, see
/// `mass_rule_matches_published_sample`) carry twice the published share.
/// This is the check that the Table 8 dispersions enter as σ*/√3 (taken as
/// they are they would give a mean near 85 km/s), and that the borrowed H87
/// dispersions are close to the real ones.
#[test]
fn speed_sampler_matches_published_sample() {
    for (pop, mean_publ, sd_publ, sd_tol) in [
        (StellarPopulation::h87(), 51.2, 20.6, 2.0),
        (StellarPopulation::g01(), 50.9, 20.7, 1.5),
    ] {
        let mut rng = rand::rngs::StdRng::seed_from_u64(7);
        let n = 400_000;
        let (mut s1, mut s2) = (0.0, 0.0);
        for _ in 0..n {
            let v = pop.sample(&mut rng).speed_kms;
            s1 += v;
            s2 += v * v;
        }
        let mean = s1 / n as f64;
        let sd = (s2 / n as f64 - mean * mean).sqrt();
        eprintln!(
            "{} speeds: mean {mean:.1} km/s (published sample {mean_publ}), sd {sd:.1} ({sd_publ})",
            pop.label
        );
        assert!((mean - mean_publ).abs() < 1.5);
        assert!((sd - sd_publ).abs() < sd_tol);
    }
}

// ---------------------------------------------------------------------------
// Table 2
// ---------------------------------------------------------------------------

/// Bookkeeping: Table 2's f is n_CE / 119 and its f(0.5 Gyr) column is f
/// scaled by 0.5 / 4.4.
#[test]
fn table2_columns_are_consistent() {
    for k in 0..4 {
        assert!((N_CE[k] as f64 / N_RUNS as f64 - F_SPAN[k]).abs() < 0.005);
        assert!((F_SPAN[k] * 0.5 / 4.4 - F_SCALED_RECENT[k]).abs() < 0.001);
    }
}

/// Table 2 at the paper's sample size: n_CE = 44, 89, 58, 62 of N = 119
/// (f = 0.37, 0.75, 0.49, 0.52). Ours, 120 runs per set, with δ formed from
/// P9's Jacobi elements: 36, 41, 49, 27 (f = 0.30, 0.34, 0.41, 0.23).
///
/// This misses. G01-500 and H87-700 are within 1σ (Poisson errors of both
/// samples), G01-700 and R02-700 are 4.3σ and 3.7σ low, and the four
/// together give 153 CEs against 253, 5.0σ. The larger sample of
/// `table2_high_statistics` puts the model at f = 0.28, 0.47, 0.36, 0.27.
/// Asserted here: each set within 3σ of that model value, the size of the
/// summed deficit (0.50–0.85 of the published total), and G01-700 above
/// G01-500.
///
/// What blocks it, in the order of what each is worth:
///
/// 1. How δ is evaluated. Fig. 4 plots a9 as a heliocentric osculating
///    element: it oscillates by ±15 AU (at a9 = 860 AU, more near
///    perihelion) with Jupiter's period, the Sun's reflex motion. The paper
///    does not say at which instants, or after what averaging, the "shift
///    across the CE" is read. Read from heliocentric elements at the two
///    ends of each passage, the same runs give 44, 63, 59, 35 (201 against
///    253, 2.4σ); in the larger sample that reading is worth 13–26%. But it
///    is not a usable rule: the wobble alone occasionally exceeds the
///    threshold, so the count grows with the number of passages examined
///    (48, 119, 118, 198 when every star inside 10⁴ AU is examined, see
///    `table2_paper_scale_wide_cut`). The published count therefore depends
///    on an unstated procedure by an amount as large as the miss. The
///    heliocentric count is asserted here to lie 5–60% above the Jacobi one.
/// 2. The stellar tables. The H87 dispersions are not printed in any source
///    found, and the white-dwarf share of the published samples differs
///    from ours (`mass_rule_matches_published_sample`).
/// 3. The mass given to a star of a spectral type
///    (`table2_type_masses` bounds it at a factor 0.76–0.86).
///
/// f*(0.5 Gyr), CEs in the most recent 0.5 Gyr: published 4, 7, 7, 7 events;
/// ours 2, 7, 4, 1. Tolerance 3σ on each set and on the sum (14 against 25
/// is 1.8σ; the model's mean is 18 per four sets).
#[test]
fn table2_close_encounter_fractions() {
    let sets = default_sets();
    print_sets("Table 2, 120 runs per set, b < 2,500 AU", sets);
    let (mut ours_tot, mut helio_tot, mut recent_tot) = (0, 0, 0);
    for (k, r) in sets.iter().enumerate() {
        let n = r.n_kept();
        let sd_model = (MODEL_F[k] / n as f64).sqrt();
        assert!(
            (r.f_span() - MODEL_F[k]).abs() < 3.0 * sd_model,
            "{}",
            LABELS[k]
        );
        eprintln!(
            "  {}: published f is {:.1} sigma above ours",
            LABELS[k],
            (F_SPAN[k] - r.f_span()) / sigma(N_CE[k], r.n_ce(), n)
        );
        let recent_publ = (F_STAR_RECENT[k] * N_RUNS as f64).round() as usize;
        assert!(
            (r.f_star_recent() - F_STAR_RECENT[k]).abs()
                < 3.0 * sigma(recent_publ, r.n_ce_recent(), n),
            "{}",
            LABELS[k]
        );
        assert!(r.max_b_ce_au() < B_DEFAULT_AU);
        ours_tot += r.n_ce();
        helio_tot += r.n_ce_heliocentric();
        recent_tot += r.n_ce_recent();
    }
    let publ_tot: usize = N_CE.iter().sum();
    let sd = |a: usize, b: usize| ((a + b) as f64).sqrt();
    eprintln!(
        "  all sets: n_CE {ours_tot} vs {publ_tot} ({:.1} sigma), {helio_tot} with heliocentric elements ({:.1} sigma); in the most recent 0.5 Gyr {recent_tot} vs 25 ({:.1} sigma)",
        (publ_tot - ours_tot) as f64 / sd(publ_tot, ours_tot),
        (publ_tot as f64 - helio_tot as f64) / sd(publ_tot, helio_tot),
        (25.0 - recent_tot as f64) / sd(25, recent_tot)
    );
    let ratio = ours_tot as f64 / publ_tot as f64;
    assert!(ratio > 0.50 && ratio < 0.85, "{ratio}");
    let helio = helio_tot as f64 / ours_tot as f64;
    assert!(helio > 1.05 && helio < 1.6, "{helio}");
    assert!((25.0 - recent_tot as f64).abs() < 3.0 * sd(25, recent_tot));
    assert!(sets[1].n_ce() > sets[0].n_ce());
}

/// Section 4: over all runs Δa9 = a9(t) − a9(t0) reaches −196 AU and
/// +1,748 AU, no P9 is ejected, and one run of 120 is discarded because a
/// star within 100 AU disrupts the planets (Section 3.3).
///
/// Ours over the four default sets: −243 AU and +4,559 AU (both in
/// H87-700; the other three sets reach +749, +1,102 and +411 AU); one
/// ejection (in G01-700; the larger sample has 17 in 4,800 runs, 1.7
/// expected per 476, so none in 476 has an 18% chance); 1, 0, 0, 0 runs
/// discarded; a star inside 100 AU in 5, 2, 2, 2 runs (published: 2 found,
/// 2.5 expected). Tolerances: the extremes are single events of a
/// heavy-tailed distribution, so a factor 2 on the drop and 3 on the rise;
/// at most 4 ejections; at most 3 discarded runs and 8 runs with a star
/// inside 100 AU per set (3σ above 2.5 is 7.2). The paper's extremes are
/// read from heliocentric a9(t), ours from Jacobi elements at the ends of
/// each passage.
#[test]
fn da9_extremes_ejections_and_discarded_runs() {
    let sets = default_sets();
    let lo = sets.iter().map(|r| r.min_da_au()).fold(0.0, f64::min);
    let hi = sets.iter().map(|r| r.max_da_au()).fold(0.0, f64::max);
    let ejected: usize = sets.iter().map(|r| r.n_ejected()).sum();
    let discarded: Vec<usize> = sets.iter().map(|r| r.n_discarded()).collect();
    eprintln!(
        "da9 over all runs: [{lo:.0}, {hi:.0}] AU (published [{DA9_MIN_AU}, {DA9_MAX_AU}]); ejected {ejected} (published {N_EJECTED}); discarded per set {discarded:?} (published {N_RUNS_DISCARDED})"
    );
    assert!(lo / DA9_MIN_AU > 0.5 && lo / DA9_MIN_AU < 2.0);
    assert!(hi / DA9_MAX_AU > 1.0 / 3.0 && hi / DA9_MAX_AU < 3.0);
    assert!(ejected <= 4);
    assert!(discarded.iter().all(|&d| d <= 3));
    // Section 3.3: 2 stars within 100 AU found in one set, 2.5 expected.
    let within_100: Vec<usize> = sets.iter().map(|r| r.n_runs_with_b_below(100.0)).collect();
    eprintln!("runs with a star inside 100 AU, per set: {within_100:?} (published {N_100AU_FOUND} in one set)");
    assert!(within_100.iter().all(|&n| n <= 8));
}

/// The model's own Table 2 fractions, from 1,200 runs per set
/// (`table2_high_statistics`). Not published numbers.
const MODEL_F: [f64; 4] = [0.276, 0.470, 0.357, 0.269];
/// The same with every star at its type's mass (`table2_type_masses`).
const MODEL_F_TYPE_MASSES: [f64; 4] = [0.211, 0.360, 0.306, 0.231];

/// Ten times the paper's sample (1,200 runs per set, b < 2,500 AU), which
/// removes this model's counting noise from the comparison: f = 0.276,
/// 0.470, 0.357, 0.269 against the published 0.37, 0.75, 0.49, 0.52
/// (ratios 0.75, 0.63, 0.73, 0.52); f* = 0.037, 0.044, 0.040, 0.027 against
/// 0.034, 0.059, 0.059, 0.059. Tolerance on f: ±0.04, twice its own Poisson
/// error. The published values lie 1.7, 3.5, 2.1 and 3.8 of their own
/// Poisson σ above these.
///
/// With δ from heliocentric elements the counts are 13%, 22%, 26% and 25%
/// higher (the Sun's reflex motion adds a random ±15 AU to a9 and a9·e9 at
/// each end of a passage): f = 0.311, 0.574, 0.450, 0.336, which the
/// published values exceed by 0.9, 2.2, 0.6 and 2.8 of their σ. Asserted:
/// a rise of 10–50%.
///
/// Ejections: 17 of 4,800 runs (5, 7, 1, 4), 1.7 expected in the paper's
/// 476 runs, where none were found (an 18% chance). Asserted: 6 to 39.
#[test]
#[ignore = "about 8 minutes on 6 threads"]
fn table2_high_statistics() {
    let t0 = Instant::now();
    let sets = run_sets(10 * N_PAPER, B_DEFAULT_AU, false);
    print_sets("Table 2, 1,200 runs per set, b < 2,500 AU", &sets);
    eprintln!("  {:.0} s", t0.elapsed().as_secs_f64());
    let mut ejected = 0;
    for (k, r) in sets.iter().enumerate() {
        assert!((r.f_span() - MODEL_F[k]).abs() < 0.04, "{}", LABELS[k]);
        assert!(r.f_span() < F_SPAN[k]);
        let helio = r.n_ce_heliocentric() as f64 / r.n_ce() as f64;
        eprintln!(
            "  {}: published f is {:.1} sigma (its own) above ours; heliocentric / Jacobi count {helio:.2}, f {:.3}",
            LABELS[k],
            (F_SPAN[k] - r.f_span()) * N_RUNS as f64 / (N_CE[k] as f64).sqrt(),
            r.n_ce_heliocentric() as f64 / r.n_kept() as f64
        );
        assert!(helio > 1.1 && helio < 1.5, "{helio}");
        ejected += r.n_ejected();
    }
    // Ejections: published 0 of 476; ours a rate of about 0.4%.
    eprintln!("  ejected {ejected} of {} runs", 4 * 10 * N_PAPER);
    assert!(ejected > 5 && ejected < 40);
}

/// The same sample with every star at its spectral type's mass instead of
/// spread towards the next type: f = 0.211, 0.360, 0.306, 0.231, lower in
/// every set. The mass rule is not printed in the paper; this bounds what
/// it is worth (a factor 0.76–0.86), and it does not close the gap.
/// Tolerance ±0.04, twice the Poisson error.
#[test]
#[ignore = "about 8 minutes on 6 threads"]
fn table2_type_masses() {
    let t0 = Instant::now();
    let sets = run_sets(10 * N_PAPER, B_DEFAULT_AU, true);
    print_sets("Table 2, 1,200 runs per set, type masses", &sets);
    eprintln!("  {:.0} s", t0.elapsed().as_secs_f64());
    for (k, r) in sets.iter().enumerate() {
        assert!(
            (r.f_span() - MODEL_F_TYPE_MASSES[k]).abs() < 0.04,
            "{}",
            LABELS[k]
        );
        assert!(r.f_span() < MODEL_F[k]);
    }
}

/// The paper-scale run: 120 runs per set with every star inside b = 10⁴ AU
/// integrated (about 190 per run, 16 times the default; the paper's own
/// runs integrate all 81,000–91,000 stars entering 1 pc). It checks the
/// default cut: the fractions must agree with the model values within 3σ
/// of their Poisson error, and at most a tenth of the CEs may lie beyond
/// b = 2,500 AU.
///
/// Measured: n_CE = 35, 52, 45, 34 (f = 0.29, 0.43, 0.38, 0.29; published
/// 0.37, 0.75, 0.49, 0.52), 5 of the 166 CEs beyond 2,500 AU (widest
/// 9,243 AU), f* = 0.042, 0.050, 0.033, 0.025, 3 ejections, 1 run
/// discarded, Δa9 from −274 to +1,573 AU. The count with heliocentric
/// elements (printed, not asserted) is 48, 119, 118, 198: with 190 passages
/// per run it is dominated by the Sun's reflex wobble, not by stars.
#[test]
#[ignore = "about 45 minutes on 6 threads"]
fn table2_paper_scale_wide_cut() {
    let t0 = Instant::now();
    let sets = run_sets(N_PAPER, 10_000.0, false);
    print_sets("Table 2, 120 runs per set, b < 10,000 AU", &sets);
    eprintln!("  {:.0} s", t0.elapsed().as_secs_f64());
    let (mut total, mut wide) = (0, 0);
    for (k, r) in sets.iter().enumerate() {
        let sd = (MODEL_F[k] / r.n_kept() as f64).sqrt();
        assert!((r.f_span() - MODEL_F[k]).abs() < 3.0 * sd, "{}", LABELS[k]);
        total += r.n_ce();
        wide += r
            .close_encounters()
            .filter(|c| c.b_au > B_DEFAULT_AU)
            .count();
    }
    eprintln!("  CEs beyond b = 2,500 AU: {wide} of {total}");
    assert!(10 * wide <= total);
}

// ---------------------------------------------------------------------------
// Appendix C, Table 1, Appendix D
// ---------------------------------------------------------------------------

/// Appendix C with the Gaia DR3 geometry: HD 7977 shifts a9 by "a few AU",
/// e9 by ≲ 0.02 and I9 by ≲ 0.2° (largest over 12 mean anomalies). Ours:
/// 3.5 AU, 0.005, 0.14°. Turning the impact vector, whose direction rests
/// on a proper motion of 0.14 ± 0.03 mas/yr, through a full circle keeps
/// the shifts within 2.6–5.3 AU, ≤ 0.009 and ≤ 0.18°.
#[test]
fn hd7977_small_shift() {
    let (v_hat, b_hat) = gaia_geometry();
    eprintln!(
        "HD 7977 velocity towards ecliptic (lon {:.2}, lat {:.2}) deg; impact vector (lon {:.2}, lat {:.2}) deg",
        v_hat.y.atan2(v_hat.x) * RAD2DEG,
        v_hat.z.asin() * RAD2DEG,
        b_hat.y.atan2(b_hat.x) * RAD2DEG,
        b_hat.z.asin() * RAD2DEG
    );
    assert!(v_hat.dot(&b_hat).abs() < 1e-12);
    for az in [0.0, 90.0, 180.0, 270.0] {
        let shifts = hd7977_shifts_rotated(az);
        let s = largest_shift(&shifts);
        eprintln!(
            "HD 7977, b = {HD7977_B_AU} AU, impact vector turned {az} deg: da {:.2} AU, de {:.4}, dI {:.3} deg",
            s.da_au, s.de, s.di_deg
        );
        assert!(s.da_au > 1.0 && s.da_au < HD7977_DA_AU);
        assert!(s.de < HD7977_DE);
        assert!(s.di_deg < HD7977_DI_DEG);
        if az == 0.0 {
            assert!((s.da_au - 3.5).abs() < 0.3);
            assert!((s.de - 0.0053).abs() < 0.001);
            assert!((s.di_deg - 0.138).abs() < 0.02);
        }
    }
}

/// Bookkeeping: Table 1 impulse J = 2Gm/(vb). Tolerance: the relative
/// rounding of the printed m (±0.005 M☉), v (±0.05 km/s), b (±0.5 AU) and
/// J (±0.05 m/s) added linearly; the m = 0.11 M☉ row (ours 26.0 vs 27.2 m/s)
/// needs the full ±4.5% of its two-digit mass.
#[test]
fn table1_impulses() {
    for row in TABLE1 {
        let enc = Encounter {
            mass_solar: row.mass_solar,
            v_inf_kms: row.v_kms,
            b_au: row.b_au,
            s_hat: Vector3::x(),
            b_hat: Vector3::y(),
        };
        let ours = enc.impulse_ms();
        let tol =
            0.005 / row.mass_solar + 0.05 / row.v_kms + 0.5 / row.b_au + 0.05 / row.impulse_ms;
        assert!(
            (ours / row.impulse_ms - 1.0).abs() < tol,
            "{}: {ours} vs {}",
            row.run,
            row.impulse_ms
        );
    }
}

/// Bookkeeping: Eq. (D1) r² scalings of Appendix D and Section 3.3 from
/// Γ(1 pc) ≈ 20 Myr⁻¹. Tolerances: the paper rounds to one or two digits
/// (0.47 → "≃ 0.5", 0.235 → "∼25%", 2.48 → "∼2.5").
#[test]
fn eq_d1_scalings() {
    let mut pop = StellarPopulation::h87();
    pop.gamma_1pc_per_myr = GAMMA_1PC_BJ18_PER_MYR;
    let g1000 = pop.rate_within_per_myr(1000.0) * 1e3;
    let g100 = pop.rate_within_per_myr(100.0) * 1e3;
    assert!((g1000 / GAMMA_1000AU_PER_GYR - 1.0).abs() < 0.1);
    assert!((g1000 * 0.5 / P_1000AU_500MYR - 1.0).abs() < 0.1);
    assert!((g100 / GAMMA_100AU_PER_GYR - 1.0).abs() < 0.01);
    assert!((g100 * 120.0 * 4.4 / N_100AU_ENSEMBLE - 1.0).abs() < 0.02);
    // C = 20 / 13 = 1.54 (Appendix D).
    assert!((GAMMA_1PC_BJ18_PER_MYR / 13.0 - 1.54).abs() < 0.005);
}

// ---------------------------------------------------------------------------
// Integrator checks
// ---------------------------------------------------------------------------

/// The Table 1 scans: 20,000 random geometries per row.
fn table1_scans() -> &'static Vec<RowScan> {
    static OUT: OnceLock<Vec<RowScan>> = OnceLock::new();
    OUT.get_or_init(|| {
        TABLE1
            .iter()
            .enumerate()
            .map(|(k, row)| scan_row(row, 20_000, 1_000 * k as u64))
            .collect()
    })
}

/// Table 1: the printed shifts follow from the printed inputs. With the
/// unpublished angles drawn at random and d9 required to land within 10% of
/// the printed value, every printed Δa9 lies inside the range the matching
/// geometries produce, and for the two encounters with d9 > b (R006, R110)
/// one of them reproduces Δa9, Δe9 and ΔI9 together to within 10 AU in the
/// δ metric (R110: +184 AU, +0.046, −1.67° against +181 AU, +0.04, −1.7°).
/// The other four pass P9 at 63–137 AU, where the outcome also depends on
/// P9's orbit just before the encounter, which the paper does not print.
#[test]
fn table1_shifts_follow_from_printed_inputs() {
    for scan in table1_scans() {
        let row = &scan.row;
        let (lo, hi) = scan.da_range_au();
        let best = scan.closest().expect("a bound match");
        let miss = (best.da_au - row.da_au).abs()
            + 700.0 * (best.de - row.de).abs()
            + 700.0 * (best.di_deg - row.di_deg).abs() / RAD2DEG;
        eprintln!(
            "{}: {} of {} geometries give d9 within 10% of {}; da9 from {lo:+.0} to {hi:+.0} AU (published {:+.0}), {:.0}% as strong; closest: da {:+.0} de {:+.3} dI {:+.2} deg (published {:+.0} {:+.2} {:+.1}), {miss:.0} AU apart",
            row.run,
            scan.matches.len(),
            scan.n_samples,
            row.d9_au,
            row.da_au,
            100.0 * scan.fraction_as_strong(),
            best.da_au,
            best.de,
            best.di_deg,
            row.da_au,
            row.de,
            row.di_deg
        );
        assert!(scan.matches.len() >= 30);
        assert!(lo < row.da_au && row.da_au < hi, "{}", row.run);
        if row.d9_au > row.b_au {
            assert!(miss < 10.0, "{}: {miss}", row.run);
        }
    }
}

/// The planets and P9's mass do not change what a star does to P9 during its
/// passage. The closest geometry found for Table 1's R110 is run again with
/// the full model (giant planets, 10 M⊕ P9, Wisdom–Holman at 192 d, Jacobi
/// elements) and compared with the star-only reference (test particle,
/// adaptive Dormand–Prince, heliocentric elements). Tolerance: 2% of δ.
#[test]
fn window_agrees_with_star_only_reference() {
    let scan = &table1_scans()[5];
    let best = scan.closest().expect("a bound match");
    let el = P9_SET_700.elements(best.mean_anomaly);
    let d_start = start_distance_au(&el, scan.row.b_au);
    let mut bodies = outer_solar_system(&P9_SET_700, best.mean_anomaly);
    let full = integrate_window(&mut bodies, &best.encounter, d_start, DT_DAYS);
    let reference = integrate_flyby(&best.encounter, el.to_state_vector(GM_SUN), d_start, 1e-11);
    let after = reference.after.expect("bound");
    let (d_full, d_ref) = (
        delta_metric(&full.before, &full.after),
        delta_metric(&reference.before, &after),
    );
    eprintln!(
        "R110 with planets: da {:+.2} de {:+.4} dI {:+.3} deg, delta {d_full:.2} AU, d9 {:.1} AU; star only: da {:+.2} de {:+.4} dI {:+.3} deg, delta {d_ref:.2} AU, d9 {:.1} AU",
        full.after.a - full.before.a,
        full.after.e - full.before.e,
        (full.after.i - full.before.i) * RAD2DEG,
        full.d9_min_au,
        after.a - reference.before.a,
        after.e - reference.before.e,
        (after.i - reference.before.i) * RAD2DEG,
        reference.d9_min_au
    );
    assert!(d_ref > 150.0);
    assert!((d_full / d_ref - 1.0).abs() < 0.02);
    assert!((full.d9_min_au / reference.d9_min_au - 1.0).abs() < 0.02);
}

/// Section 3.2 / Fig. 4: rerunning the strong encounter of run R048 (G01)
/// with a 2-day step instead of 192 days changes a9 by a relative 10⁻⁵ at
/// most. Ours, for the closest geometry found for that Table 1 row (the star
/// passes P9 at 67 AU and lifts a9 by 1,246 AU): the a9 after the encounter
/// differs by a relative 2.8 × 10⁻⁶ between the two steps. Tolerance: the
/// paper's 10⁻⁵.
#[test]
fn step_192_days_resolves_a_strong_encounter() {
    let scan = &table1_scans()[3];
    let best = scan.closest().expect("a bound match");
    let el = P9_SET_700.elements(best.mean_anomaly);
    let d_start = start_distance_au(&el, scan.row.b_au);
    let run = |dt: f64| {
        let mut bodies = outer_solar_system(&P9_SET_700, best.mean_anomaly);
        integrate_window(&mut bodies, &best.encounter, d_start, dt)
    };
    let (coarse, fine) = (run(DT_DAYS), run(2.0));
    let rel = (coarse.after.a / fine.after.a - 1.0).abs();
    eprintln!(
        "R048 (G01): da9 {:+.2} AU at 192 d, {:+.2} AU at 2 d; relative difference in a9 {rel:.1e}; d9 {:.2} vs {:.2} AU",
        coarse.after.a - coarse.before.a,
        fine.after.a - fine.before.a,
        coarse.d9_min_au,
        fine.d9_min_au
    );
    assert!(fine.after.a - fine.before.a > 500.0);
    assert!(rel < 1e-5);
}

/// Direct integration of the planets and P9 with no star: returns the
/// fitted rates of ω and Ω in the invariable frame (rad/day) and the largest
/// excursions of a9 (AU) and e9 from their starting values.
fn direct_secular(years: f64) -> (f64, f64, f64, f64) {
    let mut bodies = outer_solar_system(&P9_SET_700, 1.0);
    let frame = invariable_frame(&bodies);
    let invariable = |bodies: &[MassiveBody]| {
        let el = p9_elements(bodies);
        let s = el.to_state_vector(GM_SUN);
        (
            el,
            cartesian_to_elements(&StateVector::new(frame * s.pos, frame * s.vel), GM_SUN),
        )
    };
    let (el0, inv0) = invariable(&bodies);
    let chunk = 2_000;
    let n_chunks = (years * YEAR_DAYS / DT_DAYS / chunk as f64).ceil() as usize;
    let wrap = |x: f64| (x + PI).rem_euclid(TWO_PI) - PI;
    // Least-squares slope through the origin of the unwrapped angles.
    let (mut stt, mut st_peri, mut st_node) = (0.0, 0.0, 0.0);
    let (mut da_max, mut de_max) = (0.0f64, 0.0f64);
    for k in 1..=n_chunks {
        integrate_quiet(&mut bodies, chunk, DT_DAYS);
        let (el, inv) = invariable(&bodies);
        let t = (k * chunk) as f64 * DT_DAYS;
        stt += t * t;
        st_peri += t * wrap(inv.omega - inv0.omega);
        st_node += t * wrap(inv.omega_big - inv0.omega_big);
        da_max = da_max.max((el.a - el0.a).abs());
        de_max = de_max.max((el.e - el0.e).abs());
    }
    (st_peri / stt, st_node / stt, da_max, de_max)
}

/// Between stars the planets only turn P9's orbit: over 2 Myr of direct
/// integration (planets and P9, 192-day map) the node and perihelion drift
/// at the orbit-averaged quadrupole rates used between windows (tolerance
/// 5%) while a9 and e9 stay put (0.05 AU, 10⁻⁴).
#[test]
fn secular_rates_match_direct_integration() {
    let (peri, node, da, de) = direct_secular(2.0e6);
    let bodies = outer_solar_system(&P9_SET_700, 1.0);
    let frame = invariable_frame(&bodies);
    let s = p9_elements(&bodies).to_state_vector(GM_SUN);
    let inv = cartesian_to_elements(&StateVector::new(frame * s.pos, frame * s.vel), GM_SUN);
    let (peri_sec, node_sec) = secular_rates(inv.a, inv.e, inv.i);
    let per_gyr = RAD2DEG * YEAR_DAYS * 1e9;
    eprintln!(
        "2 Myr direct: domega/dt {:.2} deg/Gyr (secular {:.2}), dOmega/dt {:.2} deg/Gyr (secular {:.2}); max |da9| {da:.4} AU, max |de9| {de:.2e}",
        peri * per_gyr,
        peri_sec * per_gyr,
        node * per_gyr,
        node_sec * per_gyr
    );
    assert!((peri / peri_sec - 1.0).abs() < 0.05);
    assert!((node / node_sec - 1.0).abs() < 0.05);
    assert!(da < 0.05);
    assert!(de < 1e-4);
}

/// The same over 100 Myr (about 10 secular windows of the ensemble, 1.9 × 10⁸
/// map steps): dω/dt = 11.95 deg/Gyr against the secular 11.92, dΩ/dt =
/// −7.35 against −7.32, a9 within 0.0017 AU and e9 within 3 × 10⁻⁶ of their
/// starting values. Tolerances: 5% on the rates; a9 and a9·e9 within
/// 0.7 AU, 1% of the 70 AU close-encounter threshold.
#[test]
#[ignore = "about 6 minutes on one thread"]
fn secular_rates_match_direct_integration_100_myr() {
    let t0 = Instant::now();
    let (peri, node, da, de) = direct_secular(1.0e8);
    let bodies = outer_solar_system(&P9_SET_700, 1.0);
    let frame = invariable_frame(&bodies);
    let s = p9_elements(&bodies).to_state_vector(GM_SUN);
    let inv = cartesian_to_elements(&StateVector::new(frame * s.pos, frame * s.vel), GM_SUN);
    let (peri_sec, node_sec) = secular_rates(inv.a, inv.e, inv.i);
    let per_gyr = RAD2DEG * YEAR_DAYS * 1e9;
    eprintln!(
        "100 Myr direct: domega/dt {:.2} deg/Gyr (secular {:.2}), dOmega/dt {:.2} deg/Gyr (secular {:.2}); max |da9| {da:.4} AU, max |de9| {de:.2e}; {:.0} s",
        peri * per_gyr,
        peri_sec * per_gyr,
        node * per_gyr,
        node_sec * per_gyr,
        t0.elapsed().as_secs_f64()
    );
    assert!((peri / peri_sec - 1.0).abs() < 0.05);
    assert!((node / node_sec - 1.0).abs() < 0.05);
    assert!(da < 0.7);
    assert!(de * 700.0 < 0.7);
}
