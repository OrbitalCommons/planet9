//! Headline numbers of Köhne & Batygin (2020), arXiv:2008.11242, against this
//! crate's N-body reproduction. One test per number the paper states; each
//! prints ours next to the published value.
//!
//! The default suite runs reduced versions. The `#[ignore]` tests are the
//! long runs; set `P9_KOHNE_CACHE_DIR` to a directory to keep their results
//! (JSON) so the assertions can be re-checked without re-integrating.

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use p9_2020_secular_octupole::backward::{run_s1, S1Config, S1Result};
use p9_2020_secular_octupole::capture::{
    clone_candidate, draw_standin_candidates, run_capture, CaptureConfig,
};
use p9_2020_secular_octupole::clones::{draw_clones, nominal_elements};
use p9_2020_secular_octupole::injection::{run_s2, S2Config, S2Result};
use p9_2020_secular_octupole::lyapunov::lyapunov_time;
use p9_2020_secular_octupole::published::{
    BZ509_LYAPUNOV_TIME_YR, FIG1A_I_QUARTILES_DEG, FIG1B_FRAC_I_90_135, FIG1B_FRAC_I_ABOVE_135,
    FIG1B_FRAC_PROGRADE, FIG1B_FRAC_Q_5_10, FIG1B_FRAC_Q_BELOW_5, FIG1B_MEDIAN_I_DEG,
    FIG1C_FRAC_I_90_135, FIG1C_FRAC_Q_5_20, FIG1C_FRAC_TRANS_NEPTUNIAN, FIG1C_MEDIAN_I_DEG,
    S1_CLONES_PER_SUBSIM, S1_SPAN_YR, S3_CAPTURED, S3_CLONES, S3_MEDIAN_LIBRATION_YR,
    TIME_STEP_DAYS,
};
use p9_2020_secular_octupole::report::{
    capture_report, published_s2_approach_fractions, published_s2_mean_trajectory_time_yr,
    s1_report, s2_report, scaled_final_particles_min,
};
use p9_2020_secular_octupole::sim::planets_at_table1_epoch;
use rand::rngs::StdRng;
use rand::SeedableRng;
use serde::de::DeserializeOwned;
use serde::Serialize;

/// Run `compute`, or reuse its saved result when `P9_KOHNE_CACHE_DIR` is set
/// and holds one.
fn cached<T: Serialize + DeserializeOwned>(name: &str, compute: impl FnOnce() -> T) -> T {
    let path = env::var_os("P9_KOHNE_CACHE_DIR").map(|dir| PathBuf::from(dir).join(name));
    if let Some(path) = &path {
        if let Ok(text) = fs::read_to_string(path) {
            println!("(result read from {})", path.display());
            return serde_json::from_str(&text).expect("cached result parses");
        }
    }
    let start = Instant::now();
    let value = compute();
    println!("(computed in {:.0} s)", start.elapsed().as_secs_f64());
    if let Some(path) = &path {
        fs::write(path, serde_json::to_string(&value).expect("serialises")).expect("cache written");
    }
    value
}

fn s1_long() -> S1Result {
    cached("s1_4x100_100ma.json", || {
        run_s1(&S1Config {
            n_subsims: 4,
            clones_per_subsim: S1_CLONES_PER_SUBSIM,
            span_yr: S1_SPAN_YR,
            progress: true,
            ..S1Config::paper()
        })
    })
}

/// Span of the long S2 run (years); the paper's is 1 Ga.
const S2_LONG_SPAN_YR: f64 = 8.0e7;

fn s2_long() -> S2Result {
    cached("s2_100slots_80ma.json", || {
        run_s2(&S2Config {
            progress: true,
            ..S2Config::reduced(100, S2_LONG_SPAN_YR)
        })
    })
}

/// S1 at the paper's settings, 4 of its 62 sub-simulations (400 clones), the
/// full 100 Ma backward with the re-cloning rule. One assertion per statement
/// of Section 2.1 and the abstract; see the crate docs for the table.
#[test]
#[ignore = "about 3 hours on 4 threads: 4 of the paper's 62 sub-simulations for the full 100 Ma"]
fn s1_long_run() {
    let result = s1_long();
    print!("{}", s1_report(&result));
    assert_eq!(result.originals, 400);

    let close = |label: &str, ours: f64, published: f64, tolerance: f64| {
        println!("{label}: ours {ours:.3}, Fig. 1 {published:.3} (tolerance {tolerance})");
        assert!((ours - published).abs() <= tolerance, "{label}");
    };

    // 10 ka (Fig. 1a): the cloud has already dispersed. Inclination median
    // within 6 deg and interquartile range within 4 deg of the figure's.
    let at_10ka = result.snapshot(1.0e4).expect("10 ka").stats();
    close(
        "10 ka median i (deg)",
        at_10ka.median_i_deg,
        FIG1A_I_QUARTILES_DEG.1,
        6.0,
    );
    close(
        "10 ka i interquartile range (deg)",
        at_10ka.i_quartiles_deg.1 - at_10ka.i_quartiles_deg.0,
        FIG1A_I_QUARTILES_DEG.2 - FIG1A_I_QUARTILES_DEG.0,
        4.0,
    );

    // 1 Ma (Fig. 1b): "the most long-lived clones diffuse ... to
    // inclinations between 90 and 135 deg. Some objects even flip to
    // prograde motion." Fractions within 0.10 of the figure's ink fractions,
    // median inclination within 5 deg.
    let at_1ma = result.snapshot(1.0e6).expect("1 Ma").stats();
    close(
        "1 Ma fraction 90-135 deg",
        at_1ma.frac_i_90_135,
        FIG1B_FRAC_I_90_135,
        0.10,
    );
    close(
        "1 Ma fraction > 135 deg",
        at_1ma.frac_i_above_135,
        FIG1B_FRAC_I_ABOVE_135,
        0.10,
    );
    close(
        "1 Ma fraction prograde",
        at_1ma.frac_prograde,
        FIG1B_FRAC_PROGRADE,
        0.05,
    );
    close(
        "1 Ma median i (deg)",
        at_1ma.median_i_deg,
        FIG1B_MEDIAN_I_DEG,
        5.0,
    );

    // 1 Ma: "most clones follow the q ~ 5-10 AU profile". Read as a fraction
    // of clones this MISSES (0.21, not "most"). The figure agrees with us
    // rather than with the sentence: three quarters of its ink is at q < 5 AU
    // and the 5-10 AU band is the cloud's outer edge.
    assert!(at_1ma.frac_q_5_10 < 0.5);
    close(
        "1 Ma fraction q 5-10 AU",
        at_1ma.frac_q_5_10,
        FIG1B_FRAC_Q_5_10,
        0.10,
    );
    close(
        "1 Ma fraction q < 5 AU",
        at_1ma.frac_q_below_10 - at_1ma.frac_q_5_10,
        FIG1B_FRAC_Q_BELOW_5,
        0.10,
    );

    // 100 Ma (abstract): the inclination "concentrates between 90 and 135
    // deg", "placing many of them firmly into the trans-Neptunian domain";
    // Section 2.1: "the outward path along q ~ 5-20 AU is even more
    // prominent"; the final state overlaps the Batygin & Brown (2016) regions.
    //
    // The inclination tolerances are two standard errors of the scatter
    // between our four sub-simulations, because the survivors are not
    // independent: each sub-simulation is refilled several times from the few
    // particles it has left at a >= 100 AU. Their 100 Ma medians are 100.8,
    // 84.0, 94.1 and 115.8 deg (standard error 6.6 deg) and their fractions at
    // 90-135 deg are 1.00, 0.22, 0.71 and 0.93 (standard error 0.18). The
    // pooled values are 0.73 against 0.86 and 97 deg against 107 deg: low by
    // 0.13 and 10 deg, within those errors but not a sharp test. The
    // perihelion and semi-major-axis fractions barely vary between
    // sub-simulations and keep a 0.15 tolerance.
    let at_100ma = result.snapshot(1.0e8).expect("100 Ma").stats();
    assert!(at_100ma.live >= 100);
    close(
        "100 Ma fraction 90-135 deg",
        at_100ma.frac_i_90_135,
        FIG1C_FRAC_I_90_135,
        0.35,
    );
    close(
        "100 Ma median i (deg)",
        at_100ma.median_i_deg,
        FIG1C_MEDIAN_I_DEG,
        13.0,
    );
    // Almost nothing is left in the retrograde plane the clones started in.
    assert!(at_100ma.frac_i_above_135 < 0.05);
    close(
        "100 Ma fraction q 5-20 AU",
        at_100ma.frac_q_5_20,
        FIG1C_FRAC_Q_5_20,
        0.15,
    );
    close(
        "100 Ma fraction a > a_Neptune",
        at_100ma.frac_trans_neptunian,
        FIG1C_FRAC_TRANS_NEPTUNIAN,
        0.15,
    );
    assert!(at_100ma.frac_bb16_region > 0.0);

    // "the final number of particles at the last time step exceeds 50000"
    // from 6200 clones, i.e. more than 8.06 trajectories per clone. Ours:
    // 7.27 per clone, 0.90 of that bound.
    let ratio = result.trajectories as f64 / scaled_final_particles_min(result.originals);
    println!("trajectories / scaled published lower bound: {ratio:.2}");
    assert!((0.8..1.0).contains(&ratio), "ratio {ratio:.2}");

    // Fig. 3: polar, low-eccentricity orbits between Uranus and Neptune are
    // occupied for longer than retrograde near-ecliptic ones.
    assert!(result.polar_ice_giant.visitors >= 5);
    assert!(
        result.polar_ice_giant.mean_time_yr() > 10.0 * result.retrograde_ecliptic.mean_time_yr()
    );

    // No original clone outlives the run; their median lifetime is 2.4 Ma.
    assert_eq!(result.original_survivors, 0);
    let median = result.median_lifetime_yr().expect("all removed");
    assert!((1.5e6..4.0e6).contains(&median), "median lifetime {median}");
}

/// Probability of `k` or fewer events from a Poisson distribution of mean `mu`.
fn poisson_cdf(k: usize, mu: f64) -> f64 {
    let mut term = (-mu).exp();
    let mut sum = term;
    for j in 1..=k {
        term *= mu / j as f64;
        sum += term;
    }
    sum
}

/// S2 with the paper's settings on the stand-in source population: 100 of its
/// 2000 slots for 80 Ma of its 1 Ga, 0.4% of its particle-years.
///
/// Published: 51135 trajectories in 2e12 particle-years, a mean of 39 Ma per
/// trajectory; 432 / 186 / 53 / 2 of them approach Neptune / Uranus / Saturn /
/// Jupiter. Ours: 241 trajectories at 33 Ma each (0.85x; tolerance 30%), and
/// 1 / 0 / 0 / 0 approaches where the paper's rates predict 2.0 / 0.9 / 0.25 /
/// 0.01. At this scale the counts can only be checked for consistency with
/// the paper's rates (each within the central 95% of the Poisson
/// distribution), not reproduced.
#[test]
#[ignore = "about 1.5 hours on 4 threads: 100 of the paper's 2000 slots for 80 Ma of its 1 Ga"]
fn s2_long_run() {
    let result = s2_long();
    print!("{}", s2_report(&result));
    assert_eq!(result.particle_years, 100.0 * S2_LONG_SPAN_YR);
    assert_eq!(result.bs_failures, 0);

    let ratio = result.mean_trajectory_time_yr() / published_s2_mean_trajectory_time_yr();
    println!("mean trajectory time, ratio to published: {ratio:.2}");
    assert!((ratio - 1.0).abs() < 0.3, "ratio {ratio:.2}");

    // Planet Nine lifting perihelia out of the corridor is the main loss.
    assert!(result.perihelion_lifted > 10 * (result.ejected + result.hit_sun));

    let rates = published_s2_approach_fractions();
    for (planet, (&count, rate)) in ["Neptune", "Uranus", "Saturn", "Jupiter"]
        .iter()
        .zip(result.approaches_nusj.iter().zip(rates))
    {
        let expected = rate * result.trajectories as f64;
        let at_most = poisson_cdf(count, expected);
        let at_least = if count == 0 {
            1.0
        } else {
            1.0 - poisson_cdf(count - 1, expected)
        };
        println!(
            "{planet}: {count} approaches, {expected:.2} expected at the paper's rate \
             (P(<= n) = {at_most:.2}, P(>= n) = {at_least:.2})"
        );
        assert!(at_most > 0.025 && at_least > 0.025, "{planet}");
    }
}

/// S1 at 1 Ma with 100 clones, at the paper's 100-day step and at 25 days.
/// At 100 days a quarter of the clones are gone and the median inclination
/// has fallen to ~125 deg, as in the paper's Fig. 1b. At 25 days every clone
/// is still a retrograde Jupiter co-orbital: nothing has left.
#[test]
#[ignore = "minutes: 1 Ma snapshot of 100 clones at the paper's 100-day step and at 25 days"]
fn s1_step_sensitivity() {
    let run = |dt_days: f64| -> S1Result {
        let result = cached(&format!("s1_4x25_1ma_{dt_days}d.json"), || {
            run_s1(&S1Config {
                n_subsims: 4,
                clones_per_subsim: 25,
                span_yr: 1.0e6,
                snapshot_times_yr: vec![1.0e4, 1.0e5, 1.0e6],
                dt_days,
                threads: 2,
                ..S1Config::paper()
            })
        });
        println!("--- {dt_days}-day step ---");
        print!("{}", s1_report(&result));
        result
    };
    let paper_step = run(TIME_STEP_DAYS);
    let stats = paper_step.snapshot(1.0e6).expect("1 Ma").stats();
    let survival = paper_step.original_survival_fraction(1.0e6);
    assert!((0.6..0.9).contains(&survival), "survival {survival}");
    assert!((110.0..140.0).contains(&stats.median_i_deg));
    assert!(stats.frac_i_90_135 > 0.5);

    let fine_step = run(25.0);
    let stats = fine_step.snapshot(1.0e6).expect("1 Ma").stats();
    assert_eq!(fine_step.original_survival_fraction(1.0e6), 1.0);
    assert_eq!(stats.frac_i_above_135, 1.0);
    assert!((5.0..5.4).contains(&stats.median_a_au));
    assert_eq!(fine_step.bs_failures, 0);
}

/// The Lyapunov time over 1 Ma at a converged step, both directions.
/// Published: ~7 ka. Ours: ~3.5 ka, half the published value in both
/// directions. The paper states neither its span nor its estimator, so the
/// factor of 2 cannot be narrowed further; asserted as computed.
#[test]
#[ignore = "minutes: Lyapunov time over 1 Ma, forward and backward, 10-day step"]
fn lyapunov_time_long() {
    for backward in [false, true] {
        let start = Instant::now();
        let estimate = lyapunov_time(&nominal_elements(), 1.0e6, 500.0, backward, 10.0);
        let ratio = estimate.lyapunov_time_yr / BZ509_LYAPUNOV_TIME_YR;
        println!(
            "Lyapunov time, {:.2e} yr {}, 10-day step: {:.0} yr (paper ~{:.0} yr, ratio \
             {ratio:.2}) [{:.0} s]",
            estimate.span_yr,
            if backward { "backward" } else { "forward" },
            estimate.lyapunov_time_yr,
            BZ509_LYAPUNOV_TIME_YR,
            start.elapsed().as_secs_f64()
        );
        // The particle is followed for the whole span (renormalisation
        // intervals are whole steps, so the span is 1 Ma to 3e-5).
        assert!((estimate.span_yr / 1.0e6 - 1.0).abs() < 1.0e-3);
        assert!((0.4..0.65).contains(&ratio), "ratio {ratio:.2}");
    }
}

/// Time for which 350 clones of the Table 1 orbit keep the 1:-1 angle
/// librating, backward. No published value. At the paper's step the clones
/// leave at scattered times (median ~5 ka); at a quarter of that step all of
/// them leave together at 9.02 ka, i.e. the departure is a property of the
/// nominal orbit, not of chaotic divergence between clones.
#[test]
#[ignore = "minutes: co-orbital lifetime of 350 Table 1 clones, 100 ka backward, two steps"]
fn coorbital_lifetime_long() {
    let planets = planets_at_table1_epoch();
    let mut rng = StdRng::seed_from_u64(163);
    let orbits = draw_clones(S3_CLONES, &mut rng);
    let deciles = |steps_per_year: usize| -> (f64, f64, f64) {
        let start = Instant::now();
        let config = CaptureConfig {
            threads: 2,
            ..coorbital_config(1.0e5, steps_per_year)
        };
        let result = run_capture(&planets, &orbits, &config);
        let mut times: Vec<f64> = result
            .outcomes
            .iter()
            .map(|o| o.initial_retrograde_libration_yr)
            .collect();
        times.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let (low, median, high) = (
            times[times.len() / 10],
            times[times.len() / 2],
            times[9 * times.len() / 10],
        );
        println!(
            "co-orbital, 350 clones, 100 ka backward, {steps_per_year} steps/yr: median \
             {median:.0} yr, 10-90% {low:.0}-{high:.0} yr, still librating at 100 ka {}, \
             unresolved encounters {} [{:.0} s]",
            times.iter().filter(|&&t| t >= 1.0e5).count(),
            result.bs_failures,
            start.elapsed().as_secs_f64()
        );
        (low, median, high)
    };
    let (low, median, high) = deciles(4);
    assert!((3.0e3..8.0e3).contains(&median), "median {median}");
    assert!(high - low > 5.0e3, "spread {low}-{high}");
    let (low, median, high) = deciles(16);
    assert!((8.9e3..9.2e3).contains(&median), "median {median}");
    assert!(high - low < 10.0, "spread {low}-{high}");
}

fn coorbital_config(span_yr: f64, steps_per_year: usize) -> CaptureConfig {
    CaptureConfig {
        span_yr,
        max_span_yr: span_yr,
        backward: true,
        steps_per_year,
        inner_planet_j2: false,
        sun_radius_au: 0.005,
        threads: 1,
        ..CaptureConfig::paper()
    }
}

/// Section 2.1 and footnote 3: "the object's Lyapunov time is ~7 ka" (REBOUND,
/// IAS15). Tolerance: a factor of 2, the scatter of a finite-time estimate
/// over ~10 Lyapunov times, at a converged (10-day) step.
///
/// At the paper's 100-day integration step the same estimator gives a
/// Lyapunov time more than ten times shorter: the fixed-step hybrid scheme
/// under-resolves this Jupiter-crossing retrograde orbit. That is asserted
/// too, because S1 is run at that step (as the paper's was).
#[test]
fn lyapunov_time_reduced() {
    let ratio = |dt_days: f64| -> f64 {
        let estimate = lyapunov_time(&nominal_elements(), 5.0e4, 500.0, false, dt_days);
        let ratio = estimate.lyapunov_time_yr / BZ509_LYAPUNOV_TIME_YR;
        println!(
            "Lyapunov time, 50 ka forward, {dt_days}-day step: {:.0} yr (paper ~{:.0} yr, ratio \
             {ratio:.2})",
            estimate.lyapunov_time_yr, BZ509_LYAPUNOV_TIME_YR,
        );
        ratio
    };
    let converged = ratio(10.0);
    assert!(
        (0.5..2.0).contains(&converged),
        "10-day step: ratio {converged:.2}"
    );
    let paper_step = ratio(TIME_STEP_DAYS);
    assert!(
        (0.01..0.2).contains(&paper_step),
        "100-day step: ratio {paper_step:.2}"
    );
}

/// How long clones of the Table 1 orbit keep librating in the 1:-1 resonance
/// when integrated backward. The paper states no value for this; its only
/// resonance lifetime is the S3 median of 4500 yr for a different orbit.
/// Asserted: every clone starts in libration, and the median departure is a
/// few thousand years at the paper's step and later at a finer one.
#[test]
fn coorbital_lifetime_reduced() {
    let planets = planets_at_table1_epoch();
    let mut rng = StdRng::seed_from_u64(163);
    let orbits = draw_clones(24, &mut rng);
    let median = |steps_per_year: usize| -> f64 {
        let result = run_capture(&planets, &orbits, &coorbital_config(2.0e4, steps_per_year));
        let median = result.median_initial_libration_yr().expect("clones");
        println!(
            "co-orbital, 24 clones, 20 ka backward, {steps_per_year} steps/yr: median {median:.0} \
             yr in libration, unresolved encounters {}",
            result.bs_failures
        );
        assert!(result
            .outcomes
            .iter()
            .all(|o| o.initial_retrograde_libration_yr >= 500.0));
        median
    };
    let paper_step = median(4);
    let fine_step = median(16);
    assert!((1.0e3..1.0e4).contains(&paper_step), "{paper_step}");
    assert!((3.0e3..2.0e4).contains(&fine_step), "{fine_step}");
}

/// S1 reduced: 20 clones, 200 ka backward (the paper: 6200 clones, 100 Ma).
/// Section 2.1: after 10 ka the elements "have changed drastically", and
/// chaotic diffusion "diminish[es] the inclination". At 10 ka every clone is
/// still a retrograde Jupiter-crosser but the cloud has spread by degrees in
/// inclination (it started 2e-5 deg wide); by 200 ka the median inclination
/// has dropped by more than 5 deg.
#[test]
fn s1_reduced() {
    let result = run_s1(&S1Config {
        n_subsims: 2,
        clones_per_subsim: 10,
        span_yr: 2.0e5,
        snapshot_times_yr: vec![1.0e4, 2.0e5],
        threads: 2,
        ..S1Config::paper()
    });
    print!("{}", s1_report(&result));
    let early = result.snapshot(1.0e4).expect("10 ka snapshot").stats();
    let late = result.snapshot(2.0e5).expect("200 ka snapshot").stats();
    assert_eq!(early.live, 20);
    assert_eq!(early.frac_i_above_135, 1.0);
    let spread = early.i_quartiles_deg.1 - early.i_quartiles_deg.0;
    assert!(spread > 3.0, "inclination quartile spread {spread:.2} deg");
    assert!((4.5..6.5).contains(&early.median_a_au));
    assert!(late.median_i_deg < early.median_i_deg - 5.0);
    assert!(result.original_survival_fraction(2.0e5) >= 0.6);
    assert!(result.bs_failures <= 10);
}

/// Fig. 1a: 10 ka into S1 the paper's clones span roughly 150-175 deg in
/// inclination and 0.2-0.6 in eccentricity. They start 2e-5 deg and 6e-6
/// apart, and with the paper's own ~7 ka Lyapunov time that grows by a factor
/// of ~4 in 10 ka, so the dispersal in Fig. 1a cannot be chaotic divergence.
/// Here it appears at the paper's 100-day step and is absent at 25 days: it
/// is driven by the integration step.
#[test]
fn s1_dispersal_at_10ka_depends_on_the_step() {
    let quartile_spread = |dt_days: f64| -> f64 {
        let result = run_s1(&S1Config {
            n_subsims: 1,
            clones_per_subsim: 12,
            span_yr: 1.0e4,
            snapshot_times_yr: vec![1.0e4],
            dt_days,
            threads: 1,
            ..S1Config::paper()
        });
        let stats = result.snapshot(1.0e4).expect("10 ka snapshot").stats();
        let spread = stats.i_quartiles_deg.1 - stats.i_quartiles_deg.0;
        println!(
            "{dt_days}-day step, 10 ka: median i {:.1} deg, quartile spread {spread:.3} deg",
            stats.median_i_deg
        );
        spread
    };
    let paper_step = quartile_spread(TIME_STEP_DAYS);
    let fine_step = quartile_spread(25.0);
    assert!(paper_step > 3.0, "100-day spread {paper_step:.3} deg");
    assert!(fine_step < 0.1, "25-day spread {fine_step:.3} deg");
}

/// S2 reduced: 25 slots for 200 ka, 2.5e-6 of the paper's particle-years.
/// At the paper's rates 0.2 Neptune approaches are expected, so this only
/// checks the machinery: the stand-in entrants are replaced when Planet Nine
/// lifts their perihelia above 30.1 AU, and nothing reaches a planet yet.
/// The comparison with the paper's counts is `s2_long_run`.
#[test]
fn s2_reduced() {
    let result = run_s2(&S2Config {
        threads: 1,
        ..S2Config::reduced(25, 2.0e5)
    });
    print!("{}", s2_report(&result));
    assert_eq!(result.particle_years, 5.0e6);
    // Every removal but those at the final output is replaced.
    let removed = result.ejected + result.hit_sun + result.perihelion_lifted;
    assert!(result.trajectories > 25 && result.trajectories <= 25 + removed);
    assert!(result.perihelion_lifted >= 1);
    assert_eq!(result.approaches_nusj, [0, 0, 0, 0]);
    assert_eq!(result.bs_failures, 0);
}

/// S3 at the paper's size and settings on the stand-in candidates (the
/// paper's seed orbit is unpublished). Published: 14 of 350 captured (4%),
/// median libration 4500 yr. Ours: 15% and ~4000 yr. The capture fraction
/// MISSES by a factor of ~3.8; it is conditional on the stand-in and is
/// asserted as computed. The median libration time is within 30%.
#[test]
fn s3_standin_candidates() {
    let planets = planets_at_table1_epoch();
    let seeds = draw_standin_candidates(&planets[0], S3_CLONES, 93);
    let result = run_capture(
        &planets,
        &seeds,
        &CaptureConfig {
            threads: 2,
            ..CaptureConfig::paper()
        },
    );
    print!(
        "{}",
        capture_report("S3 (stand-in polar candidates)", &result)
    );
    let published = S3_CAPTURED as f64 / S3_CLONES as f64;
    let ratio = result.retrograde_capture_fraction() / published;
    println!("capture fraction ratio to published: {ratio:.2}");
    assert!((2.5..5.5).contains(&ratio), "ratio {ratio:.2}");
    let median = result.median_retrograde_libration_yr().expect("captures");
    assert!(
        (median / S3_MEDIAN_LIBRATION_YR - 1.0).abs() < 0.3,
        "median libration {median:.0} yr"
    );
    assert_eq!(result.bs_failures, 0);
}

/// The paper's S3 clone generation (350 replicas differing by 1e-9 in a) on
/// an orbit whose answer is known: the Table 1 orbit is in the resonance, so
/// every replica librates for the whole span.
#[test]
fn s3_clone_generation_on_the_table1_orbit() {
    let planets = planets_at_table1_epoch();
    let clones = clone_candidate(&nominal_elements(), 25, 1);
    let result = run_capture(
        &planets,
        &clones,
        &CaptureConfig {
            span_yr: 2000.0,
            max_span_yr: 2000.0,
            threads: 1,
            ..CaptureConfig::paper()
        },
    );
    assert_eq!(result.retrograde_capture_fraction(), 1.0);
    assert!(result
        .outcomes
        .iter()
        .all(|o| o.retrograde_libration_yr == 2000.0));
}
