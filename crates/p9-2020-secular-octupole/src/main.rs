//! Prints this crate's reproduction of Köhne & Batygin (2020),
//! arXiv:2008.11242, against the numbers the paper states.
//!
//! ```text
//! p9-2020-secular-octupole                      reduced versions of everything
//! p9-2020-secular-octupole s1 <subsims> <clones> <span_yr> <step_days>
//! p9-2020-secular-octupole s2 <slots> <span_yr>
//! p9-2020-secular-octupole s3 <candidates>
//! p9-2020-secular-octupole coorbital <clones> <span_yr> <steps_per_yr>
//! p9-2020-secular-octupole lyapunov <span_yr> <step_days>
//! ```

use std::env;
use std::time::Instant;

use p9_2020_secular_octupole::backward::{run_s1, S1Config};
use p9_2020_secular_octupole::capture::{
    draw_standin_candidates, run_capture, CaptureConfig, STEPS_PER_YEAR,
};
use p9_2020_secular_octupole::clones::{draw_clones, nominal_elements};
use p9_2020_secular_octupole::injection::{run_s2, S2Config};
use p9_2020_secular_octupole::lyapunov::lyapunov_time;
use p9_2020_secular_octupole::published::{BZ509_LYAPUNOV_TIME_YR, TIME_STEP_DAYS};
use p9_2020_secular_octupole::report::{capture_report, s1_report, s2_report};
use p9_2020_secular_octupole::sim::planets_at_table1_epoch;
use rand::rngs::StdRng;
use rand::SeedableRng;

fn run_s1_cli(subsims: usize, clones: usize, span_yr: f64, dt_days: f64) {
    let config = S1Config {
        n_subsims: subsims,
        clones_per_subsim: clones,
        span_yr,
        dt_days,
        ..S1Config::paper()
    };
    let start = Instant::now();
    let result = run_s1(&config);
    print!("{}", s1_report(&result));
    println!(
        "    [{dt_days}-day step, {:.1} s]",
        start.elapsed().as_secs_f64()
    );
}

fn run_s2_cli(slots: usize, span_yr: f64) {
    let start = Instant::now();
    let result = run_s2(&S2Config::reduced(slots, span_yr));
    print!("{}", s2_report(&result));
    println!(
        "    [{slots} slots, {span_yr:.1e} yr, {:.1} s]",
        start.elapsed().as_secs_f64()
    );
}

fn run_s3_cli(candidates: usize) {
    let planets = planets_at_table1_epoch();
    let start = Instant::now();
    let seeds = draw_standin_candidates(&planets[0], candidates, 93);
    let result = run_capture(&planets, &seeds, &CaptureConfig::paper());
    print!(
        "{}",
        capture_report("S3 (stand-in polar candidates)", &result)
    );
    println!("    [{:.1} s]", start.elapsed().as_secs_f64());
}

fn run_coorbital_cli(clones: usize, span_yr: f64, steps_per_year: usize) {
    let planets = planets_at_table1_epoch();
    let start = Instant::now();
    let mut rng = StdRng::seed_from_u64(163);
    let orbits = draw_clones(clones, &mut rng);
    let config = CaptureConfig {
        span_yr,
        max_span_yr: span_yr,
        backward: true,
        steps_per_year,
        inner_planet_j2: false,
        sun_radius_au: 0.005,
        ..CaptureConfig::paper()
    };
    let result = run_capture(&planets, &orbits, &config);
    let still = result
        .outcomes
        .iter()
        .filter(|o| o.initial_retrograde_libration_yr >= span_yr)
        .count();
    println!(
        "Co-orbital state of {clones} Table 1 clones, {span_yr:.1e} yr backward, \
         {steps_per_year} steps/yr: median time in 1:-1 libration {:.0} yr; {still} still \
         librating at the end (no published value)",
        result.median_initial_libration_yr().unwrap_or(f64::NAN)
    );
    println!("    [{:.1} s]", start.elapsed().as_secs_f64());
}

fn run_lyapunov_cli(span_yr: f64, dt_days: f64) {
    let start = Instant::now();
    for backward in [false, true] {
        let estimate = lyapunov_time(&nominal_elements(), span_yr, 500.0, backward, dt_days);
        println!(
            "Lyapunov time of the Table 1 orbit over {:.2e} yr {}, {dt_days}-day step: {:.0} yr \
             (paper ~{BZ509_LYAPUNOV_TIME_YR:.0} yr, ratio {:.2})",
            estimate.span_yr,
            if backward { "backward" } else { "forward" },
            estimate.lyapunov_time_yr,
            estimate.lyapunov_time_yr / BZ509_LYAPUNOV_TIME_YR
        );
    }
    println!("    [{:.1} s]", start.elapsed().as_secs_f64());
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let number = |k: usize| -> f64 {
        args.get(k)
            .and_then(|s| s.parse().ok())
            .unwrap_or_else(|| panic!("argument {k} missing or not a number"))
    };
    match args.first().map(String::as_str) {
        None => {
            println!("Köhne & Batygin (2020), arXiv:2008.11242: reduced runs\n");
            run_lyapunov_cli(5.0e4, TIME_STEP_DAYS);
            run_lyapunov_cli(5.0e4, 10.0);
            run_coorbital_cli(24, 2.0e4, STEPS_PER_YEAR);
            run_s1_cli(4, 10, 3.0e5, TIME_STEP_DAYS);
            run_s2_cli(100, 3.0e5);
            run_s3_cli(350);
        }
        Some("s1") => run_s1_cli(number(1) as usize, number(2) as usize, number(3), number(4)),
        Some("s2") => run_s2_cli(number(1) as usize, number(2)),
        Some("s3") => run_s3_cli(number(1) as usize),
        Some("coorbital") => run_coorbital_cli(number(1) as usize, number(2), number(3) as usize),
        Some("lyapunov") => run_lyapunov_cli(number(1), number(2)),
        Some(other) => panic!("unknown command {other}"),
    }
}
