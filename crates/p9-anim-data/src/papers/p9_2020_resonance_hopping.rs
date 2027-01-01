//! Film export for `p9-2020-resonance-hopping`: the numbers its scene and ledger entry draw.
//!
//! The graded number is the paper's Neptune-scattering spread Δa/a after 500
//! orbits at a = 500 AU, q = 50 AU (Sect. 3.2: 0.008, Fig. 6 lower panel),
//! from the crate's rerun of that experiment with the four giant planets.
//! The run takes a few minutes, so it is archived in
//! `data/p9-2020-resonance-hopping/`.

use crate::archive;
use crate::comparison::Comparison;
use p9_2020_resonance_hopping::classification::{
    Class, ResonanceLandscape, classify, resonance_half_width, resonance_overlap_k,
};
use p9_2020_resonance_hopping::population::{
    class_fractions, default_landscape, default_m_p9_solar, synthetic_population,
};
use p9_2020_resonance_hopping::published::{A_P9_AU, E_P9};
use p9_2020_resonance_hopping::scattering::{ScatteringRun, relative_spread};
use p9_core::analysis::resonance::{critical_perihelion, neptune_diffusion_coefficient};
use p9_core::constants::EARTH_MASS_SOLAR;
use rand::{Rng, SeedableRng};
use serde_json::{Value, json};

const A_MIN: f64 = 150.0;
const A_MAX: f64 = 499.0;
/// The crate's labelled O(1) pendulum-width constant (its test value).
const WIDTH_COEFF: f64 = 1.2;
/// Perihelion range of the synthetic population (AU), the crate's test range.
const Q_MIN: f64 = 30.0;
const Q_MAX: f64 = 120.0;
/// Perihelia at which Neptune's kicks are evaluated (AU).
const Q_KICKS: [f64; 3] = [30.0, 33.0, 36.0];
const N_BINS: usize = 7;
/// Random walk under Neptune's kicks: perihelion (AU), step (yr), steps.
const WALK_Q: f64 = 33.0;
const WALK_DT_YR: f64 = 5_000.0;
const WALK_STEPS: usize = 600;

/// The archived scattering experiment.
const ARCHIVE: &str = include_str!("../../data/p9-2020-resonance-hopping/scattering_a500_q50.json");
/// The paper's configuration (Sect. 3.2): a = 500 AU, q = 50 AU, one hundred
/// particles, five hundred orbits; Δa/a = 0.008 in the text.
const SCATTER_A: f64 = 500.0;
const SCATTER_Q: f64 = 50.0;
const SCATTER_N: usize = 100;
const SCATTER_ORBITS: f64 = 500.0;
/// WHM step (days), under Jupiter's period / 20.
const SCATTER_DT_DAYS: f64 = 200.0;
const PUBLISHED_SPREAD: f64 = 0.008;
/// Bootstrap resamples and seed for the interval on the spread.
const N_BOOT: usize = 2000;
const BOOT_SEED: u64 = 1;

/// The spread, its 95% percentile bootstrap interval over particles, and the
/// grade of the paper's 0.008 against that interval.
fn scattering_section() -> Value {
    let run: ScatteringRun = archive::result(ARCHIVE);
    // The archive is the paper's configuration.
    assert_eq!(
        (run.a0_au, run.q0_au, run.n_orbits, run.dt_days),
        (SCATTER_A, SCATTER_Q, SCATTER_ORBITS, SCATTER_DT_DAYS)
    );
    assert_eq!(run.delta_a_au.len() + run.n_removed, SCATTER_N);
    let spread = run.relative_spread();
    let n = run.delta_a_au.len();
    let mut rng = rand::rngs::StdRng::seed_from_u64(BOOT_SEED);
    let mut draws: Vec<f64> = (0..N_BOOT)
        .map(|_| {
            let sample: Vec<f64> = (0..n)
                .map(|_| run.delta_a_au[rng.gen_range(0..n)])
                .collect();
            relative_spread(&sample, run.a0_au)
        })
        .collect();
    draws.sort_by(f64::total_cmp);
    let pick = |p: f64| draws[(p * (N_BOOT - 1) as f64).round() as usize];
    let (lo, hi) = (pick(0.025), pick(0.975));
    let inside = (lo..=hi).contains(&PUBLISHED_SPREAD);
    let note = format!(
        "the paper's {PUBLISHED_SPREAD} lies {} our 95% bootstrap interval {lo:.4}-{hi:.4} \
         ({n} particles, a = 500 AU, q = 50 AU, 500 orbits, four giant planets; \
         barycentric a, heliocentric a gives {:.3})",
        if inside { "inside" } else { "outside" },
        run.relative_spread_helio(),
    );
    let comparison = Comparison::Interval {
        lower: lo,
        upper: hi,
    }
    .evaluate(PUBLISHED_SPREAD, &note);
    json!({
        "a_au": run.a0_au,
        "q_au": run.q0_au,
        "n_orbits": run.n_orbits,
        "n_particles": n,
        "n_removed": run.n_removed,
        "dt_days": run.dt_days,
        "delta_a_au": run.delta_a_au,
        "spread": spread,
        "spread_ci95": [lo, hi],
        "delta_a_helio_au": run.delta_a_helio_au,
        "spread_helio": run.relative_spread_helio(),
        "published": PUBLISHED_SPREAD,
        "comparison": comparison,
    })
}

fn class_name(c: Class) -> &'static str {
    match c {
        Class::Resonant => "resonant",
        Class::Hopping => "hopping",
        Class::NonResonant => "non_resonant",
    }
}

pub fn export() -> Value {
    let landscape: ResonanceLandscape = default_landscape(A_MIN, A_MAX);
    let m9 = default_m_p9_solar();
    let population = synthetic_population(2020, 6000, A_MIN, A_MAX, Q_MIN, Q_MAX);
    let all = class_fractions(&population, &landscape, m9, WIDTH_COEFF);

    // Class fractions in equal-width semi-major-axis bins.
    let width = (A_MAX - A_MIN) / N_BINS as f64;
    let bins: Vec<Value> = (0..N_BINS)
        .map(|k| {
            let (lo, hi) = (A_MIN + k as f64 * width, A_MIN + (k + 1) as f64 * width);
            let members: Vec<_> = population
                .iter()
                .copied()
                .filter(|t| t.a >= lo && t.a < hi)
                .collect();
            let f = class_fractions(&members, &landscape, m9, WIDTH_COEFF);
            json!({
                "a_lo": lo,
                "a_hi": hi,
                "n": f.n,
                "resonant": f.resonant,
                "hopping": f.hopping,
                "non_resonant": f.non_resonant,
            })
        })
        .collect();

    // A thinned view of the classified population for the (a, q) panel.
    let sample: Vec<Value> = population
        .iter()
        .take(700)
        .map(|t| {
            let c = classify(&landscape, t.a, t.e, m9, WIDTH_COEFF);
            json!({"a_au": t.a, "q_au": t.a * (1.0 - t.e), "class": class_name(c.class)})
        })
        .collect();

    // The low-order commensurabilities with their libration widths at the
    // eccentricity of a q = 40 AU orbit.
    let simple: Vec<Value> = landscape
        .simple
        .iter()
        .map(|&(mmr, a_res)| {
            let e = 1.0 - 40.0 / a_res;
            json!({
                "label": format!("{}:{}", mmr.p, mmr.q),
                "a_au": a_res,
                "half_width_au": resonance_half_width(a_res, mmr, e, m9, WIDTH_COEFF),
            })
        })
        .collect();

    // Overlap of neighbouring Planet Nine resonances along the belt.
    let a_grid: Vec<f64> = (0..=349).map(|k| A_MIN + k as f64).collect();
    let overlap: Vec<Option<f64>> = a_grid
        .iter()
        .map(|&a| resonance_overlap_k(&landscape, a, 1.0 - 40.0 / a, m9, WIDTH_COEFF))
        .collect();

    let median_spacing = {
        let mut gaps: Vec<f64> = landscape
            .simple
            .windows(2)
            .map(|w| w[1].1 - w[0].1)
            .collect();
        gaps.sort_by(|a, b| a.partial_cmp(b).unwrap());
        gaps[gaps.len() / 2]
    };

    // Neptune's kicks: the time for the semi-major-axis random walk to cover
    // the spacing of the low-order Planet Nine resonances, from the Batygin,
    // Mardling & Nesvorný (2021) diffusion coefficient. That coefficient holds
    // inside Neptune's chaotic layer, q < q_crit(a), so the smallest
    // semi-major axis at which it applies is exported with it.
    let kicks: Vec<Value> = Q_KICKS
        .iter()
        .map(|&q| {
            let d = neptune_diffusion_coefficient(q);
            let a_valid = (150..=1500)
                .map(|a| a as f64)
                .find(|&a| critical_perihelion(a) >= q);
            json!({
                "q_au": q,
                "d_au2_per_yr": d,
                "crossing_time_myr": median_spacing * median_spacing / d / 1.0e6,
                "applies_beyond_a_au": a_valid,
            })
        })
        .collect();

    // One random walk in semi-major axis under Neptune's kicks at q = 33 AU,
    // started on the 3:2 resonance with Planet Nine: steps of √(D dt), since
    // Batygin, Mardling & Nesvorný define D_a = ⟨Δa²⟩/t (their D_a is
    // (Δa/2)²/τ_L, with no factor of 2).
    let d_walk = neptune_diffusion_coefficient(WALK_Q);
    let a_start = landscape.simple.iter().map(|&(_, a)| a).fold(0.0, f64::max);
    let mut rng = rand::rngs::StdRng::seed_from_u64(2234);
    let step = (d_walk * WALK_DT_YR).sqrt();
    let mut a_walk = vec![a_start];
    for _ in 0..WALK_STEPS {
        let last = *a_walk.last().unwrap();
        let kick: f64 = if rng.gen_bool(0.5) { step } else { -step };
        a_walk.push((last + kick).clamp(A_MIN, A_MAX));
    }
    let walk = json!({
        "q_au": WALK_Q,
        "dt_myr": WALK_DT_YR / 1.0e6,
        "a_au": a_walk,
        "labels": a_walk
            .iter()
            .map(|&a| {
                let c = classify(&landscape, a, 1.0 - WALK_Q / a, m9, WIDTH_COEFF);
                class_name(c.class)
            })
            .collect::<Vec<_>>(),
    });

    let scattering = scattering_section();
    json!({
        "spread_500_q50": scattering["spread"],
        "published_spread_500_q50": PUBLISHED_SPREAD,
        "comparison": scattering["comparison"],
        "scattering": scattering,
        "p9": {"mass_earth": m9 / EARTH_MASS_SOLAR, "a_au": A_P9_AU, "e": E_P9},
        "walk": walk,
        "a_range_au": [A_MIN, A_MAX],
        "q_range_au": [Q_MIN, Q_MAX],
        "n_population": all.n,
        "resonant": all.resonant,
        "hopping": all.hopping,
        "non_resonant": all.non_resonant,
        "bins": bins,
        "sample": sample,
        "simple_resonances": simple,
        "n_spectrum": landscape.spectrum.len(),
        "overlap": {"a_au": a_grid, "k": overlap},
        "kicks": kicks,
        "kick_crossing_time_myr": kicks[1]["crossing_time_myr"],
        "median_simple_spacing_au": median_spacing,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::archive::regenerate::{Spec, check_or_write};
    use p9_2020_resonance_hopping::scattering::neptune_scattering;

    #[test]
    fn export_reads_the_archive() {
        let d = export();
        assert_eq!(d["scattering"]["n_particles"], SCATTER_N);
        assert!(d["comparison"]["within"].is_boolean());
    }

    /// Rerun the 100-particle, 500-orbit scattering experiment and compare it
    /// with the archive. Particles run in fixed chunks collected in order, so
    /// the comparison is exact.
    #[test]
    #[ignore = "integrates 100 particles and the four giants for 5.6 Myr, a few minutes"]
    fn regenerate_scattering_archive() {
        let spec = Spec {
            paper_crate: "p9-2020-resonance-hopping",
            file: "scattering_a500_q50.json",
            test: "papers::p9_2020_resonance_hopping::tests::regenerate_scattering_archive",
            inputs: json!({"call": "scattering::neptune_scattering", "a_au": SCATTER_A,
                           "q_au": SCATTER_Q, "n_particles": SCATTER_N,
                           "n_orbits": SCATTER_ORBITS, "dt_days": SCATTER_DT_DAYS,
                           "planets": "giant_planets_j2000"}),
            crate_pool_threads: None,
            count_tolerance: 0,
        };
        check_or_write(spec, ARCHIVE, || {
            let run = neptune_scattering(
                SCATTER_A,
                SCATTER_Q,
                SCATTER_N,
                SCATTER_ORBITS,
                SCATTER_DT_DAYS,
            );
            serde_json::to_value(run).expect("serialises")
        });
    }
}
