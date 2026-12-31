//! Dahlen, Edelman & Martin (2026), arXiv:2611.41595: a reduced flyby
//! ensemble of the paper's STATED population (Rayleigh σ = 21 km/s, Salpeter
//! 0.1–10 M☉), the crate's default 20,000-flyby sample (about a minute at
//! four threads), plus the closed-form Table 1 and Eq. 10 numbers. The
//! crate's 1,050,040-flyby run takes about an hour and is not repeated here;
//! the crate's tests check this sample against it within counting noise.
//! The inferred 1 M☉-capped population is exported only as a labelled
//! closed-form aside, never as the result.

use p9_2026_flyby_survival::analytic::{
    cross_section_rate_per_yr, expected_flybys_within, implied_speed_kms, p_at_least_one,
};
use p9_2026_flyby_survival::sampling::Population;
use p9_2026_flyby_survival::simulation::run_ensemble;
use p9_2026_flyby_survival::{AGE_YR, ANALYTIC_A_AU, B_MAX_AU, PAPER_N_RUNS};
use serde_json::{Value, json};

/// Flybys in the reduced sample, and the crate tests' seed.
const N_FLYBYS: usize = 20_000;
const SEED: u64 = 20_261_130;

/// Binomial 1σ of a fraction `p` measured on `n` trials.
fn sigma(p: f64, n: usize) -> f64 {
    (p * (1.0 - p) / n as f64).sqrt()
}

/// A fraction measured on `n` trials, with its counting error and the
/// published value it is compared with.
fn rate(label: &str, ours: f64, n: usize, published: f64) -> Value {
    json!({"label":label,"ours":ours,"sigma":sigma(ours,n),"n":n,
           "published":published,"ratio":ours/published})
}

pub fn export() -> Value {
    let stated = Population::STATED;
    let s = run_ensemble(N_FLYBYS, SEED, &stated);
    let n_ej = s.n_ejected();
    let (p9, solar, hybrid) = s.subtype_fractions();
    let n_cross = s.n_p9 + s.n_cross_no_impact;
    // Published: Sect. 3.1 (2,756 and 1,848 of 1,050,040 flybys; 908 messy),
    // Sect. 3.2 (98.5% sunward, 31.9% clean sunward and far), Tables 2 and 3.
    let rates = vec![
        rate(
            "ejection rate",
            s.ejection_rate(),
            s.n_runs,
            2756.0 / PAPER_N_RUNS as f64,
        ),
        rate(
            "clean ejection rate",
            s.clean_rate(),
            s.n_runs,
            1848.0 / PAPER_N_RUNS as f64,
        ),
        // Table 2: (3,830 + 1,097) non-messy flybys inside the Eq. 6 cross
        // section. Depends only on the sampled stars and geometry.
        rate(
            "through the cross section",
            s.clean_cross_fraction(),
            s.n_runs,
            4927.0 / PAPER_N_RUNS as f64,
        ),
    ];
    let shares = vec![
        rate("messy share", s.messy_fraction(), n_ej, 908.0 / 2756.0),
        rate(
            "messy, closer to the Sun",
            s.n_messy_closer_to_sun as f64 / s.n_messy as f64,
            s.n_messy,
            0.985,
        ),
        rate(
            "clean, sunward and far",
            s.n_clean_sunward_and_beyond_200 as f64 / s.n_clean as f64,
            s.n_clean,
            0.319,
        ),
        rate(
            "cross-section success",
            s.cross_section_success(),
            n_cross,
            1097.0 / 4927.0,
        ),
        rate("P9-type clean ejections", p9, s.n_clean, 0.594),
        rate("Solar-type clean ejections", solar, s.n_clean, 0.323),
        rate("Hybrid-type clean ejections", hybrid, s.n_clean, 0.084),
    ];
    // Fig. 3 in 100 AU bins; published values read off the figure at three bins.
    let fig3: Vec<Value> = s
        .fig3_curve(20)
        .iter()
        .map(|&(d, any, clean)| json!({"d_au":d,"ejected_pct":any,"clean_pct":clean}))
        .collect();
    let fig3_published = [(150.0, 1.7), (450.0, 0.4), (950.0, 0.12)]
        .map(|(d, pct)| json!({"d_au":d,"ejected_pct":pct}));
    let table1: Vec<Value> = [
        (50.0, 0.00423),
        (500.0, 0.423),
        (1000.0, 1.69),
        (5000.0, 42.3),
    ]
    .iter()
    .map(|&(d, published)| {
        let n = expected_flybys_within(d, &stated);
        json!({"d_au":d,"ours":n,"published":published,"ratio":n/published})
    })
    .collect();
    let gamma = cross_section_rate_per_yr(ANALYTIC_A_AU, &stated);
    let gamma_capped = cross_section_rate_per_yr(ANALYTIC_A_AU, &Population::CAPPED_1MSUN);
    let n1000 = expected_flybys_within(B_MAX_AU, &stated);
    let ej = s.ejection_rate();
    json!({
        "n_flybys":s.n_runs,"paper_n_flybys":PAPER_N_RUNS,"seed":SEED,
        "n_ejected":n_ej,"n_clean":s.n_clean,"n_messy":s.n_messy,
        "n_clean_resonance_broken":s.n_clean_resonance_broken,
        "ejection_rate":ej,"ejection_rate_sigma":sigma(ej,s.n_runs),
        "published_ejection_rate":2756.0 / PAPER_N_RUNS as f64,
        "ejection_ratio":ej / (2756.0 / PAPER_N_RUNS as f64),
        "rates":rates,"shares":shares,
        "fig3":fig3,"fig3_published":fig3_published,
        "table1":table1,"implied_speed_kms":implied_speed_kms(1000.0, 1.69),
        "mean_speed_kms":stated.speed_moment(1),
        "gamma_per_yr":gamma,"published_gamma_per_yr":6.12e-13,
        "p_ejection_eq10":p_at_least_one(gamma * AGE_YR),"published_p_ejection_eq10":0.00275,
        "lifetime_p_ejection":n1000 * ej,"n_within_1000_au":n1000,
        "population":{"sigma_kms":stated.sigma_kms,"m_min":stated.m_min,"m_max":stated.m_max},
        "inferred_capped":{
            "label":"INFERRED, not stated: Salpeter cut at 1 solar mass",
            "m_max":Population::CAPPED_1MSUN.m_max,
            "gamma_ratio":gamma_capped / 6.12e-13
        },
        "scope":"stated population, 20,000 of the paper's 1,050,040 flybys"
    })
}
