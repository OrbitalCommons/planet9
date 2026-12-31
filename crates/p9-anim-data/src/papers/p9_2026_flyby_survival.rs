//! Dahlen, Edelman & Martin (2026), arXiv:2611.41595: a reduced flyby
//! ensemble of the paper's STATED population (Rayleigh σ = 21 km/s, Salpeter
//! 0.1–10 M☉), the crate's default 20,000-flyby sample, plus the
//! closed-form Table 1 and Eq. 10 numbers. The crate's 1,050,040-flyby run
//! takes about an hour and is not repeated here; the crate's tests check
//! this sample against it within counting noise. The inferred 1 M☉-capped
//! population is exported only as a labelled closed-form aside, never as the
//! result.
//!
//! The 20,000-flyby ensemble (about a minute at four threads) is archived as
//! its integer tallies in `data/p9-2026-flyby-survival/stated_20000.json`
//! (see [`crate::archive`]); every rate below is derived from them here.

use p9_2026_flyby_survival::analytic::{
    cross_section_rate_per_yr, expected_flybys_within, implied_speed_kms, p_at_least_one,
};
use p9_2026_flyby_survival::sampling::Population;
use p9_2026_flyby_survival::simulation::{EnsembleSummary, FIG3_BINS};
use p9_2026_flyby_survival::{AGE_YR, ANALYTIC_A_AU, B_MAX_AU, PAPER_N_RUNS};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::archive;

/// Flybys in the reduced sample, and the crate tests' seed.
const N_FLYBYS: usize = 20_000;
const SEED: u64 = 20_261_130;
const ARCHIVE: &str = include_str!("../../data/p9-2026-flyby-survival/stated_20000.json");

/// The ensemble's tallies, as archived: every count of the crate's
/// `EnsembleSummary` except the per-ejection records, which the export
/// does not use.
#[derive(Serialize, Deserialize)]
struct Tallies {
    n_runs: usize,
    n_clean: usize,
    n_messy: usize,
    n_p9: usize,
    n_solar: usize,
    n_hybrid: usize,
    n_cross_no_impact: usize,
    n_messy_in_cross: usize,
    n_messy_closer_to_sun: usize,
    n_messy_beyond_200: usize,
    n_clean_sunward_and_beyond_200: usize,
    n_clean_resonance_broken: usize,
    n_messy_sun_only: usize,
    n_label_changed: usize,
    fig3_runs: Vec<u32>,
    fig3_ejected: Vec<u32>,
    fig3_clean: Vec<u32>,
}

impl Tallies {
    #[cfg(test)]
    fn of(s: &EnsembleSummary) -> Self {
        Self {
            n_runs: s.n_runs,
            n_clean: s.n_clean,
            n_messy: s.n_messy,
            n_p9: s.n_p9,
            n_solar: s.n_solar,
            n_hybrid: s.n_hybrid,
            n_cross_no_impact: s.n_cross_no_impact,
            n_messy_in_cross: s.n_messy_in_cross,
            n_messy_closer_to_sun: s.n_messy_closer_to_sun,
            n_messy_beyond_200: s.n_messy_beyond_200,
            n_clean_sunward_and_beyond_200: s.n_clean_sunward_and_beyond_200,
            n_clean_resonance_broken: s.n_clean_resonance_broken,
            n_messy_sun_only: s.n_messy_sun_only,
            n_label_changed: s.n_label_changed,
            fig3_runs: s.fig3_runs.to_vec(),
            fig3_ejected: s.fig3_ejected.to_vec(),
            fig3_clean: s.fig3_clean.to_vec(),
        }
    }

    fn summary(self) -> EnsembleSummary {
        let bins = |v: Vec<u32>| -> [u32; FIG3_BINS] { v.try_into().expect("FIG3_BINS bins") };
        EnsembleSummary {
            n_runs: self.n_runs,
            n_clean: self.n_clean,
            n_messy: self.n_messy,
            n_p9: self.n_p9,
            n_solar: self.n_solar,
            n_hybrid: self.n_hybrid,
            n_cross_no_impact: self.n_cross_no_impact,
            n_messy_in_cross: self.n_messy_in_cross,
            n_messy_closer_to_sun: self.n_messy_closer_to_sun,
            n_messy_beyond_200: self.n_messy_beyond_200,
            n_clean_sunward_and_beyond_200: self.n_clean_sunward_and_beyond_200,
            n_clean_resonance_broken: self.n_clean_resonance_broken,
            n_messy_sun_only: self.n_messy_sun_only,
            n_label_changed: self.n_label_changed,
            fig3_runs: bins(self.fig3_runs),
            fig3_ejected: bins(self.fig3_ejected),
            fig3_clean: bins(self.fig3_clean),
            ejections: Vec::new(),
        }
    }
}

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
    let s = archive::result::<Tallies>(ARCHIVE).summary();
    assert_eq!(s.n_runs, N_FLYBYS, "archive holds the 20,000-flyby sample");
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::archive::regenerate::{Spec, check_or_write};
    use p9_2026_flyby_survival::simulation::run_ensemble;

    #[test]
    fn export_reads_the_archive() {
        assert_eq!(export()["n_flybys"], N_FLYBYS);
    }

    /// Rerun the 20,000-flyby ensemble and compare its tallies with the
    /// archive. Integer counts of independently seeded flybys: exact.
    #[test]
    #[ignore = "reruns the archived 20,000-flyby ensemble, about a minute"]
    fn regenerate_ensemble_archive() {
        let stated = Population::STATED;
        let spec = Spec {
            paper_crate: "p9-2026-flyby-survival",
            file: "stated_20000.json",
            test: "papers::p9_2026_flyby_survival::tests::regenerate_ensemble_archive",
            inputs: json!({"call":"simulation::run_ensemble(20000, 20261130, &Population::STATED)",
                           "n_flybys":N_FLYBYS,"seed":SEED,
                           "population":{"sigma_kms":stated.sigma_kms,"m_min":stated.m_min,
                                         "m_max":stated.m_max}}),
            crate_pool_threads: None,
        };
        check_or_write(spec, ARCHIVE, || {
            let s = run_ensemble(N_FLYBYS, SEED, &stated);
            serde_json::to_value(Tallies::of(&s)).expect("serialises")
        });
    }
}
