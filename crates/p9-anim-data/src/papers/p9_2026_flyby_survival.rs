//! Dahlen, Edelman & Martin (2026), arXiv:2611.41595: the crate's headline
//! `Setup::AUTHOR_CODE`, the stellar sampling read from the first author's
//! public repository (Salpeter 0.1–3 M☉, Rayleigh σ = 21 km/s truncated to
//! 10–140 km/s, the aiming cone) run with the paper's stated 60,000 yr
//! schedule and |Δe| ≥ 0.05 criterion, chosen by the crate for its
//! provenance. The closed forms (Table 1, Γ and Eq. 10) are computed here
//! over `Population::AUTHOR_CODE`.
//!
//! The ensemble is the paper's full 1,050,040 flybys: at this population a
//! 20,000-flyby sample has only about 50 ejections. Its tallies (about
//! 15 minutes at four threads) are archived in
//! `data/p9-2026-flyby-survival/author_code_1050040.json` (see
//! [`crate::archive`]); every rate and share below is derived from them
//! here. The archive must agree, to the crate's own ±3-count allowance,
//! with the full-scale counts the crate records (`AUTHOR` in
//! `crates/p9-2026-flyby-survival/tests/headline.rs`, asserted by its
//! ignored `paper_scale_author_code`), restated in [`PINNED`].
//!
//! Two labelled asides use counts the crate records from its other
//! full-scale runs (same file): the assumed population the film used
//! before the repository was found (`STATED`), and the repository snapshot
//! as it stands against its own notebook (`SNAPSHOT`, `NOTEBOOK_CLASSES`).

use p9_2026_flyby_survival::analytic::{
    cross_section_rate_per_yr, expected_flybys_within, implied_speed_kms, p_at_least_one,
};
use p9_2026_flyby_survival::sampling::Population;
use p9_2026_flyby_survival::simulation::{EnsembleSummary, FIG3_BINS};
use p9_2026_flyby_survival::{AGE_YR, ANALYTIC_A_AU, B_MAX_AU, PAPER_N_RUNS, SNAPSHOT_N_RUNS};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::archive;

/// The crate tests' seed.
const SEED: u64 = 20_261_130;
const ARCHIVE: &str = include_str!("../../data/p9-2026-flyby-survival/author_code_1050040.json");

/// Published counts out of [`PAPER_N_RUNS`] (Sect. 3.1, Tables 2 and 3).
const PUBLISHED_EJECTED: f64 = 2756.0;
const PUBLISHED_CLEAN: f64 = 1848.0;
const PUBLISHED_MESSY: f64 = 908.0;
/// Table 2: clean (P9-type) ejections and non-ejecting flybys inside the
/// Eq. 6 cross section.
const PUBLISHED_CROSS_P9: f64 = 1097.0;
const PUBLISHED_CROSS_NO_IMPACT: f64 = 3830.0;
/// Γ (yr⁻¹) and P (Eq. 10), Sect. 3.2.
const PUBLISHED_GAMMA: f64 = 6.12e-13;
const PUBLISHED_P_EQ10: f64 = 0.00275;

/// Full-scale counts of `Setup::AUTHOR_CODE` recorded by the crate:
/// `AUTHOR` in `crates/p9-2026-flyby-survival/tests/headline.rs`, asserted
/// by its ignored `paper_scale_author_code` (1,050,040 flybys, seed
/// 20261130). (ejected, clean, messy, P9, Solar, Hybrid, cross-no-impact,
/// messy sunward, messy beyond 200 AU, clean both, clean resonance broken,
/// messy Sun-only, label changed.)
#[cfg(test)]
const PINNED: [usize; 13] = [
    2680, 1770, 910, 1243, 489, 38, 3017, 894, 841, 522, 281, 870, 214,
];
/// That file's ±3-count allowance: "separately compiled binaries have
/// flipped one or two borderline runs at the last-bit level".
#[cfg(test)]
const PINNED_TOLERANCE: usize = 3;

/// Ejections of the ASSUMED `Population::STATED` (Salpeter 0.1–10 M☉,
/// untruncated speeds), 1,050,040 flybys: `STATED.ejected` in the same
/// file (`paper_scale_stated_population`).
const STATED_EJECTED: f64 = 7582.0;
/// `Setup::AUTHOR_CODE_SNAPSHOT` over the notebook's 1,024,985 runs: clean
/// ejections that also pass the repository's resonance test,
/// `SNAPSHOT.clean − SNAPSHOT.clean_resonance_broken` = 889 − 84 in the same
/// file; and the notebook's own count, `NOTEBOOK_CLASSES[0]`
/// (`dataParser.ipynb`, cell 10).
const SNAPSHOT_CLEAN: f64 = 805.0;
const NOTEBOOK_CLEAN: f64 = 850.0;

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
    n_planets_integrated: usize,
    n_known_perturbed: usize,
    n_resonance_only: usize,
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
            n_planets_integrated: s.n_planets_integrated,
            n_known_perturbed: s.n_known_perturbed,
            n_resonance_only: s.n_resonance_only,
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
            n_planets_integrated: self.n_planets_integrated,
            n_known_perturbed: self.n_known_perturbed,
            n_resonance_only: self.n_resonance_only,
            fig3_runs: bins(self.fig3_runs),
            fig3_ejected: bins(self.fig3_ejected),
            fig3_clean: bins(self.fig3_clean),
            ejections: Vec::new(),
        }
    }
}

/// The counts of `s` in the order of [`PINNED`].
#[cfg(test)]
fn pinned_order(s: &EnsembleSummary) -> [usize; 13] {
    [
        s.n_ejected(),
        s.n_clean,
        s.n_messy,
        s.n_p9,
        s.n_solar,
        s.n_hybrid,
        s.n_cross_no_impact,
        s.n_messy_closer_to_sun,
        s.n_messy_beyond_200,
        s.n_clean_sunward_and_beyond_200,
        s.n_clean_resonance_broken,
        s.n_messy_sun_only,
        s.n_label_changed,
    ]
}

/// Binomial 1σ of a fraction `p` measured on `n` trials.
fn sigma(p: f64, n: f64) -> f64 {
    (p * (1.0 - p) / n).sqrt()
}

/// Our fraction `k/n` against the published `kp/np`: the ratio, and the
/// difference in units of the two samples' combined binomial 1σ. The
/// crate calls a number reproduced when that is under 3.
fn rate(label: &str, k: f64, n: f64, kp: f64, np: f64) -> Value {
    let (ours, published) = (k / n, kp / np);
    let sd = sigma(ours, n).hypot(sigma(published, np));
    json!({"label":label,"ours":ours,"k":k,"n":n,"sigma":sigma(ours, n),
           "published":published,"published_k":kp,"published_n":np,
           "ratio":ours / published,"n_sigma":(ours - published) / sd,
           "reproduced":((ours - published) / sd).abs() < 3.0})
}

pub fn export() -> Value {
    let author = Population::AUTHOR_CODE;
    let s = archive::result::<Tallies>(ARCHIVE).summary();
    assert_eq!(s.n_runs, PAPER_N_RUNS, "archive holds the full-scale run");
    let n = s.n_runs as f64;
    let np = PAPER_N_RUNS as f64;
    let n_ej = s.n_ejected() as f64;
    let n_clean = s.n_clean as f64;
    let n_cross = (s.n_p9 + s.n_cross_no_impact) as f64;
    let published_cross = PUBLISHED_CROSS_P9 + PUBLISHED_CROSS_NO_IMPACT;
    // Sect. 3.1 rates; Table 2 cross-section share (stars and geometry only).
    let rates = vec![
        rate("ejection rate", n_ej, n, PUBLISHED_EJECTED, np),
        rate("clean ejection rate", n_clean, n, PUBLISHED_CLEAN, np),
        rate("through the cross section", n_cross, n, published_cross, np),
    ];
    // Shares; the Sect. 3.2 percentages are turned into counts of the
    // published totals, as in the crate's tests.
    let shares = vec![
        rate(
            "messy share",
            s.n_messy as f64,
            n_ej,
            PUBLISHED_MESSY,
            PUBLISHED_EJECTED,
        ),
        rate(
            "messy, closer to the Sun",
            s.n_messy_closer_to_sun as f64,
            s.n_messy as f64,
            0.985 * PUBLISHED_MESSY,
            PUBLISHED_MESSY,
        ),
        rate(
            "clean, sunward and far",
            s.n_clean_sunward_and_beyond_200 as f64,
            n_clean,
            0.319 * PUBLISHED_CLEAN,
            PUBLISHED_CLEAN,
        ),
        rate(
            "cross-section success",
            s.n_p9 as f64,
            n_cross,
            PUBLISHED_CROSS_P9,
            published_cross,
        ),
        rate(
            "P9-type clean ejections",
            s.n_p9 as f64,
            n_clean,
            PUBLISHED_CROSS_P9,
            PUBLISHED_CLEAN,
        ),
        rate(
            "Solar-type clean ejections",
            s.n_solar as f64,
            n_clean,
            596.0,
            PUBLISHED_CLEAN,
        ),
        rate(
            "Hybrid-type clean ejections",
            s.n_hybrid as f64,
            n_clean,
            155.0,
            PUBLISHED_CLEAN,
        ),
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
        let n = expected_flybys_within(d, &author);
        json!({"d_au":d,"ours":n,"published":published,"ratio":n/published})
    })
    .collect();
    let gamma = cross_section_rate_per_yr(ANALYTIC_A_AU, &author);
    let gamma_stated = cross_section_rate_per_yr(ANALYTIC_A_AU, &Population::STATED);
    let n1000 = expected_flybys_within(B_MAX_AU, &author);
    let ej = n_ej / n;
    let published_ej = PUBLISHED_EJECTED / np;
    let stated_ej = STATED_EJECTED / np;
    let snapshot_n = SNAPSHOT_N_RUNS as f64;
    let population = json!({"label":"read from the first author's code",
        "sigma_kms":author.sigma_kms,"m_min":author.m_min,"m_max":author.m_max,
        "v_min_kms":author.v_min_kms,"v_max_kms":author.v_max_kms});
    let assumed_stated = json!({
        "label":"ASSUMED earlier, not the paper's: Salpeter 0.1–10 solar masses, untruncated speeds",
        "m_max":Population::STATED.m_max,"n_ejected":STATED_EJECTED,"ejection_rate":stated_ej,
        "ejection_ratio":stated_ej / published_ej,"gamma_ratio":gamma_stated / PUBLISHED_GAMMA
    });
    let snapshot = json!({
        "label":"the author's repository snapshot as it stands (15,000 yr runs, 10% criterion)",
        "n_runs":SNAPSHOT_N_RUNS,"clean":SNAPSHOT_CLEAN,"notebook_clean":NOTEBOOK_CLEAN,
        "ratio":SNAPSHOT_CLEAN / NOTEBOOK_CLEAN,
        "clean_rate_ratio_to_paper":(SNAPSHOT_CLEAN / snapshot_n) / (PUBLISHED_CLEAN / np)
    });
    json!({
        "n_flybys":s.n_runs,"paper_n_flybys":PAPER_N_RUNS,"seed":SEED,
        "n_ejected":s.n_ejected(),"n_clean":s.n_clean,"n_messy":s.n_messy,
        "n_clean_resonance_broken":s.n_clean_resonance_broken,
        "clean_resonance_broken_frac":s.n_clean_resonance_broken as f64 / n_clean,
        "published_clean_resonance_broken":0,
        "ejection_rate":ej,"ejection_rate_sigma":sigma(ej, n),
        // The crate's reproduction test: 3σ of the two samples' combined
        // counting error (ours and the paper's, both 1,050,040 flybys).
        "ejection_rate_tol_3sigma":3.0 * sigma(ej, n).hypot(sigma(PUBLISHED_EJECTED / np, np)),
        "published_ejection_rate":published_ej,"ejection_ratio":ej / published_ej,
        "clean_rate":n_clean / n,"published_clean_rate":PUBLISHED_CLEAN / np,
        "messy_share":s.n_messy as f64 / n_ej,
        "published_messy_share":PUBLISHED_MESSY / PUBLISHED_EJECTED,
        "rates":rates,"shares":shares,
        "fig3":fig3,"fig3_published":fig3_published,
        "table1":table1,"implied_speed_kms":implied_speed_kms(1000.0, 1.69),
        "mean_speed_kms":author.speed_moment(1),
        "n_within_1000_au":n1000,"published_n_within_1000_au":1.69,
        "gamma_per_yr":gamma,"published_gamma_per_yr":PUBLISHED_GAMMA,
        "gamma_ratio":gamma / PUBLISHED_GAMMA,
        "p_ejection_eq10":p_at_least_one(gamma * AGE_YR),"published_p_ejection_eq10":PUBLISHED_P_EQ10,
        "lifetime_p_ejection":n1000 * ej,
        "population":population,"assumed_stated":assumed_stated,"snapshot":snapshot,
        "scope":"the paper's 1,050,040 flybys, sampling read from the first author's code"
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::archive::regenerate::{Spec, check_or_write};
    use p9_2026_flyby_survival::simulation::{Setup, run_ensemble_with};

    #[test]
    fn export_reads_the_archive() {
        assert_eq!(export()["n_flybys"], PAPER_N_RUNS);
    }

    /// The archive agrees with the full-scale counts the crate records.
    #[test]
    fn archive_matches_the_crates_recorded_counts() {
        let s = archive::result::<Tallies>(ARCHIVE).summary();
        for (k, (got, want)) in pinned_order(&s).iter().zip(PINNED).enumerate() {
            assert!(
                got.abs_diff(want) <= PINNED_TOLERANCE,
                "count {k}: archive {got}, crate records {want}"
            );
        }
    }

    /// Rerun the full 1,050,040-flyby headline ensemble and compare its
    /// tallies with the archive, to the crate's ±3 counts (borderline runs
    /// can flip at the last bit between separately compiled binaries); the
    /// archive is in turn tied to the crate's recorded counts by
    /// `archive_matches_the_crates_recorded_counts`.
    #[test]
    #[ignore = "reruns the archived 1,050,040-flyby ensemble, about 15 minutes at 4 threads"]
    fn regenerate_ensemble_archive() {
        let author = Population::AUTHOR_CODE;
        let spec = Spec {
            paper_crate: "p9-2026-flyby-survival",
            file: "author_code_1050040.json",
            test: "papers::p9_2026_flyby_survival::tests::regenerate_ensemble_archive",
            inputs: json!({"call":"simulation::run_ensemble_with(1050040, 20261130, &Setup::AUTHOR_CODE)",
                           "n_flybys":PAPER_N_RUNS,"seed":SEED,
                           "population":{"sigma_kms":author.sigma_kms,"m_min":author.m_min,
                                         "m_max":author.m_max,"v_min_kms":author.v_min_kms,
                                         "v_max_kms":author.v_max_kms},
                           "crate_recorded_counts":"AUTHOR in crates/p9-2026-flyby-survival/tests/headline.rs"}),
            crate_pool_threads: None,
            count_tolerance: PINNED_TOLERANCE as u64,
        };
        check_or_write(spec, ARCHIVE, || {
            let s = run_ensemble_with(PAPER_N_RUNS, SEED, &Setup::AUTHOR_CODE);
            serde_json::to_value(Tallies::of(&s)).expect("serialises")
        });
    }
}
