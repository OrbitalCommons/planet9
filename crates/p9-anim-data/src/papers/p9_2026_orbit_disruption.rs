//! Zeebe (2026), arXiv:2612.02363: the four Table 2 flyby ensembles at the
//! paper's 120 sequences per set, integrating every star with b < 2,500 AU
//! (the crate's default suite, under a minute), and Appendix C's HD 7977
//! passage with the Gaia DR3 geometry. The b < 10⁴ AU paper-scale cut and
//! the ten-times-larger sample are the crate's ignored tests and are not
//! repeated here.
//!
//! The four ensembles (about half a minute) are archived run by run in
//! `data/p9-2026-orbit-disruption/table2_120x4_b2500.json` (see
//! [`crate::archive`]) and rebuilt into the crate's `EnsembleResult`, so
//! every count and fraction below is the crate's own, derived here.

use p9_2026_orbit_disruption::ensemble::{
    CloseEncounter, EnsembleConfig, EnsembleResult, RunSummary,
};
use p9_2026_orbit_disruption::hd7977::{hd7977_shifts_rotated, largest_shift};
use p9_2026_orbit_disruption::reference::{
    DA9_MAX_AU, DA9_MIN_AU, F_SPAN, F_STAR_RECENT, HD7977_DA_AU, HD7977_DE, HD7977_DI_DEG, N_CE,
    N_EJECTED, N_RUNS,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::archive;

/// Flyby sequences per set (Section 2) and the default impact cut (AU).
const N_SEQUENCES: usize = 120;
const B_MAX_AU: f64 = 2_500.0;
const LABELS: [&str; 4] = ["G01-500", "G01-700", "H87-700", "R02-700"];
const ARCHIVE: &str = include_str!("../../data/p9-2026-orbit-disruption/table2_120x4_b2500.json");

/// The four sets' configurations, seeded as in the crate's headline tests
/// (one seed per set, so the sets draw independent geometries).
fn configs() -> [EnsembleConfig; 4] {
    let seeded = |k: u64, cfg: EnsembleConfig| EnsembleConfig {
        seed: cfg.seed + 1_000_003 * k,
        ..cfg
    };
    [
        seeded(0, EnsembleConfig::set_500(N_SEQUENCES, B_MAX_AU)),
        seeded(1, EnsembleConfig::set_700(N_SEQUENCES, B_MAX_AU)),
        seeded(2, EnsembleConfig::set_700(N_SEQUENCES, B_MAX_AU)),
        seeded(3, EnsembleConfig::set_700(N_SEQUENCES, B_MAX_AU)),
    ]
}

/// A close encounter, as archived (the crate's `CloseEncounter`).
#[derive(Serialize, Deserialize)]
struct Ce {
    run: usize,
    t_gyr: f64,
    mass_solar: f64,
    d9_au: f64,
    b_au: f64,
    v_kms: f64,
    impulse_ms: f64,
    theta_deg: f64,
    a_before_au: f64,
    da_au: f64,
    de: f64,
    di_deg: f64,
    /// `None` where the crate sets δ = ∞ because the passage left P9
    /// unbound (JSON has no infinity).
    delta_au: Option<f64>,
}

/// One flyby sequence, as archived (the crate's `RunSummary`).
#[derive(Serialize, Deserialize)]
struct Run {
    n_encounters: usize,
    close_encounters: Vec<Ce>,
    n_ce_heliocentric: usize,
    ejected: bool,
    discarded: bool,
    planet_crossing: bool,
    min_da_au: f64,
    max_da_au: f64,
    min_b_au: f64,
    final_a_au: f64,
    final_e: f64,
    final_i_deg: f64,
}

impl Run {
    #[cfg(test)]
    fn of(r: &RunSummary) -> Self {
        let ce = |c: &CloseEncounter| Ce {
            run: c.run,
            t_gyr: c.t_gyr,
            mass_solar: c.mass_solar,
            d9_au: c.d9_au,
            b_au: c.b_au,
            v_kms: c.v_kms,
            impulse_ms: c.impulse_ms,
            theta_deg: c.theta_deg,
            a_before_au: c.a_before_au,
            da_au: c.da_au,
            de: c.de,
            di_deg: c.di_deg,
            delta_au: c.delta_au.is_finite().then_some(c.delta_au),
        };
        Self {
            n_encounters: r.n_encounters,
            close_encounters: r.close_encounters.iter().map(ce).collect(),
            n_ce_heliocentric: r.n_ce_heliocentric,
            ejected: r.ejected,
            discarded: r.discarded,
            planet_crossing: r.planet_crossing,
            min_da_au: r.min_da_au,
            max_da_au: r.max_da_au,
            min_b_au: r.min_b_au,
            final_a_au: r.final_a_au,
            final_e: r.final_e,
            final_i_deg: r.final_i_deg,
        }
    }

    fn summary(self) -> RunSummary {
        let ce = |c: Ce| CloseEncounter {
            run: c.run,
            t_gyr: c.t_gyr,
            mass_solar: c.mass_solar,
            d9_au: c.d9_au,
            b_au: c.b_au,
            v_kms: c.v_kms,
            impulse_ms: c.impulse_ms,
            theta_deg: c.theta_deg,
            a_before_au: c.a_before_au,
            da_au: c.da_au,
            de: c.de,
            di_deg: c.di_deg,
            delta_au: c.delta_au.unwrap_or(f64::INFINITY),
        };
        RunSummary {
            n_encounters: self.n_encounters,
            close_encounters: self.close_encounters.into_iter().map(ce).collect(),
            n_ce_heliocentric: self.n_ce_heliocentric,
            ejected: self.ejected,
            discarded: self.discarded,
            planet_crossing: self.planet_crossing,
            min_da_au: self.min_da_au,
            max_da_au: self.max_da_au,
            min_b_au: self.min_b_au,
            final_a_au: self.final_a_au,
            final_e: self.final_e,
            final_i_deg: self.final_i_deg,
        }
    }
}

/// The four sets, rebuilt from the archive: `runs[set][sequence]`.
fn sets() -> [EnsembleResult; 4] {
    let mut runs: Vec<Vec<Run>> = archive::result(ARCHIVE);
    assert_eq!(runs.len(), 4, "archive holds the four Table 2 sets");
    configs().map(|config| {
        let runs: Vec<RunSummary> = runs.remove(0).into_iter().map(Run::summary).collect();
        assert_eq!(runs.len(), config.n_runs, "archive holds every sequence");
        EnsembleResult { config, runs }
    })
}

pub fn export() -> Value {
    let sets = sets();
    let rows: Vec<Value> = sets
        .iter()
        .enumerate()
        .map(|(k, r)| {
            // 1σ Poisson error of the difference of the two fractions.
            let sd = ((N_CE[k] as f64).sqrt() / N_RUNS as f64)
                .hypot((r.n_ce() as f64).sqrt() / r.n_kept() as f64);
            json!({
                "set":LABELS[k],"a9_au":r.config.orbit.a_au,
                "n_ce":r.n_ce(),"n_kept":r.n_kept(),"f":r.f_span(),
                "published_n_ce":N_CE[k],"published_n":N_RUNS,"published_f":F_SPAN[k],
                "ratio":r.f_span() / F_SPAN[k],"sigma_low":(F_SPAN[k] - r.f_span()) / sd,
                "n_ce_recent":r.n_ce_recent(),"f_star":r.f_star_recent(),
                "published_f_star":F_STAR_RECENT[k],
                "n_ejected":r.n_ejected(),"n_discarded":r.n_discarded(),
                "min_da_au":r.min_da_au(),"max_da_au":r.max_da_au()
            })
        })
        .collect();
    // Every close encounter: impact parameter and the δ shift, in units of
    // the initial a9 (the threshold is 10%).
    let encounters: Vec<Value> = sets
        .iter()
        .enumerate()
        .flat_map(|(k, r)| {
            let a9 = r.config.orbit.a_au;
            r.close_encounters().map(move |c| {
                json!({"set":LABELS[k],"b_au":c.b_au,"delta_frac":c.delta_au / a9,
                       "da_au":c.da_au,"t_gyr":c.t_gyr,"mass_solar":c.mass_solar})
            })
        })
        .collect();
    let ours: usize = sets.iter().map(|r| r.n_ce()).sum();
    let runs: usize = sets.iter().map(|r| r.n_kept()).sum();
    let published: usize = N_CE.iter().sum();
    let pooled = ours as f64 / runs as f64;
    let pooled_published = published as f64 / (4 * N_RUNS) as f64;
    let recent: usize = sets.iter().map(|r| r.n_ce_recent()).sum();
    let published_recent: f64 = F_STAR_RECENT.iter().map(|f| f * N_RUNS as f64).sum();
    let hd = largest_shift(&hd7977_shifts_rotated(0.0));
    json!({
        "sets":rows,"encounters":encounters,"threshold_frac":sets[0].config.threshold_frac,
        "b_max_au":B_MAX_AU,"n_sequences":N_SEQUENCES,
        "n_ce_total":ours,"n_runs_total":runs,"published_n_ce_total":published,
        "published_n_runs_total":4 * N_RUNS,
        "f_pooled":pooled,"published_f_pooled":pooled_published,
        "pooled_ratio":pooled / pooled_published,
        "pooled_sigma_low":(published as f64 - ours as f64) / ((published + ours) as f64).sqrt(),
        "n_ce_recent_total":recent,"published_n_ce_recent_total":published_recent.round(),
        "n_ejected_total":sets.iter().map(|r| r.n_ejected()).sum::<usize>(),
        "published_n_ejected":N_EJECTED,
        "min_da_au":sets.iter().map(|r| r.min_da_au()).fold(0.0, f64::min),
        "max_da_au":sets.iter().map(|r| r.max_da_au()).fold(0.0, f64::max),
        "published_min_da_au":DA9_MIN_AU,"published_max_da_au":DA9_MAX_AU,
        "hd7977":{"da_au":hd.da_au,"de":hd.de,"di_deg":hd.di_deg,
                  "published_da_au_max":HD7977_DA_AU,"published_de_max":HD7977_DE,
                  "published_di_deg_max":HD7977_DI_DEG},
        "scope":"120 sequences per set, stars with b < 2,500 AU; δ from Jacobi elements"
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::archive::regenerate::{Spec, check_or_write};
    use p9_2026_orbit_disruption::ensemble::{MAX_THREADS, run_ensemble};
    use p9_2026_orbit_disruption::population::StellarPopulation;

    #[test]
    fn export_reads_the_archive() {
        assert_eq!(export()["sets"].as_array().map(Vec::len), Some(4));
    }

    /// Rerun the four Table 2 ensembles and compare them, run by run, with
    /// the archive. Each sequence is integrated alone from its own seed, so
    /// the comparison is exact.
    #[test]
    #[ignore = "reruns the archived Table 2 ensembles, about half a minute"]
    fn regenerate_table2_archive() {
        let configs = configs();
        let spec = Spec {
            paper_crate: "p9-2026-orbit-disruption",
            file: "table2_120x4_b2500.json",
            test: "papers::p9_2026_orbit_disruption::tests::regenerate_table2_archive",
            inputs: json!({"call":"ensemble::run_ensemble per set: set_500/set_700(120, 2500 AU), seed + 1000003 k",
                           "sets":LABELS,"n_sequences":N_SEQUENCES,"b_max_au":B_MAX_AU,
                           "seeds":configs.map(|c| c.seed)}),
            crate_pool_threads: Some(MAX_THREADS),
            count_tolerance: 0,
        };
        check_or_write(spec, ARCHIVE, || {
            let pops = [
                StellarPopulation::g01(),
                StellarPopulation::g01(),
                StellarPopulation::h87(),
                StellarPopulation::r02(),
            ];
            let runs: Vec<Vec<Run>> = configs
                .iter()
                .zip(&pops)
                .map(|(cfg, pop)| run_ensemble(cfg, pop).runs.iter().map(Run::of).collect())
                .collect();
            serde_json::to_value(runs).expect("serialises")
        });
    }
}
