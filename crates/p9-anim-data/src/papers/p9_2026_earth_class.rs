//! Lykawka, Bernardinelli & Horner (2026), arXiv:2611.39197: the crate's
//! direct N-body model (Neptune and Planet X2 massive, Jupiter–Uranus
//! orbit-averaged) on its default-suite fixture, the first 16 particles of
//! the paper-scale disk in each of the five Table 2 models for 100 Myr
//! (about a minute at four threads). The paper's Table 2 is at 4.5 Gyr; the
//! crate's 4.5 Gyr run (56 particles per model) costs about 11 CPU-hours
//! and is not repeated here, so every number below is a 100 Myr state set
//! beside the published 4.5 Gyr values as context, not a reproduction.
//!
//! The five runs (one to two minutes at four threads) are archived particle
//! by particle in `data/p9-2026-earth-class/table2_16p_100myr.json` (see
//! [`crate::archive`]) and rebuilt into the crate's `NbodyResult`, whose
//! `stats()` gives every number below.

use crate::archive;
use crate::comparison::Comparison;
use p9_2026_earth_class::nbody::{Fate, NbodyResult};
use p9_2026_earth_class::published::ROWS;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

const N_PARTICLES: usize = 16;
const T_YEARS: f64 = 1.0e8;
/// Paper integration length (Section 2.3).
const PAPER_T_YEARS: f64 = 4.5e9;
const ARCHIVE: &str = include_str!("../../data/p9-2026-earth-class/table2_16p_100myr.json");

type Aqi = (f64, f64, f64);

/// How a particle's integration ended (the crate's `Fate`).
#[derive(Serialize, Deserialize)]
enum ArchivedFate {
    Survived,
    RemovedInner,
    RemovedOuter,
    Unresolved { t_years: f64, last_orbit: Aqi },
}

/// One model's run, as archived (the crate's `NbodyResult`).
#[derive(Serialize, Deserialize)]
struct Run {
    initial: Vec<Aqi>,
    final_orbits: Vec<Option<Aqi>>,
    resonances: Vec<Option<(u32, u32)>>,
    fates: Vec<ArchivedFate>,
}

impl Run {
    #[cfg(test)]
    fn of(r: &NbodyResult) -> Self {
        let fate = |f: &Fate| match *f {
            Fate::Survived => ArchivedFate::Survived,
            Fate::RemovedInner => ArchivedFate::RemovedInner,
            Fate::RemovedOuter => ArchivedFate::RemovedOuter,
            Fate::Unresolved {
                t_years,
                last_orbit,
            } => ArchivedFate::Unresolved {
                t_years,
                last_orbit,
            },
        };
        Self {
            initial: r.initial.clone(),
            final_orbits: r.final_orbits.clone(),
            resonances: r.resonances.clone(),
            fates: r.fates.iter().map(fate).collect(),
        }
    }

    fn result(self) -> NbodyResult {
        let fate = |f: ArchivedFate| match f {
            ArchivedFate::Survived => Fate::Survived,
            ArchivedFate::RemovedInner => Fate::RemovedInner,
            ArchivedFate::RemovedOuter => Fate::RemovedOuter,
            ArchivedFate::Unresolved {
                t_years,
                last_orbit,
            } => Fate::Unresolved {
                t_years,
                last_orbit,
            },
        };
        NbodyResult {
            initial: self.initial,
            final_orbits: self.final_orbits,
            resonances: self.resonances,
            fates: self.fates.into_iter().map(fate).collect(),
        }
    }
}

/// A finite number, or null where the statistic has no objects.
fn finite(x: f64) -> Value {
    if x.is_finite() { json!(x) } else { Value::Null }
}

pub fn export() -> Value {
    let runs: Vec<Run> = archive::result(ARCHIVE);
    assert_eq!(runs.len(), ROWS.len(), "archive holds every Table 2 model");
    let results: Vec<NbodyResult> = runs.into_iter().map(Run::result).collect();
    let models: Vec<Value> = ROWS
        .iter()
        .zip(&results)
        .map(|(row, r)| {
            let s = r.stats();
            let orbits: Vec<Value> = r
                .initial
                .iter()
                .zip(&r.final_orbits)
                .zip(&r.resonances)
                .map(|((ini, fin), res)| {
                    json!({"a0":ini.0,"q0":ini.1,"i0":ini.2,
                           "a":fin.map(|f| f.0),"q":fin.map(|f| f.1),"i":fin.map(|f| f.2),
                           "resonant":res.is_some()})
                })
                .collect();
            json!({
                "label":row.label,
                "planet":row.planet.map(|(m,a,q,i)| json!({"mass_earth":m,"a_au":a,"q_au":q,"i_deg":i})),
                "n":s.n,"n_resonant":s.n_resonant,"n_scattered":s.n_scattered,
                "n_detached":s.n_detached,"f_hi":s.f_hi,"f_ext":s.f_ext,
                "n_sednoids":s.n_sednoids,"f_s_i30":finite(s.f_s_i30),
                "a_i25":finite(s.a_i25),"n_i25":s.n_i25,
                "n_removed":r.n_removed(),"n_unresolved":r.n_unresolved(),
                "published":{"r_sca_det":row.r_sca_det,"f_hi":row.f_hi,"f_ext":row.f_ext,
                             "f_s_i30":row.f_s_i30,"a_i25":row.a_i25},
                "orbits":orbits
            })
        })
        .collect();
    // Headline readout: PX2 #7, one of the paper's preferred planets.
    let k7 = ROWS
        .iter()
        .position(|r| r.label == "PX2 #7")
        .expect("PX2 #7 row");
    let s7 = results[k7].stats();
    json!({
        "models":models,"n_particles":N_PARTICLES,"t_myr":T_YEARS / 1e6,
        "paper_t_myr":PAPER_T_YEARS / 1e6,"fraction_of_paper_run":T_YEARS / PAPER_T_YEARS,
        "px2_7_f_ext":s7.f_ext,"px2_7_n":s7.n,"px2_7_n_detached":s7.n_detached,
        "published_px2_7_f_ext":ROWS[k7].f_ext,
        "comparison":Comparison::ContextOnly.evaluate(
            s7.f_ext,
            "100 Myr with 16 particles against the paper's 4.5 Gyr Table 2",
        ),
        "scope":"16 particles per model for 100 Myr (2% of the paper's 4.5 Gyr); no grainy migration"
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::archive::regenerate::{Spec, check_or_write};
    use p9_2026_earth_class::nbody::{Giants, run_models};
    use p9_2026_earth_class::{SEED, table2_configs};

    #[test]
    fn export_reads_the_archive() {
        assert_eq!(
            export()["models"].as_array().map(Vec::len),
            Some(ROWS.len())
        );
    }

    /// Rerun the five 100 Myr models and compare them, particle by
    /// particle, with the archive. Particles are integrated in fixed chunks
    /// whose results are collected in order, so the comparison is exact.
    #[test]
    #[ignore = "reruns the archived 100 Myr models, one to two minutes"]
    fn regenerate_models_archive() {
        let spec = Spec {
            paper_crate: "p9-2026-earth-class",
            file: "table2_16p_100myr.json",
            test: "papers::p9_2026_earth_class::tests::regenerate_models_archive",
            inputs: json!({"call":"nbody::run_models(&table2_configs(16, 1e8, Giants::NeptuneDirect))",
                           "models":ROWS.iter().map(|r| r.label).collect::<Vec<_>>(),
                           "n_particles":N_PARTICLES,"t_years":T_YEARS,"seed":SEED}),
            crate_pool_threads: None,
            count_tolerance: 0,
        };
        check_or_write(spec, ARCHIVE, || {
            let results = run_models(&table2_configs(N_PARTICLES, T_YEARS, Giants::NeptuneDirect));
            serde_json::to_value(results.iter().map(Run::of).collect::<Vec<_>>())
                .expect("serialises")
        });
    }
}
