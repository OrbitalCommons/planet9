//! Lykawka, Bernardinelli & Horner (2026), arXiv:2611.39197: the crate's
//! direct N-body model (Neptune and Planet X2 massive, Jupiter–Uranus
//! orbit-averaged), in two archived runs (see [`crate::archive`]), each
//! rebuilt particle by particle into the crate's `NbodyResult`, whose
//! `stats()` gives every number below.
//!
//! - The graded run: PX2 #7 (2 M⊕, a = 350 au, q = 200 au, i = 1°, one of
//!   the paper's preferred planets) at the crate's paper scale, 56 particles
//!   for the paper's 4.5 Gyr (`paper_scale_configs()`, the PX2 #7 row of the
//!   ignored `paper_scale_table2` test), in
//!   `data/p9-2026-earth-class/px2_7_56p_4500myr.json`. Its extreme-orbit
//!   share F_ext is graded against Table 2's 59.3%: with so few objects in
//!   the Table 2 domain the grade asks whether the published value lies in
//!   our two-sided 95% Clopper-Pearson interval, not whether our central
//!   value is near it. r_sca/det, F_hi and F_Si30 from the same run are
//!   exported beside it as context.
//! - The scene's early picture: the first 16 particles of the same disk in
//!   each of the five Table 2 models for 100 Myr (about a minute at four
//!   threads), in `data/p9-2026-earth-class/table2_16p_100myr.json`. These
//!   are a 100 Myr state, not a reproduction of the 4.5 Gyr table.

use crate::archive;
use crate::comparison::Comparison;
use p9_2026_earth_class::model::T_END_YEARS;
use p9_2026_earth_class::nbody::{Fate, NbodyResult};
use p9_2026_earth_class::published::{PX2_7, ROWS};
use p9_2026_earth_class::{N_PAPER, SEED};
use p9_core::analysis::stats::clopper_pearson_95;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

const N_PARTICLES: usize = 16;
const T_YEARS: f64 = 1.0e8;
const ARCHIVE: &str = include_str!("../../data/p9-2026-earth-class/table2_16p_100myr.json");
/// PX2 #7 at paper scale: [`N_PAPER`] particles for [`T_END_YEARS`].
const PX2_7_ARCHIVE: &str = include_str!("../../data/p9-2026-earth-class/px2_7_56p_4500myr.json");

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
    // Headline: PX2 #7, one of the paper's preferred planets, at 4.5 Gyr.
    let run7: Run = archive::result(PX2_7_ARCHIVE);
    let r7 = run7.result();
    assert_eq!(
        r7.initial.len(),
        N_PAPER,
        "archive holds the paper-scale disk"
    );
    let s7 = r7.stats();
    let n_ext = (s7.f_ext * s7.n as f64).round() as usize;
    let (ci_lo, ci_hi) = clopper_pearson_95(n_ext, s7.n);
    let pct = |x: f64| format!("{:.1}%", 100.0 * x);
    let note = format!(
        "Table 2's {} {} our 95% Clopper-Pearson interval {}-{} ({n_ext} of {} objects at 4.5 Gyr)",
        pct(PX2_7.f_ext),
        if (ci_lo..=ci_hi).contains(&PX2_7.f_ext) {
            "lies inside"
        } else {
            "lies outside"
        },
        pct(ci_lo),
        pct(ci_hi),
        s7.n
    );
    // The grade asks whether the published share lies in our interval.
    let comparison = Comparison::Interval {
        lower: ci_lo,
        upper: ci_hi,
    }
    .evaluate(PX2_7.f_ext, &note);
    json!({
        "models":models,"n_particles":N_PARTICLES,"t_myr":T_YEARS / 1e6,
        "paper_t_myr":T_END_YEARS / 1e6,"fraction_of_paper_run":T_YEARS / T_END_YEARS,
        "px2_7":{
            "n_particles":N_PAPER,"t_myr":T_END_YEARS / 1e6,"seed":SEED,
            "n":s7.n,"n_resonant":s7.n_resonant,"n_scattered":s7.n_scattered,
            "n_detached":s7.n_detached,"n_ext":n_ext,"n_sednoids":s7.n_sednoids,
            "n_removed":r7.n_removed(),"n_unresolved":r7.n_unresolved(),
            "f_ext":s7.f_ext,"f_ext_ci95":[ci_lo,ci_hi],
            "r_sca_det":finite(s7.r_sca_det),"f_hi":s7.f_hi,"f_s_i30":finite(s7.f_s_i30),
            "published":{"r_sca_det":PX2_7.r_sca_det,"f_hi":PX2_7.f_hi,"f_ext":PX2_7.f_ext,
                         "f_s_i30":PX2_7.f_s_i30}
        },
        "px2_7_f_ext":s7.f_ext,
        "published_px2_7_f_ext":PX2_7.f_ext,
        "comparison":comparison,
        "scope":"PX2 #7, 56 particles for 4.5 Gyr from a primordial scattered disk (no grainy migration); the paper co-adds 6-10 runs of ~138,500 particles"
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::archive::regenerate::{Spec, check_or_write};
    use p9_2026_earth_class::nbody::{Giants, run_models};
    use p9_2026_earth_class::{paper_scale_configs, table2_configs};

    #[test]
    fn export_reads_the_archive() {
        let d = export();
        assert_eq!(d["models"].as_array().map(Vec::len), Some(ROWS.len()));
        assert_eq!(d["px2_7"]["n_particles"], N_PAPER);
        assert!(d["comparison"]["within"].is_boolean());
    }

    /// Rerun PX2 #7 at paper scale (56 particles, 4.5 Gyr; the PX2 #7 row of
    /// the crate's ignored `paper_scale_table2` test) and compare it,
    /// particle by particle, with the archive. Chunks are integrated
    /// independently and collected in order, so the comparison is exact.
    #[test]
    #[ignore = "reruns PX2 #7 for 4.5 Gyr, about an hour at three threads"]
    fn regenerate_px2_7_paper_scale_archive() {
        let k7 = ROWS
            .iter()
            .position(|r| r.label == PX2_7.label)
            .expect("PX2 #7 row");
        let config = paper_scale_configs()[k7].clone();
        let spec = Spec {
            paper_crate: "p9-2026-earth-class",
            file: "px2_7_56p_4500myr.json",
            test: "papers::p9_2026_earth_class::tests::regenerate_px2_7_paper_scale_archive",
            inputs: json!({"call":"nbody::run_models(&[paper_scale_configs()[2].clone()])",
                           "model":PX2_7.label,"n_particles":N_PAPER,
                           "t_years":T_END_YEARS,"seed":SEED,
                           "giants":"Giants::NeptuneDirect"}),
            crate_pool_threads: None,
            count_tolerance: 0,
        };
        check_or_write(spec, PX2_7_ARCHIVE, || {
            let results = run_models(&[config]);
            serde_json::to_value(Run::of(&results[0])).expect("serialises")
        });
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
