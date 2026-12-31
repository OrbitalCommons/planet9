//! Lykawka, Bernardinelli & Horner (2026), arXiv:2611.39197: the crate's
//! direct N-body model (Neptune and Planet X2 massive, Jupiter–Uranus
//! orbit-averaged) on its default-suite fixture, the first 16 particles of
//! the paper-scale disk in each of the five Table 2 models for 100 Myr
//! (about a minute at four threads). The paper's Table 2 is at 4.5 Gyr; the
//! crate's 4.5 Gyr run (56 particles per model) costs about 11 CPU-hours
//! and is not repeated here, so every number below is a 100 Myr state set
//! beside the published 4.5 Gyr values as context, not a reproduction.

use crate::comparison::Comparison;
use p9_2026_earth_class::nbody::{Giants, run_models};
use p9_2026_earth_class::published::ROWS;
use p9_2026_earth_class::table2_configs;
use serde_json::{Value, json};

const N_PARTICLES: usize = 16;
const T_YEARS: f64 = 1.0e8;
/// Paper integration length (Section 2.3).
const PAPER_T_YEARS: f64 = 4.5e9;

/// A finite number, or null where the statistic has no objects.
fn finite(x: f64) -> Value {
    if x.is_finite() { json!(x) } else { Value::Null }
}

pub fn export() -> Value {
    let results = run_models(&table2_configs(N_PARTICLES, T_YEARS, Giants::NeptuneDirect));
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
