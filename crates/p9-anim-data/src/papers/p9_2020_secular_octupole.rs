//! Film export for `p9-2020-secular-octupole`, Köhne & Batygin (2020),
//! arXiv:2008.11242: experiment S1, clones of the retrograde Jupiter
//! co-orbital 514107 Ka'epaoka'awela (2015 BZ509) integrated backward with
//! the four giant planets and no Planet Nine.
//!
//! Two parts, both from the crate's `backward::run_s1`:
//!
//! - computed here (seconds): the 10 ka dispersal of 12 clones at the
//!   paper's 100-day step and at 25 days, the crate's default-suite test
//!   `s1_dispersal_at_10ka_depends_on_the_step`;
//! - archived (`crates/p9-anim-data/data/p9-2020-secular-octupole/`): the
//!   crate's ignored test `s1_step_sensitivity` (4 x 25 clones to 1 Ma at 100
//!   and at 25 days, snapshots at 10 ka, 100 ka and 1 Ma), written by that
//!   test with `P9_KOHNE_CACHE_DIR` pointing at the directory. It takes tens
//!   of minutes, so `make anim-data` reads it rather than reruns it.
//!
//! The paper's Fig. 1 states its results in words; the "published" values
//! are the crate's ink-fraction readings of that figure (`published.rs`),
//! good to about 0.1 in a fraction, and are labelled as figure readings.

use p9_2020_secular_octupole::backward::{S1Config, S1Result, Snapshot, run_s1};
use p9_2020_secular_octupole::published::{
    BZ509_A_AU, BZ509_E, BZ509_I_DEG, FIG1A_I_QUARTILES_DEG, FIG1B_FRAC_I_90_135,
    FIG1B_FRAC_I_ABOVE_135, FIG1B_FRAC_PROGRADE, FIG1B_MEDIAN_I_DEG, FIG1C_FRAC_I_90_135,
    FIG1C_MEDIAN_I_DEG, S1_CLONES, S1_INCLINATION_BAND_DEG, S1_SPAN_YR, TIME_STEP_DAYS,
};
use serde_json::{Value, json};

const FINE_STEP_DAYS: f64 = 25.0;
const ARCHIVE_PAPER_STEP: &str =
    include_str!("../../data/p9-2020-secular-octupole/s1_4x25_1ma_100d.json");
const ARCHIVE_FINE_STEP: &str =
    include_str!("../../data/p9-2020-secular-octupole/s1_4x25_1ma_25d.json");

/// Inclination quartile spread and median (deg) of 12 clones after 10 ka.
fn dispersal_10ka(dt_days: f64) -> Value {
    let result = run_s1(&S1Config {
        n_subsims: 1,
        clones_per_subsim: 12,
        span_yr: 1.0e4,
        snapshot_times_yr: vec![1.0e4],
        dt_days,
        threads: 1,
        ..S1Config::paper()
    });
    let s = result.snapshot(1.0e4).expect("10 ka snapshot").stats();
    json!({"step_days":dt_days,"iqr_deg":s.i_quartiles_deg.1 - s.i_quartiles_deg.0,
           "median_i_deg":s.median_i_deg,"n":s.live})
}

fn snapshot(s: &Snapshot, result: &S1Result) -> Value {
    let st = s.stats();
    let orbits: Vec<Value> = s
        .orbits
        .iter()
        .filter(|o| o.bound())
        .map(|o| json!({"a":o.a,"q":o.q(),"i":o.i_deg}))
        .collect();
    json!({
        "time_yr":s.time_yr,"live":st.live,"bound":st.bound,
        "survival":result.original_survival_fraction(s.time_yr),
        "frac_i_90_135":st.frac_i_90_135,"frac_i_above_135":st.frac_i_above_135,
        "frac_prograde":st.frac_prograde,"median_i_deg":st.median_i_deg,
        "median_a_au":st.median_a_au,"orbits":orbits
    })
}

fn archived(text: &str, step_days: f64) -> Value {
    let result: S1Result = serde_json::from_str(text).expect("archived S1 result parses");
    json!({
        "step_days":step_days,"originals":result.originals,
        "snapshots":result.snapshots.iter().map(|s| snapshot(s, &result)).collect::<Vec<_>>()
    })
}

pub fn export() -> Value {
    let paper_step = archived(ARCHIVE_PAPER_STEP, TIME_STEP_DAYS);
    let fine_step = archived(ARCHIVE_FINE_STEP, FINE_STEP_DAYS);
    let at_1ma = |run: &Value| -> Value {
        run["snapshots"]
            .as_array()
            .expect("snapshots")
            .iter()
            .find(|s| s["time_yr"] == 1.0e6)
            .expect("1 Ma snapshot")
            .clone()
    };
    let (p1, f1) = (at_1ma(&paper_step), at_1ma(&fine_step));
    json!({
        "trojan":{"name":"Ka'epaoka'awela","a_au":BZ509_A_AU.0,"e":BZ509_E.0,"i_deg":BZ509_I_DEG.0},
        "paper_step_days":TIME_STEP_DAYS,"fine_step_days":FINE_STEP_DAYS,
        "paper_clones":S1_CLONES,"paper_span_myr":S1_SPAN_YR / 1e6,
        "band_deg":S1_INCLINATION_BAND_DEG,
        "dispersal_10ka":[dispersal_10ka(TIME_STEP_DAYS), dispersal_10ka(FINE_STEP_DAYS)],
        "fig1a_iqr_deg":FIG1A_I_QUARTILES_DEG.2 - FIG1A_I_QUARTILES_DEG.0,
        "s1_paper_step":paper_step,"s1_fine_step":fine_step,
        "frac_i_90_135_1ma":p1["frac_i_90_135"],"fine_frac_i_90_135_1ma":f1["frac_i_90_135"],
        "published_frac_i_90_135_1ma":FIG1B_FRAC_I_90_135,
        "fig1b":{"frac_i_90_135":FIG1B_FRAC_I_90_135,"frac_i_above_135":FIG1B_FRAC_I_ABOVE_135,
                 "frac_prograde":FIG1B_FRAC_PROGRADE,"median_i_deg":FIG1B_MEDIAN_I_DEG},
        "fig1c":{"frac_i_90_135":FIG1C_FRAC_I_90_135,"median_i_deg":FIG1C_MEDIAN_I_DEG},
        "published_note":"read off the paper's Fig. 1 by ink fraction, good to about 0.1",
        "scope":"4 x 25 clones to 1 Ma (archived from the crate's s1_step_sensitivity); the paper: 6200 clones, 100 Ma"
    })
}
