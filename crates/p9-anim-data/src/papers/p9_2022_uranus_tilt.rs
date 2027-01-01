//! Film export for the migrating-planet audit, with incomplete runs explicit.
use p9_2022_uranus_tilt::migration::{
    PUBLISHED_FINAL_A, PUBLISHED_PEAK_CAPTION, PUBLISHED_PEAK_TEXT, Run, SHOWCASE_ALPHA,
};
use p9_2022_uranus_tilt::resonance_capture::{max_obliquity, run_sweep, uranus_sweep};
use p9_2022_uranus_tilt::{ALPHA_PRESENT_ARCSEC_PER_YR, URANUS_OBLIQUITY_DEG};
use serde_json::{Value, json};

pub fn export() -> Value {
    let artifacts = [
        include_str!("../../../p9-2022-uranus-tilt/data/paper-tau-step-0.25.json"),
        include_str!("../../../p9-2022-uranus-tilt/data/paper-tau-step-0.125.json"),
        include_str!("../../../p9-2022-uranus-tilt/data/source-tau-step-0.125.json"),
    ];
    let runs: Vec<Run> = artifacts
        .iter()
        .map(|s| serde_json::from_str(s).expect("archived migration run"))
        .collect();
    let primary = &runs[1];
    assert_eq!(
        primary.status, "completed",
        "never grade a partial peak as the full paper result"
    );
    let legacy = max_obliquity(&run_sweep(&uranus_sweep(SHOWCASE_ALPHA), 1e6)).to_degrees();
    let histories:Vec<_>=runs.iter().map(|run|json!({
        "config":run.config,"tau_myr":run.config.migration_tau_yr/1e6,"status":run.status,"completed_myr":run.completed_yr/1e6,
        "peak_deg":run.peak_deg,"steps":run.steps,"refined_steps":run.refined_steps,
        "t_myr":run.snapshots.iter().map(|s|s.time_yr/1e6).collect::<Vec<_>>(),
        "a9_au":run.snapshots.iter().map(|s|s.a9_au).collect::<Vec<_>>(),
        "obliquity_deg":run.snapshots.iter().map(|s|s.obliquity_deg[0]).collect::<Vec<_>>(),
        "today_obliquity_deg":run.snapshots.iter().map(|s|s.obliquity_deg[1]).collect::<Vec<_>>(),
    })).collect();
    json!({
        "archived":{"rerun":false,"source":"p9-2022-uranus-tilt/data/*-step-*.json"},
        "histories":histories,"primary_index":1,
        "showcase_peak_deg":primary.peak_deg[0],"legacy_sweep_peak_deg":legacy,
        "showcase_alpha_arcsec_yr":SHOWCASE_ALPHA,"alpha_today_arcsec_yr":ALPHA_PRESENT_ARCSEC_PER_YR,
        "uranus_obliquity_deg":URANUS_OBLIQUITY_DEG,
        "duration_myr":primary.config.duration_yr/1e6,
        "published":{"showcase_peak_deg":PUBLISHED_PEAK_TEXT,"caption_peak_deg":PUBLISHED_PEAK_CAPTION,"final_a9_au":PUBLISHED_FINAL_A},
    })
}
