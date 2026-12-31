//! Film data from p9-2026-pulsar-accelerometer; see its module documentation and headline tests.

use p9_2026_pulsar_accelerometer::ensemble::Report;
use p9_2026_pulsar_accelerometer::local_mass_reach_pc;
use serde_json::{Value, json};
pub fn export() -> Value {
    // The same archived million-draw computation used by the crate's default binary.
    // This is a calculated artifact, not Table I fitted data or a fresh ensemble rerun.
    let r: Report = serde_json::from_str(include_str!(
        "../../../p9-2026-pulsar-accelerometer/data/million-draw.json"
    ))
    .expect("archived source-level pulsar ensemble");
    let reaches = r
        .conservative_envelope
        .map(|a| local_mass_reach_pc(10.0, a));
    // Table II 50/75/100% sky, 10 solar masses.
    json!({"sky_fractions":[0.5,0.75,1.0],"reference_mass_solar":10.0,"reach_pc":reaches[0],"published":0.391,"reaches_pc":reaches,"published_reaches_pc":[0.391,0.338,0.209],"acceleration_limits_uas_year":r.conservative_envelope,"published_limits_uas_year":[0.198,0.262,0.693],"archived":{"rerun":false,"draws":r.draws,"sky_points":r.sky_points,"posterior_draws":r.posterior_draws},"scope":"archived source-level ensemble; local observer-only reach recomputed by crate API"})
}
