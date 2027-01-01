//! Clone-product and later-covariance audit, retaining the headline mismatch.
use p9_2018_similar_orbits::clone_audit::audit;
use p9_2018_similar_orbits::elements::TRIPLET;
use p9_2018_similar_orbits::metric::PUBLISHED_DLFM_FULL_FRACTION;
use serde_json::{Value, json};
pub fn export() -> Value {
    let audit = audit();
    let orbits: Vec<Value> = TRIPLET
        .iter()
        .map(|o| {
            json!({"name":o.name,
        "q_au":o.perihelion(),"aphelion_au":o.aphelion()})
        })
        .collect();
    json!({"fraction":audit["metrics"][0]["fraction"],"published":PUBLISHED_DLFM_FULL_FRACTION,
        "metrics":audit["metrics"],"audit":audit,"orbits":orbits,
        "scope":"one later state covariance; finite-clone variant is not a recovered author setting"})
}
