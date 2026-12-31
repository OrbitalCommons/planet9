//! Film data from p9-2018-similar-orbits; see its module documentation and headline tests.

use p9_2018_similar_orbits::elements::TRIPLET;
use p9_2018_similar_orbits::metric::{
    Metric, PAPER_TRIALS, PUBLISHED_DLFM_A_ONLY_FRACTION, PUBLISHED_DLFM_FULL_FRACTION,
    dlfm_fraction_below, triplet_mean_distance,
};
use serde_json::{Value, json};
pub fn export() -> Value {
    let rows:Vec<Value>=[(Metric::Full,"a, e, i",PUBLISHED_DLFM_FULL_FRACTION),(Metric::SemiMajorAxisOnly,"a only",PUBLISHED_DLFM_A_ONLY_FRACTION)].into_iter().map(|(metric,label,p)|{let d=triplet_mean_distance(PAPER_TRIALS,metric,1);json!({"metric":label,"threshold":d,"fraction":dlfm_fraction_below(d,20*PAPER_TRIALS,metric,2),"published":p})}).collect();
    let orbits: Vec<Value> = TRIPLET
        .iter()
        .map(|o| json!({"name":o.name,"q_au":o.perihelion(),"aphelion_au":o.aphelion()}))
        .collect();
    json!({"fraction":rows[0]["fraction"],"published":PUBLISHED_DLFM_FULL_FRACTION,"metrics":rows,"orbits":orbits,"scope":"independent Gaussian clones, unpublished covariance not reconstructed"})
}
