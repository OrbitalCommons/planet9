//! Reintegrate the stored cluster checkpoint through the close encounter.
//! The paper's 4.6 Gyr DES comparison is context, not an equivalent run.

use crate::comparison::Comparison;
use p9_2023_radial_distribution::census::{Body, SDO_A_MIN_AU, detached_sdos};
use p9_2023_radial_distribution::des::{des_detached_a, ks_test, weighted_a};
use p9_2023_radial_distribution::encounter::CLUSTER2_STAR_D_AU;
use p9_2023_radial_distribution::experiment::{
    CHECKPOINT_T_MYR, FULL_RUN_STAR_SEED, WINDOW_END_MYR, cluster1_history, encounter_window,
    geometry_ensemble, stored_checkpoint, window_ensemble,
};
use p9_2023_radial_distribution::nbody::Settings;
use serde_json::{Value, json};

/// Staircase CDF of the actual weighted sample, not a smoothed fit.
fn cdf(mut sample: Vec<(f64, f64)>, bounds: [f64; 2]) -> Vec<Value> {
    sample.retain(|&(_, w)| w > 0.0);
    sample.sort_by(|a, b| a.0.total_cmp(&b.0));
    let total: f64 = sample.iter().map(|r| r.1).sum();
    assert!(total > 0.0, "CDF needs positive sample weight");
    let mut out = vec![json!({"a_au":bounds[0],"fraction":0.0})];
    let mut cumulative = 0.0;
    for (a, w) in sample {
        out.push(json!({"a_au":a,"fraction":cumulative/total}));
        cumulative += w;
        out.push(json!({"a_au":a,"fraction":cumulative/total}));
    }
    out.push(json!({"a_au":bounds[1],"fraction":1.0}));
    out
}

pub fn export() -> Value {
    // The same four-geometry, seed-7 fixture as tests/encounter_window.rs.
    let checkpoint = stored_checkpoint();
    let history = cluster1_history(FULL_RUN_STAR_SEED);
    let settings = Settings::default();
    let control = encounter_window(&checkpoint, &history, None, &settings);
    let n_geometries = 4;
    let scan = window_ensemble(
        &checkpoint,
        &history,
        &[CLUSTER2_STAR_D_AU],
        &geometry_ensemble(n_geometries, 7),
        &settings,
    );
    // Fig. 8 box; the upper cut is a published selection, not a fit.
    let bounds = [SDO_A_MIN_AU, 200.0];
    let bodies: Vec<Body> = scan[0]
        .1
        .iter()
        .flat_map(|s| detached_sdos(s, bounds[1]))
        .collect();
    let observed = des_detached_a(bounds[1]);
    let biased = weighted_a(&bodies, true);
    let ks = ks_test(&observed, &biased);
    // Nesvorny et al. (2023), Fig. 8: Cluster2 K-S probability 84% at 4.6 Gyr.
    let published_ks = 0.84;
    json!({
        "observed_cdf":cdf(observed.iter().map(|&a|(a,1.0)).collect(),bounds),
        "model_cdf":cdf(biased,bounds),"intrinsic_cdf":cdf(weighted_a(&bodies,false),bounds),
        "a_bounds_au":bounds,"n_observed":observed.len(),"n_model":bodies.len(),
        "n_control":detached_sdos(&control,bounds[1]).len(),"n_geometries":n_geometries,
        "encounter_distance_au":CLUSTER2_STAR_D_AU,"ks_p":ks.p,"ks_d":ks.d,
        "effective_sample":ks.n_eff,"published_ks_p":published_ks,
        "checkpoint_myr":CHECKPOINT_T_MYR,"end_myr":WINDOW_END_MYR,
        "published_end_gyr":4.6,
        "comparison":Comparison::ContextOnly.evaluate(ks.p,"short encounter window, not the full evolution"),
        "scope":"recomputed encounter window from stored checkpoint, four geometries; DES-like bias, not DESTNOSIM"
    })
}
