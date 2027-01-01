//! Audited depth-20 cluster-stage end state, archived after a fresh integration.
//! The paper's 4.6 Gyr DES comparison is context, not an equivalent run.

use crate::comparison::Comparison;
use p9_2023_radial_distribution::census::{SDO_A_MIN_AU, detached_sdos, select};
use p9_2023_radial_distribution::counting::{
    CONFIDENCE, PUBLISHED_CLUSTER2_IMPLANTED, poisson_mean_interval,
};
use p9_2023_radial_distribution::des::{des_detached_a, ks_test, weighted_a};
use p9_2023_radial_distribution::encounter::{
    CLOSE_ENCOUNTER_AU, CLUSTER2_STAR_D_AU, NOMINAL_CHI_MYR_PC3, PUBLISHED_CHI_EVEN_ODDS,
    PUBLISHED_P_CLOSE, chi_for_even_odds, p_close_encounter,
};
use p9_2023_radial_distribution::experiment::{
    ARCHIVED_STAGE_UNRESOLVED, archived_cluster_stage_models,
};
use p9_2023_radial_distribution::stars::{
    NOMINAL_MC_SEED, NOMINAL_MC_TRIALS, nominal_close_encounter_probability,
};
use p9_core::constants::YEAR_DAYS;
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
    // Bit-exact end states from the audited d978b8b depth-20 run. Loading
    // this archive avoids repeating a 55-minute integration at every export.
    let [control, _, cluster2] = archived_cluster_stage_models();
    let bounds = [SDO_A_MIN_AU, 200.0];
    let bodies = detached_sdos(&cluster2, bounds[1]);
    let n_initial = cluster2.particles.len();
    let implanted = select(&cluster2, (50.0, 250.0), (35.0, f64::INFINITY)).len();
    let interval = poisson_mean_interval(implanted, CONFIDENCE).map(|n| n / n_initial as f64);
    let observed = des_detached_a(bounds[1]);
    let biased = weighted_a(&bodies, true);
    let ks = ks_test(&observed, &biased);
    // Nesvorny et al. (2023), Fig. 8: Cluster2 K-S probability 84% at 4.6 Gyr.
    let published_ks = 0.84;
    json!({
        "observed_cdf":cdf(observed.iter().map(|&a|(a,1.0)).collect(),bounds),
        "model_cdf":cdf(biased,bounds),"intrinsic_cdf":cdf(weighted_a(&bodies,false),bounds),
        "a_bounds_au":bounds,"n_observed":observed.len(),"n_model":bodies.len(),
        "n_control":detached_sdos(&control,bounds[1]).len(),
        "n_initial":n_initial,"implanted_count":implanted,
        "implanted_fraction":implanted as f64 / n_initial as f64,
        "implanted_interval":interval,"confidence":CONFIDENCE,
        "published_implanted_fraction":PUBLISHED_CLUSTER2_IMPLANTED,
        "unresolved_counts":ARCHIVED_STAGE_UNRESOLVED,
        "encounter_distance_au":CLUSTER2_STAR_D_AU,"ks_p":ks.p,"ks_d":ks.d,
        "effective_sample":ks.n_eff,"published_ks_p":published_ks,
        "end_myr":cluster2.t_days / (1e6 * YEAR_DAYS),
        "published_end_gyr":4.6,
        "comparison":Comparison::ContextOnly.evaluate(ks.p,"10 Myr cluster stage, not the paper’s 4.6 Gyr"),
        "scope":"archived depth-20 Cluster2 run, single seed, 10 Myr; DES-like bias, not DESTNOSIM",
        "archived":{"rerun":false,"revision":"d978b8b","integrator":"depth-20 hybrid",
            "supersedes":"four-geometry checkpoint-window film readout"},
        // Sect. 5 encounter odds at the nominal chi = 10^4 Myr pc^-3. The
        // graded number is the Monte Carlo of the Sect. 2 recipe (the paper's
        // own method); the closed-form n sigma v rate and the even-odds chi
        // derived from it are context. Sub-second.
        "p_close_mc":nominal_close_encounter_probability(),
        "p_close_mc_trials":NOMINAL_MC_TRIALS,"p_close_mc_seed":NOMINAL_MC_SEED,
        "p_close_closed_form":p_close_encounter(CLOSE_ENCOUNTER_AU,NOMINAL_CHI_MYR_PC3),
        "published_p_close":PUBLISHED_P_CLOSE,"close_encounter_au":CLOSE_ENCOUNTER_AU,
        "nominal_chi_myr_pc3":NOMINAL_CHI_MYR_PC3,
        "chi_even_odds":chi_for_even_odds(CLOSE_ENCOUNTER_AU),
        "published_chi_even_odds":PUBLISHED_CHI_EVEN_ODDS
    })
}
