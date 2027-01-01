//! DES exposure-level simulation; earlier published ZTF outcomes are inputs.
//! Published counts: Belyakov et al. 2022 section 3, 11,709 field crossings,
//! 10,187 recoveries and 5,032 additional exclusions in 100,000 input orbits.
use p9_2022_des::observed::{
    EXPOSURES, MAX_TRIPLET_GAP_DAYS, MIN_ARCCUT_DAYS, MIN_NIGHTS, ObservedRecovery,
    TRANSIENT_EFFICIENCY, simulate,
};
use serde_json::{Value, json};

pub fn export() -> Value {
    let outcomes = simulate(100000, 2022);
    let result = ObservedRecovery::from_outcomes(&outcomes);
    let n = result.n_population as f64;
    let population:Vec<_>=outcomes.iter().step_by(111).map(|o|json!({
        "ra_deg":o.ra_deg,"dec_deg":o.dec_deg,"g_mag":o.g_mag,
        "published_ztf":o.published_ztf,"recovered_des":o.recovered,"in_field":o.crosses_field
    })).collect();
    let pointings: Vec<_> = EXPOSURES
        .iter()
        .step_by(160)
        .map(|e| json!({"ra_deg":e.ra_deg,"dec_deg":e.dec_deg}))
        .collect();
    let edges: Vec<f64> = (0..=24).map(|i| 15.0 + i as f64 * 0.5).collect();
    let mut ztf = vec![0usize; edges.len() - 1];
    let mut des = ztf.clone();
    let mut remaining = ztf.clone();
    for o in &outcomes {
        if o.g_mag < edges[0] || o.g_mag >= *edges.last().unwrap() {
            continue;
        }
        let i = ((o.g_mag - edges[0]) / 0.5) as usize;
        if o.published_ztf {
            ztf[i] += 1;
        } else if o.recovered {
            des[i] += 1;
        } else {
            remaining[i] += 1;
        }
    }
    let peak = (0..ztf.len())
        .map(|i| ztf[i] + des[i] + remaining[i])
        .max()
        .unwrap();
    let top = peak.div_ceil(2000) * 2000;
    json!({
        "des_unique":result.unique_fraction,"published_des_unique":0.05032,
        "ztf":result.n_published_ztf as f64/n,"ztf_is_published_prior":true,
        "cumulative":(result.n_published_ztf+result.n_unique_des) as f64/n,
        "n_injected":result.n_population,"n_crossing":result.n_crossing,
        "n_crossing_ccd":result.n_crossing_ccd,"n_recovered":result.n_recovered,
        "n_unique_des":result.n_unique_des,"crossing_fraction":result.crossing_fraction,
        "recovery":result.recovery_fraction,"published_recovery":0.870,
        "published_n_crossing":11709,"published_n_recovered":10187,"published_n_unique_des":5032,
        "published_crossing_fraction":0.11709,
        "n_recovered_any_triplet":result.n_recovered_any_triplet,
        "n_recovered_later_nights":result.n_recovered_later_nights,
        "n_exposures":EXPOSURES.len(),"transient_efficiency":TRANSIENT_EFFICIENCY,
        "min_nights":MIN_NIGHTS,"min_arccut_days":MIN_ARCCUT_DAYS,"max_triplet_gap_days":MAX_TRIPLET_GAP_DAYS,
        "population":population,"pointings":pointings,
        "histogram":{"g_edges":edges,"ztf":ztf,"des":des,"remaining":remaining,"top":top,"y_ticks":(0..=top/2000).map(|i|i*2000).collect::<Vec<_>>()},
        "geometry_note":"mean CCD shapes; measured per-exposure presence",
        "scope_note":"published ZTF prior; no independent ZTF recovery"
    })
}
