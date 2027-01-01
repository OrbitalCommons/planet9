//! Film export for `p9-2024-siraj-orbit`: the numbers its scene and ledger entry draw.

use p9_2024_siraj_orbit::confinement::kappa_from_angles;
use p9_2024_siraj_orbit::fit_step::{
    PUBLISHED_MSE, PUBLISHED_MSE_WITHOUT_WORST, check_published_fit,
};
use p9_2024_siraj_orbit::forcing::mass_for_strength;
use p9_2024_siraj_orbit::posterior::{OrbitPoint, calibrated_posterior, kappa_reference};
use p9_2024_siraj_orbit::tables::{A_SEP_AU, clustered_sample};
use p9_2024_siraj_orbit::{
    BB2021_A_AU, BB2021_A_SIGMA_AU, BB2021_I_DEG, BB2021_MASS_EARTH, BB2021_MASS_SIGMA_EARTH,
    infer_from_etnos,
};
use p9_core::analysis::circular::mean_resultant_length;
use p9_core::data::ephemeris_constraint::{
    SIRAJ_2024_A_AU, SIRAJ_2024_A_SIGMA_AU, SIRAJ_2024_E, SIRAJ_2024_I_DEG, SIRAJ_2024_MASS_EARTH,
    SIRAJ_2024_MASS_SIGMA_EARTH,
};
use p9_core::data::etno::longitudes_of_perihelion;
use p9_core::types::P9Params;
use serde_json::{Value, json};

/// Grid of the posterior map over (semi-major axis, mass).
const A_RANGE: (f64, f64) = (150.0, 650.0);
const M_RANGE: (f64, f64) = (0.0, 14.0);
const N_A: usize = 50;
const N_M: usize = 35;
/// Published share of the Brown & Batygin (2021) reference population that
/// lands within 1 sigma of this paper's maximum.
const PAPER_BB21_OVERLAP: f64 = 0.0006;

pub fn export() -> Value {
    let varpis = longitudes_of_perihelion();
    let post = calibrated_posterior(&varpis);
    let map = infer_from_etnos(&varpis);

    let a_centres: Vec<f64> = (0..N_A)
        .map(|k| A_RANGE.0 + (A_RANGE.1 - A_RANGE.0) * (k as f64 + 0.5) / N_A as f64)
        .collect();
    let m_centres: Vec<f64> = (0..N_M)
        .map(|k| M_RANGE.0 + (M_RANGE.1 - M_RANGE.0) * (k as f64 + 0.5) / N_M as f64)
        .collect();
    let best = post.neg2_log_post(map);
    // Relative posterior density, row-major (mass rows x semi-major-axis columns).
    let density: Vec<f64> = m_centres
        .iter()
        .flat_map(|&mass_earth| {
            let post = &post;
            a_centres.iter().map(move |&a_p| {
                (-0.5 * (post.neg2_log_post(OrbitPoint { mass_earth, a_p }) - best)).exp()
            })
        })
        .collect();

    // The confinement ridge m = S a^3: what the observed sample implies, and
    // what a sample as weakly clustered as the paper's would imply.
    let ridge_a: Vec<f64> = (0..=100).map(|k| 150.0 + 5.0 * k as f64).collect();
    let ridge_m: Vec<f64> = ridge_a
        .iter()
        .map(|&a| mass_for_strength(post.s_obs, a))
        .collect();
    let kappa = kappa_from_angles(&varpis);
    let kappa_ref = kappa_reference();
    let s_paper = post.s_obs * kappa_ref / kappa;
    let paper_sample = clustered_sample();
    let ridge_m_paper: Vec<f64> = ridge_a
        .iter()
        .map(|&a| mass_for_strength(s_paper, a))
        .collect();

    let bb = P9Params::mcmc_2021();
    let fit = check_published_fit();
    let sa = fit.covariance[1][1].sqrt();
    let slope = fit.covariance[0][1] / sa;
    let sm = (fit.covariance[0][0] - slope * slope).sqrt();
    let spread: Vec<_> = (0..=100)
        .map(|k| {
            let t = std::f64::consts::TAU * k as f64 / 100.;
            json!({"a":fit.mean[1]+sa*t.cos(),"mass":fit.mean[0]+slope*t.cos()+sm*t.sin()})
        })
        .collect();

    json!({
        "fit_step": {
            "estimate": {"mass":fit.mean[0],"a":fit.mean[1],"e":fit.mean[2],"i":fit.mean[3]},
            "a_range": [((fit.points.iter().map(|p|p[1]).fold(f64::INFINITY,f64::min)-5.)/50.).floor()*50., ((fit.points.iter().map(|p|p[1]).fold(0.,f64::max)+5.)/50.).ceil()*50.],
            "mass_max": (fit.points.iter().map(|p|p[0]).fold(0.,f64::max)+0.5).ceil(),
            "check": fit,
            "spread": spread,
            "published_mse": PUBLISHED_MSE,
            "published_mse_without_worst": PUBLISHED_MSE_WITHOUT_WORST,
            "scope": "verified fit of published simulation likelihoods; not independent dynamics; not graded",
        },
        "n_sample": varpis.len(),
        "r_bar": mean_resultant_length(&varpis),
        "kappa": kappa,
        "kappa_reference": kappa_ref,
        "paper_sample": {
            "a_min": A_SEP_AU,
            "n": paper_sample.len(),
            "r_bar": mean_resultant_length(&paper_sample),
        },
        "a_prior": post.a_ref,
        "a_prior_sigma": post.sigma_a,
        "map_mass": map.mass_earth,
        "map_a": map.a_p,
        "grid": {
            "a": a_centres,
            "mass": m_centres,
            "density": density,
        },
        "ridge": {"a": ridge_a, "mass": ridge_m, "mass_paper_sample": ridge_m_paper},
        "mass": SIRAJ_2024_MASS_EARTH,
        "mass_sigma": SIRAJ_2024_MASS_SIGMA_EARTH,
        "a": SIRAJ_2024_A_AU,
        "a_sigma": SIRAJ_2024_A_SIGMA_AU,
        "e": SIRAJ_2024_E,
        "i": SIRAJ_2024_I_DEG,
        "paper_bb21_overlap": PAPER_BB21_OVERLAP,
        "bb21": {
            "mass": BB2021_MASS_EARTH,
            "mass_sigma": BB2021_MASS_SIGMA_EARTH,
            "a": BB2021_A_AU,
            "a_sigma": BB2021_A_SIGMA_AU,
            "e": bb.e,
            "i": BB2021_I_DEG,
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn verified_fit_step_does_not_replace_graded_mass() {
        let d = export();
        assert!(d["map_mass"].as_f64().unwrap() > 1.05 * d["mass"].as_f64().unwrap());
        assert!((d["fit_step"]["check"]["mean"][0].as_f64().unwrap() - 4.38463357).abs() < 1e-7);
        assert!(d.get("comparison").is_none());
        assert_eq!(d["fit_step"]["check"]["n_simulations"], 58);
    }
}
