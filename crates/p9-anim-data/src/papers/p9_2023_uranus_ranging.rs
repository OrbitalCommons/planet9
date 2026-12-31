//! Bucko, Soyuer & Zwick (2023), arXiv:2303.16830: the Uranus cruise with
//! and without Planet 9, one MCMC at the centre of the paper's five sky
//! positions (the crate's reduced sampler), and the Fisher forecast averaged
//! over the five positions for the noise and cadence scalings (the crate's
//! default-suite substitutes for the thirty-MCMC study, which they match to
//! a few per cent). Published values are the crate's `reference` constants.
//!
//! The MCMC (about 15 s) is archived in
//! `data/p9-2023-uranus-ranging/mcmc_40_m15.json` (see [`crate::archive`]);
//! the cruise signal and the Fisher forecast are computed here.

use p9_2023_uranus_ranging::cruise::{Cruise, I_GM9, Model, Params, fiducial_params};
use p9_2023_uranus_ranging::estimates::{direct_acceleration, displacement_m};
use p9_2023_uranus_ranging::forecast::{log_slope, mean_localisation, sky_sensitivities};
use p9_2023_uranus_ranging::posterior::range_rate_noise;
use p9_2023_uranus_ranging::reference::{
    A9_M_S2, AREA_3X_DEG2, AREA_DEG2, B1_ALPHA, B1_DELTA, D9_AU, DISPLACEMENT_KM,
    DISPLACEMENT_YEARS, K_ALPHA_DEG, K_DELTA_DEG, M9_EARTH, SIGMA_A_CASSINI,
};
use p9_2023_uranus_ranging::study::NOISE_FACTORS;
use p9_core::constants::{AU_M, YEAR_DAYS};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::archive;

/// The reference sky position (deg), the centre of the paper's five.
const RA_DEG: f64 = 40.0;
const DEC_DEG: f64 = -15.0;
/// Days between exported points of the range-rate signal.
const SIGNAL_STEP_DAYS: usize = 20;
const ARCHIVE: &str = include_str!("../../data/p9-2023-uranus-ranging/mcmc_40_m15.json");

/// The reduced-sampler MCMC at the reference position, as archived.
#[derive(Serialize, Deserialize)]
struct Mcmc {
    delta_ra_deg: f64,
    delta_dec_deg: f64,
    r_hat: f64,
    converged: bool,
    steps: usize,
    acceptance: f64,
}

pub fn export() -> Value {
    // The signal: range rate with Planet 9 minus without, on the same arc.
    let with = fiducial_params(M9_EARTH, D9_AU, RA_DEG, DEC_DEG);
    let mut without = with;
    without[I_GM9] = 0.0;
    let cruise = Cruise::uranus_orbiter_and_probe(&with, Model::Direct);
    let (rr_with, rr_without) = (cruise.range_rates(&with), cruise.range_rates(&without));
    let signal: Vec<Value> = rr_with
        .iter()
        .zip(&rr_without)
        .enumerate()
        .step_by(SIGNAL_STEP_DAYS)
        .map(|(day, (a, b))| json!({"t_yr":day as f64 / YEAR_DAYS,"um_s":(a - b) * 1e6}))
        .collect();
    let end = |p: &Params| cruise.trajectory(p).last().expect("cruise has states").0;
    let end_km = (end(&with) - end(&without)).norm() * AU_M / 1e3;
    let noise = range_rate_noise(SIGMA_A_CASSINI);

    // The paper's method at the reference position (archived).
    let chains: Mcmc = archive::result(ARCHIVE);
    assert!(chains.converged, "reference MCMC did not converge");
    let (mc_ra, mc_dec) = (chains.delta_ra_deg, chains.delta_dec_deg);

    // Fisher forecast, five-position mean, against the Allan deviation.
    let sens = sky_sensitivities(Model::Direct);
    let widths: Vec<(f64, f64)> = NOISE_FACTORS
        .iter()
        .map(|f| mean_localisation(&sens, noise / f, 1))
        .collect();
    let x: Vec<f64> = NOISE_FACTORS.iter().map(|f| 1.0 / f).collect();
    let b1_ra = log_slope(&x, &widths.iter().map(|w| w.0).collect::<Vec<_>>());
    let b1_dec = log_slope(&x, &widths.iter().map(|w| w.1).collect::<Vec<_>>());
    let by_noise: Vec<Value> = NOISE_FACTORS
        .iter()
        .zip(&widths)
        .map(|(f, (ra, dec))| {
            json!({"sigma_rel":1.0 / f,"ra_deg":ra,"dec_deg":dec,
                   // Eq. (5) at daily cadence, the paper's fit.
                   "published_ra_deg":K_ALPHA_DEG * f.powf(-B1_ALPHA),
                   "published_dec_deg":K_DELTA_DEG * f.powf(-B1_DELTA)})
        })
        .collect();
    let area3 = 4.0 * widths[1].0 * widths[1].1;
    let a9 = direct_acceleration(M9_EARTH, D9_AU);
    json!({
        "ra_deg":RA_DEG,"dec_deg":DEC_DEG,"mass_earth":M9_EARTH,"distance_au":D9_AU,
        "signal":signal,"noise_um_s":noise * 1e6,"cruise_years":cruise.duration_days() / YEAR_DAYS,
        "end_displacement_km":end_km,"published_displacement_km":DISPLACEMENT_KM,
        "displacement_10yr_km":displacement_m(a9, DISPLACEMENT_YEARS) / 1e3,
        "acceleration_m_s2":a9,"published_acceleration_m_s2":A9_M_S2,
        "mcmc_ra_deg":mc_ra,"mcmc_dec_deg":mc_dec,"mcmc_area_deg2":4.0 * mc_ra * mc_dec,
        "mcmc_r_hat":chains.r_hat,
        "published_ra_deg":K_ALPHA_DEG,"published_dec_deg":K_DELTA_DEG,
        "published_area_deg2":AREA_DEG2,
        "ra_ratio":mc_ra / K_ALPHA_DEG,"dec_ratio":mc_dec / K_DELTA_DEG,
        "fisher_ra_deg":widths[0].0,"fisher_dec_deg":widths[0].1,
        "by_noise":by_noise,"b1_ra":b1_ra,"b1_dec":b1_dec,
        "published_b1_ra":B1_ALPHA,"published_b1_dec":B1_DELTA,
        "area_3x_deg2":area3,"published_area_3x_deg2":AREA_3X_DEG2,
        "scope":"one reduced MCMC at (40°, −15°); scalings from the five-position Fisher forecast"
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::archive::regenerate::{Spec, check_or_write};
    use p9_2023_uranus_ranging::posterior::SamplerConfig;
    use p9_2023_uranus_ranging::study::localise;

    #[test]
    fn export_reads_the_archive() {
        assert!(export()["mcmc_ra_deg"].is_f64());
    }

    /// Rerun the reference MCMC and compare it with the archive.
    #[test]
    #[ignore = "reruns the archived MCMC, about 15 s"]
    fn regenerate_mcmc_archive() {
        let config = SamplerConfig::REDUCED;
        let spec = Spec {
            paper_crate: "p9-2023-uranus-ranging",
            file: "mcmc_40_m15.json",
            test: "papers::p9_2023_uranus_ranging::tests::regenerate_mcmc_archive",
            inputs: json!({"call":"study::localise(40, -15, SIGMA_A_CASSINI, 1, &SamplerConfig::REDUCED)",
                           "ra_deg":RA_DEG,"dec_deg":DEC_DEG,"sigma_a":SIGMA_A_CASSINI,
                           "cadence_days":1,"seed":config.seed,"walkers":config.walkers}),
            crate_pool_threads: None,
            count_tolerance: 0,
        };
        check_or_write(spec, ARCHIVE, || {
            let c = localise(RA_DEG, DEC_DEG, SIGMA_A_CASSINI, 1, &config);
            serde_json::to_value(Mcmc {
                delta_ra_deg: c.delta_ra_deg(),
                delta_dec_deg: c.delta_dec_deg(),
                r_hat: c.r_hat,
                converged: c.converged,
                steps: c.steps,
                acceptance: c.acceptance,
            })
            .expect("serialises")
        });
    }
}
