//! Prints the numbers of Bucko, Soyuer & Zwick (2023) next to ours.
//!
//! By default the MCMC is run once, at (40°, −15°) with daily data and
//! Cassini-era noise (about half a minute). `--full` runs the thirty MCMCs
//! behind Eq. (5) (about thirteen minutes on six threads).

use p9_2023_uranus_ranging::cruise::{
    fiducial_params, Cruise, Model, I_D9, I_GM9, I_JUPITER, I_NEPTUNE, I_SATURN, I_SUN, I_URANUS,
};
use p9_2023_uranus_ranging::estimates::{angular_shift_muas, direct_acceleration, displacement_m};
use p9_2023_uranus_ranging::forecast::{
    forecast, log_slope, mean_localisation, sensitivities, sky_sensitivities,
};
use p9_2023_uranus_ranging::posterior::{range_rate_noise, SamplerConfig};
use p9_2023_uranus_ranging::reference::*;
use p9_2023_uranus_ranging::study::{localise, Eq5, CADENCES_DAYS, NOISE_FACTORS};
use p9_core::constants::{AU_KM, DAY_S};

fn row(label: &str, published: f64, ours: f64) {
    println!(
        "{label:<52} {published:>10.3e} {ours:>10.3e} {:>6.2}",
        ours / published
    );
}

fn main() {
    let full = std::env::args().any(|a| a == "--full");
    println!("Bucko, Soyuer & Zwick (2023), arXiv:2303.16830");
    println!(
        "{:<52} {:>10} {:>10} {:>6}",
        "quantity", "published", "ours", "ratio"
    );
    let a9 = direct_acceleration(M9_EARTH, D9_AU);
    row("Eq 2  acceleration (m/s^2)", A9_M_S2, a9);
    row(
        "displacement in 10 yr (km)",
        DISPLACEMENT_KM,
        displacement_m(a9, DISPLACEMENT_YEARS) / 1e3,
    );
    row(
        "Eq 3  220 m at 19.8 AU (uas)",
        URANUS_SHIFT_MUAS,
        angular_shift_muas(URANUS_SHIFT_M, URANUS_DISTANCE_AU),
    );
    row(
        "      200 m at 19.8 AU (uas)",
        URANUS_SHIFT_MUAS,
        angular_shift_muas(URANUS_SHIFT_TEXT_M, URANUS_DISTANCE_AU),
    );

    let p = fiducial_params(M9_EARTH, D9_AU, 40.0, -15.0);
    let cruise = Cruise::uranus_orbiter_and_probe(&p, Model::Direct);
    println!(
        "\ncruise: {} days, departure speed {:.2} km/s, {} daily range rates",
        cruise.duration_days(),
        cruise.v0.norm() * AU_KM / DAY_S,
        cruise.n_samples
    );
    let noise = range_rate_noise(SIGMA_A_CASSINI);
    println!("range-rate error per point: {:.2e} m/s", noise);

    println!("\nMCMC at (40, -15) deg, daily, Cassini-era noise:");
    let chains = localise(40.0, -15.0, SIGMA_A_CASSINI, 1, &SamplerConfig::REDUCED);
    println!(
        "  {} steps, acceptance {:.2}, Gelman-Rubin {:.3}",
        chains.steps, chains.acceptance, chains.r_hat
    );
    println!(
        "  GM widths in sigma_0 (flat prior +-4): Sun {:.3}, Jupiter {:.4}, Saturn {:.3}, Uranus {:.5}, Neptune {:.2}",
        chains.width(I_SUN),
        chains.width(I_JUPITER),
        chains.width(I_SATURN),
        chains.width(I_URANUS),
        chains.width(I_NEPTUNE)
    );
    println!(
        "  Planet 9: mass +-{:.2} Earth masses, distance +-{:.0} AU, correlation {:.3}",
        chains.width(I_GM9),
        chains.width(I_D9),
        chains.correlation(I_GM9, I_D9)
    );
    row(
        "Eq 5  k for delta alpha (deg), this position",
        K_ALPHA_DEG,
        chains.delta_ra_deg(),
    );
    row(
        "Eq 5  k for delta delta (deg), this position",
        K_DELTA_DEG,
        chains.delta_dec_deg(),
    );
    let f = forecast(&sensitivities(&cruise, &p), noise, 1);
    println!(
        "  Fisher forecast of the same: {:.3}, {:.3} deg",
        f.delta_ra_deg(),
        f.delta_dec_deg()
    );

    if full {
        full_study();
    } else {
        fisher_study(noise);
    }

    let direct = sky_sensitivities(Model::Direct);
    let tidal = sky_sensitivities(Model::Tidal);
    let (ra, dec) = mean_localisation(&direct, noise, 1);
    let (ra_t, dec_t) = mean_localisation(&tidal, noise, 1);
    println!("\nOurs only (Fisher): if Planet 9 also pulls on the Sun (tide only):");
    println!("  delta alpha {ra_t:.2} deg, delta delta {dec_t:.2} deg ({:.0}x and {:.0}x the direct model)", ra_t / ra, dec_t / dec);
}

/// The thirty MCMC runs behind Eq. (5).
fn full_study() {
    println!("\nMCMC, mean over the five sky positions:");
    let study = Eq5::run(&SamplerConfig::PAPER);
    for (factor, w) in NOISE_FACTORS.iter().zip(&study.by_noise) {
        println!(
            "  sigma_A / {factor:<4} daily: {:.4}, {:.4} deg, box {:.4} deg^2 (worst R {:.3}, converged {})",
            w.delta_ra_deg,
            w.delta_dec_deg,
            w.box_area_deg2(),
            w.worst_r_hat,
            w.converged
        );
    }
    for (days, w) in CADENCES_DAYS.iter().zip(&study.by_cadence) {
        println!(
            "  Cassini noise, every {days:<2} d: {:.3}, {:.3} deg (worst R {:.3}, converged {})",
            w.delta_ra_deg, w.delta_dec_deg, w.worst_r_hat, w.converged
        );
    }
    let (k, b1, b2) = (study.k(), study.b1(), study.b2());
    row("Eq 5  k for delta alpha (deg)", K_ALPHA_DEG, k.0);
    row("Eq 5  k for delta delta (deg)", K_DELTA_DEG, k.1);
    row(
        "Eq 6  box area (deg^2)",
        AREA_DEG2,
        study.by_noise[0].box_area_deg2(),
    );
    row(
        "box area, sigma_A three times better (deg^2)",
        AREA_3X_DEG2,
        study.by_noise[1].box_area_deg2(),
    );
    row("b1 for delta alpha", B1_ALPHA, b1.0);
    row("b1 for delta delta", B1_DELTA, b1.1);
    row("area exponent in sigma_A", AREA_EXPONENT_SIGMA, b1.0 + b1.1);
    row("b2 for delta alpha", B2_ALPHA, b2.0);
    row("b2 for delta delta", B2_DELTA, b2.1);
    row(
        "area exponent in cadence",
        AREA_EXPONENT_CADENCE,
        b2.0 + b2.1,
    );
    for ((days, pub_ra, pub_dec), w) in BOUNDS_DEG.iter().zip(&study.by_cadence) {
        row(
            &format!("every {days} d: delta alpha bound (deg)"),
            *pub_ra,
            w.delta_ra_deg,
        );
        row(
            &format!("every {days} d: delta delta bound (deg)"),
            *pub_dec,
            w.delta_dec_deg,
        );
    }
}

/// The same table from the Fisher forecast, which takes a second.
fn fisher_study(noise: f64) {
    println!("\nFisher forecast, mean over the five sky positions (--full for the MCMC):");
    let sens = sky_sensitivities(Model::Direct);
    let (ra, dec) = mean_localisation(&sens, noise, 1);
    row("Eq 5  k for delta alpha (deg)", K_ALPHA_DEG, ra);
    row("Eq 5  k for delta delta (deg)", K_DELTA_DEG, dec);
    row("Eq 6  box area (deg^2)", AREA_DEG2, 4.0 * ra * dec);
    let (ra3, dec3) = mean_localisation(&sens, noise / 3.0, 1);
    row(
        "box area, sigma_A three times better (deg^2)",
        AREA_3X_DEG2,
        4.0 * ra3 * dec3,
    );
    let by_noise: Vec<(f64, f64)> = NOISE_FACTORS
        .iter()
        .map(|f| mean_localisation(&sens, noise / f, 1))
        .collect();
    let x: Vec<f64> = NOISE_FACTORS.iter().map(|f| 1.0 / f).collect();
    let b1_ra = log_slope(&x, &by_noise.iter().map(|v| v.0).collect::<Vec<_>>());
    let b1_dec = log_slope(&x, &by_noise.iter().map(|v| v.1).collect::<Vec<_>>());
    row("b1 for delta alpha", B1_ALPHA, b1_ra);
    row("b1 for delta delta", B1_DELTA, b1_dec);
    row(
        "area exponent in sigma_A",
        AREA_EXPONENT_SIGMA,
        b1_ra + b1_dec,
    );
    let by_cadence: Vec<(f64, f64)> = CADENCES_DAYS
        .iter()
        .map(|&c| mean_localisation(&sens, noise, c))
        .collect();
    let x: Vec<f64> = CADENCES_DAYS.iter().map(|&c| c as f64).collect();
    let b2_ra = log_slope(&x, &by_cadence.iter().map(|v| v.0).collect::<Vec<_>>());
    let b2_dec = log_slope(&x, &by_cadence.iter().map(|v| v.1).collect::<Vec<_>>());
    row("b2 for delta alpha", B2_ALPHA, b2_ra);
    row("b2 for delta delta", B2_DELTA, b2_dec);
    row(
        "area exponent in cadence",
        AREA_EXPONENT_CADENCE,
        b2_ra + b2_dec,
    );
}
