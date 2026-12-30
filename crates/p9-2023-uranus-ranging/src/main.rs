//! Prints the numbers of Bucko, Soyuer & Zwick (2023) next to ours.

use p9_2023_uranus_ranging::cruise::{
    fiducial_params, Cruise, Model, I_JUPITER, I_NEPTUNE, I_SATURN, I_SUN, I_URANUS,
};
use p9_2023_uranus_ranging::estimates::{angular_shift_muas, direct_acceleration, displacement_m};
use p9_2023_uranus_ranging::forecast::{
    forecast, log_slope, mean_localisation, range_rate_noise, sensitivities, sky_sensitivities,
};
use p9_2023_uranus_ranging::reference::*;
use p9_core::constants::{AU_KM, DAY_S};

fn row(label: &str, published: f64, ours: f64) {
    println!(
        "{label:<52} {published:>10.3e} {ours:>10.3e} {:>6.2}",
        ours / published
    );
}

fn main() {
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

    let f = forecast(&sensitivities(&cruise, &p), noise, 1);
    println!("\nFisher forecast at (40, -15) deg, daily, Cassini-era noise:");
    println!("  GM uncertainties in sigma_0 (prior 2.31): Sun {:.3}, Jupiter {:.4}, Saturn {:.3}, Uranus {:.5}, Neptune {:.2}",
        f.gm_in_sigma_0(I_SUN), f.gm_in_sigma_0(I_JUPITER), f.gm_in_sigma_0(I_SATURN),
        f.gm_in_sigma_0(I_URANUS), f.gm_in_sigma_0(I_NEPTUNE));
    println!(
        "  Planet 9: mass +-{:.2} Earth masses, distance +-{:.0} AU",
        f.delta_mass_earth(),
        f.delta_distance_au()
    );

    let sens = sky_sensitivities(Model::Direct);
    let (ra, dec) = mean_localisation(&sens, noise, 1);
    println!("\nMean over the five sky positions:");
    row("Eq 5  k for delta alpha (deg)", K_ALPHA_DEG, ra);
    row("Eq 5  k for delta delta (deg)", K_DELTA_DEG, dec);
    row("Eq 6  box area (deg^2)", AREA_DEG2, 4.0 * ra * dec);
    let (ra3, dec3) = mean_localisation(&sens, noise / 3.0, 1);
    row(
        "box area, sigma_A three times better (deg^2)",
        AREA_3X_DEG2,
        4.0 * ra3 * dec3,
    );

    let factors = [1.0, 3.0, 10.0, 30.0];
    let by_noise: Vec<(f64, f64)> = factors
        .iter()
        .map(|f| mean_localisation(&sens, noise / f, 1))
        .collect();
    let x: Vec<f64> = factors.iter().map(|f| 1.0 / f).collect();
    let b1_ra = log_slope(&x, &by_noise.iter().map(|v| v.0).collect::<Vec<_>>());
    let b1_dec = log_slope(&x, &by_noise.iter().map(|v| v.1).collect::<Vec<_>>());
    row("b1 for delta alpha", B1_ALPHA, b1_ra);
    row("b1 for delta delta", B1_DELTA, b1_dec);
    row(
        "area exponent in sigma_A",
        AREA_EXPONENT_SIGMA,
        b1_ra + b1_dec,
    );

    let cadences = [1usize, 7, 30];
    let by_cadence: Vec<(f64, f64)> = cadences
        .iter()
        .map(|&c| mean_localisation(&sens, noise, c))
        .collect();
    let x: Vec<f64> = cadences.iter().map(|&c| c as f64).collect();
    let b2_ra = log_slope(&x, &by_cadence.iter().map(|v| v.0).collect::<Vec<_>>());
    let b2_dec = log_slope(&x, &by_cadence.iter().map(|v| v.1).collect::<Vec<_>>());
    row("b2 for delta alpha", B2_ALPHA, b2_ra);
    row("b2 for delta delta", B2_DELTA, b2_dec);
    row(
        "area exponent in cadence",
        AREA_EXPONENT_CADENCE,
        b2_ra + b2_dec,
    );
    for ((days, pub_ra, pub_dec), (ra, dec)) in BOUNDS_DEG.iter().zip(&by_cadence) {
        row(
            &format!("every {days} d: delta alpha bound (deg)"),
            *pub_ra,
            *ra,
        );
        row(
            &format!("every {days} d: delta delta bound (deg)"),
            *pub_dec,
            *dec,
        );
    }

    let tidal = sky_sensitivities(Model::Tidal);
    let (ra_t, dec_t) = mean_localisation(&tidal, noise, 1);
    println!("\nOurs only: if Planet 9 also pulls on the Sun (tide only):");
    println!("  delta alpha {ra_t:.2} deg, delta delta {dec_t:.2} deg ({:.0}x and {:.0}x the direct model)", ra_t / ra, dec_t / dec);
}
