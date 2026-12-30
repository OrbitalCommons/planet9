//! Headline reproduction of Bucko, Soyuer & Zwick (2023), arXiv:2303.16830.
//!
//! The order-of-magnitude numbers of Section 2.2 reproduce. The MCMC
//! localisation is forecast here with a Fisher matrix on our own cruise arc;
//! it lands within a factor of about 3 of the published widths and does not
//! show the paper's steeper-than-linear noise scaling. Those tests assert
//! what our model gives (to 10%, so a regression is caught) and record the
//! ratio to the published value.

use nalgebra::DMatrix;
use p9_2023_uranus_ranging::cruise::{
    fiducial_params, Cruise, Model, I_GM9, I_JUPITER, I_NEPTUNE, I_SATURN, I_SUN, I_URANUS,
};
use p9_2023_uranus_ranging::estimates::{angular_shift_muas, direct_acceleration, displacement_m};
use p9_2023_uranus_ranging::forecast::{
    forecast, log_slope, mean_localisation, range_rate_noise, sensitivities, sky_sensitivities,
};
use p9_2023_uranus_ranging::reference::*;
use p9_core::constants::AU_M;
use std::sync::OnceLock;

fn direct() -> &'static Vec<DMatrix<f64>> {
    static S: OnceLock<Vec<DMatrix<f64>>> = OnceLock::new();
    S.get_or_init(|| sky_sensitivities(Model::Direct))
}

fn noise() -> f64 {
    range_rate_noise(SIGMA_A_CASSINI)
}

fn within(label: &str, ours: f64, expected: f64, tol: f64) {
    eprintln!("{label}: {ours:.4}");
    assert!(
        (ours / expected - 1.0).abs() < tol,
        "{label}: {ours} is not within {tol} of {expected}"
    );
}

#[test]
fn eq2_acceleration_from_planet_nine() {
    // 5.3e-13 m/s², two significant figures: 1%.
    let a9 = direct_acceleration(M9_EARTH, D9_AU);
    eprintln!("A9 = {a9:.3e} m/s^2 (paper {A9_M_S2:.1e})");
    assert!((a9 / A9_M_S2 - 1.0).abs() < 0.01);
}

#[test]
fn displacement_over_ten_years() {
    // "roughly ~20 km within ~10 yr": a t²/2 is 26 km, ratio 1.3. An
    // order-of-magnitude statement, held to 40%.
    let km = displacement_m(direct_acceleration(M9_EARTH, D9_AU), DISPLACEMENT_YEARS) / 1e3;
    eprintln!(
        "displacement {km:.1} km (paper ~{DISPLACEMENT_KM}), ratio {:.2}",
        km / DISPLACEMENT_KM
    );
    assert!((km / DISPLACEMENT_KM - 1.0).abs() < 0.4);
}

#[test]
fn integrated_cruise_is_displaced_by_about_twenty_km() {
    // The same number from the integrator: the nine-year arc with and
    // without Planet 9 ends 19 km apart.
    let with = fiducial_params(M9_EARTH, D9_AU, 40.0, -15.0);
    let mut without = with;
    without[I_GM9] = 0.0;
    let cruise = Cruise::uranus_orbiter_and_probe(&with, Model::Direct);
    assert_eq!(cruise.duration_days(), 3280.0);
    let end_with = cruise.trajectory(&with).last().unwrap().0;
    let end_without = cruise.trajectory(&without).last().unwrap().0;
    let km = (end_with - end_without).norm() * AU_M / 1e3;
    eprintln!("end-of-cruise displacement {km:.1} km (paper ~{DISPLACEMENT_KM})");
    assert!((km / DISPLACEMENT_KM - 1.0).abs() < 0.25, "{km}");
}

#[test]
fn eq3_uranus_orbit_shift() {
    // Eq. (3) divides 220 m by 19.8 AU and prints 14 µas; that quotient is
    // 15.3 µas. The 200 m of the preceding sentence gives 13.9 µas, so the
    // printed result follows the text, not the equation as typeset.
    let from_text = angular_shift_muas(URANUS_SHIFT_TEXT_M, URANUS_DISTANCE_AU);
    let from_equation = angular_shift_muas(URANUS_SHIFT_M, URANUS_DISTANCE_AU);
    eprintln!("200 m: {from_text:.1} uas; 220 m: {from_equation:.1} uas; paper 14");
    assert!((from_text / URANUS_SHIFT_MUAS - 1.0).abs() < 0.02);
    assert!((from_equation / URANUS_SHIFT_MUAS - 1.094).abs() < 0.01);
}

#[test]
fn localisation_is_three_times_wider_than_published() {
    // DOES NOT REPRODUCE to better than a factor of 3. Mean over the five
    // sky positions, daily data, σ_A = 3e-15:
    //   Δα ours 0.50°, published k = 0.15°  (ratio 3.3)
    //   Δδ ours 1.00°, published k = 0.36°  (ratio 2.8)
    //   box ours 2.0 deg², published 0.2 deg² (ratio 10)
    // Same order, same ordering (Δδ about twice Δα). Candidate reasons: the
    // cruise arc and planet positions are ours, not the mission document's
    // and HORIZONS'; a Fisher forecast is not an MCMC posterior width; and
    // the paper does not say how y₂ maps to range rate (a two-way link,
    // y₂ = 2v/c, would halve our widths).
    let (ra, dec) = mean_localisation(direct(), noise(), 1);
    within("delta alpha (deg)", ra, 0.50, 0.10);
    within("delta delta (deg)", dec, 1.00, 0.10);
    let (r_ra, r_dec) = (ra / K_ALPHA_DEG, dec / K_DELTA_DEG);
    eprintln!("ratios to published: {r_ra:.2}, {r_dec:.2}");
    assert!((2.0..4.5).contains(&r_ra));
    assert!((2.0..4.5).contains(&r_dec));
    // Declination is the worse-determined angle, as published (0.36/0.15).
    assert!(dec > 1.5 * ra);
    let area = 4.0 * ra * dec;
    eprintln!(
        "box {area:.2} deg^2 (paper {AREA_DEG2}), ratio {:.1}",
        area / AREA_DEG2
    );
    // The paper's 0.2 deg² is the ±1σ box of its own k values.
    assert!((4.0 * K_ALPHA_DEG * K_DELTA_DEG / AREA_DEG2 - 1.0).abs() < 0.1);
}

#[test]
fn noise_scaling_is_linear_not_the_published_power() {
    // DOES NOT REPRODUCE. Published b1 = 1.04 (Δα) and 1.51 (Δδ), area
    // ∝ σ_A^2.5 and 0.01 deg² for a three-fold better link. A Fisher
    // forecast is linear in the noise apart from the priors: ours is 0.87
    // and 0.98, area ∝ σ_A^1.85, and 0.28 deg² at three-fold (ratio 28).
    let factors = [1.0, 3.0, 10.0, 30.0];
    let widths: Vec<(f64, f64)> = factors
        .iter()
        .map(|f| mean_localisation(direct(), noise() / f, 1))
        .collect();
    let x: Vec<f64> = factors.iter().map(|f| 1.0 / f).collect();
    let b1_ra = log_slope(&x, &widths.iter().map(|w| w.0).collect::<Vec<_>>());
    let b1_dec = log_slope(&x, &widths.iter().map(|w| w.1).collect::<Vec<_>>());
    eprintln!("b1: ours {b1_ra:.2}, {b1_dec:.2}; paper {B1_ALPHA}, {B1_DELTA}");
    within("b1 alpha", b1_ra, 0.87, 0.10);
    within("b1 delta", b1_dec, 0.98, 0.10);
    assert!(b1_ra <= 1.0 + 1e-6 && b1_dec <= 1.0 + 1e-6);
    let area3 = 4.0 * widths[1].0 * widths[1].1;
    eprintln!(
        "three-fold better link: {area3:.3} deg^2 (paper {AREA_3X_DEG2}), ratio {:.0}",
        area3 / AREA_3X_DEG2
    );
    within("area at three-fold", area3, 0.276, 0.20);
    // The paper's 0.01 deg² is its own Eq. (6): 0.2 x 3^-2.5.
    assert!((AREA_DEG2 * 3.0_f64.powf(-AREA_EXPONENT_SIGMA) / AREA_3X_DEG2 - 1.28).abs() < 0.01);
}

#[test]
fn cadence_scaling() {
    // Published b2 = 0.40 (Δα) and 0.71 (Δδ). Thinning white-noise data by
    // N costs sqrt(N), so a Fisher forecast gives 0.5 less the help of the
    // priors: ours 0.44 and 0.49. Δα agrees to 10%; Δδ is shallower than
    // published (ratio 0.69).
    let cadences = [1usize, 7, 30];
    let widths: Vec<(f64, f64)> = cadences
        .iter()
        .map(|&c| mean_localisation(direct(), noise(), c))
        .collect();
    let x: Vec<f64> = cadences.iter().map(|&c| c as f64).collect();
    let b2_ra = log_slope(&x, &widths.iter().map(|w| w.0).collect::<Vec<_>>());
    let b2_dec = log_slope(&x, &widths.iter().map(|w| w.1).collect::<Vec<_>>());
    eprintln!("b2: ours {b2_ra:.2}, {b2_dec:.2}; paper {B2_ALPHA}, {B2_DELTA}");
    within("b2 alpha", b2_ra, 0.44, 0.10);
    within("b2 delta", b2_dec, 0.49, 0.10);
    assert!((b2_ra / B2_ALPHA - 1.0).abs() < 0.2);
    for ((days, pub_ra, pub_dec), (ra, dec)) in BOUNDS_DEG.iter().zip(&widths) {
        eprintln!(
            "every {days} d: ours {ra:.2}, {dec:.2} deg; paper bounds {pub_ra}, {pub_dec}; ratios {:.1}, {:.1}",
            ra / pub_ra,
            dec / pub_dec
        );
        // Weekly and monthly declination land within a factor 2 of the
        // published bounds; everything within a factor 5.
        assert!(ra / pub_ra < 5.5 && dec / pub_dec < 5.5);
    }
}

#[test]
fn section_3_1_which_masses_the_cruise_constrains() {
    // Qualitative statements of Section 3.1, in units of σ₀ (the prior is a
    // flat ±4σ₀, i.e. 2.31σ₀ rms):
    //  - "most sensitive to ... Jupiter and Uranus"; Uranus improved "by a
    //    factor of more than 100";
    //  - Sun and Saturn "a few times stronger" than Park et al. (2021);
    //  - "not very sensitive to the mass of Neptune within the assumed
    //    prior";
    //  - GM₉ and d₉ strongly correlated because the signal goes as
    //    GM₉/d₉².
    let p = fiducial_params(M9_EARTH, D9_AU, 40.0, -15.0);
    let cruise = Cruise::uranus_orbiter_and_probe(&p, Model::Direct);
    let f = forecast(&sensitivities(&cruise, &p), noise(), 1);
    let (sun, jup, sat, ura, nep) = (
        f.gm_in_sigma_0(I_SUN),
        f.gm_in_sigma_0(I_JUPITER),
        f.gm_in_sigma_0(I_SATURN),
        f.gm_in_sigma_0(I_URANUS),
        f.gm_in_sigma_0(I_NEPTUNE),
    );
    eprintln!("GM in sigma_0: Sun {sun:.3} Jupiter {jup:.4} Saturn {sat:.3} Uranus {ura:.5} Neptune {nep:.2}");
    assert!(1.0 / ura > URANUS_GM_IMPROVEMENT, "Uranus {ura}");
    assert!(1.0 / jup > URANUS_GM_IMPROVEMENT, "Jupiter {jup}");
    assert!((1.5..10.0).contains(&(1.0 / sun)), "Sun {sun}");
    assert!((1.5..10.0).contains(&(1.0 / sat)), "Saturn {sat}");
    assert!(nep > 2.2, "Neptune {nep} should stay at its prior");
    let (dm, dd) = (
        f.delta_mass_earth() / M9_EARTH,
        f.delta_distance_au() / D9_AU,
    );
    eprintln!(
        "Planet 9: mass +-{:.0}%, distance +-{:.0}%",
        dm * 100.0,
        dd * 100.0
    );
    // Along GM₉ ∝ d₉² the fractional mass error is twice the distance one.
    assert!((dm / dd - 2.0).abs() < 0.3, "{}", dm / dd);
}

#[test]
fn tide_only_signal_is_an_order_of_magnitude_weaker() {
    // OURS ONLY, not a published number. If Planet 9 pulls on the Sun (and
    // with it the Earth and the antenna) as well as on the spacecraft, only
    // the tide remains and the same forecast gives several degrees in α and
    // tens of degrees in δ. At that width the Fisher matrix is outside its
    // linear range, so this is an indication, asserted only as "more than
    // five times worse".
    let tidal = sky_sensitivities(Model::Tidal);
    let (ra_t, dec_t) = mean_localisation(&tidal, noise(), 1);
    let (ra, dec) = mean_localisation(direct(), noise(), 1);
    eprintln!("tide only: {ra_t:.1}, {dec_t:.1} deg against {ra:.2}, {dec:.2} deg");
    assert!(ra_t > 5.0 * ra && dec_t > 5.0 * dec);
}
