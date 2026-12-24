//! Headline reproduction of Gomes & Bernstein (2025), arXiv:2410.16348.
//!
//! Only the parametric layer of the paper is reproduced (see the crate
//! documentation): the survey figure of merit σ_tot and the Fisher σ_M maps
//! behind the "5σ over 90% of the sky" headline are not. Numbers the paper
//! introduces with "≈" are held to 5-15%; exact arithmetic to round-off.

use p9_2024_occultation_network::array::*;
use p9_2024_occultation_network::reference::*;
use p9_2024_occultation_network::tides::{drift_m, integrate, PlanetX};
use p9_core::constants::AU_M;

fn assert_ratio(label: &str, ours: f64, published: f64, tol: f64) {
    let ratio = ours / published;
    eprintln!("{label}: ours {ours:.4e}, published {published:.4e}, ratio {ratio:.3}");
    assert!(
        (ratio - 1.0).abs() < tol,
        "{label}: ratio {ratio:.3} outside {tol}"
    );
}

fn planet_x() -> PlanetX {
    PlanetX {
        mass_earth: PLANET_X_EARTH,
        distance_au: PLANET_X_AU,
    }
}

#[test]
fn eq1_capital_cost() {
    assert_ratio(
        "100 x 0.5 m",
        capital_cost_usd(100.0, 0.5),
        COST_100_STATIONS_USD,
        1e-12,
    );
    // "≈ $15 million": Eq. (1) gives $15.7M for 200 telescopes of 0.4 m.
    assert_ratio(
        "200 x 0.4 m",
        capital_cost_usd(200.0, 0.4),
        COST_HEADLINE_USD,
        0.05,
    );
    // "an $8M array": $7.84M.
    assert_ratio(
        "100 x 0.4 m",
        capital_cost_usd(100.0, 0.4),
        COST_TNO_ARRAY_USD,
        0.03,
    );
    // "equivalent to a ≈ 6 m telescope": 5.66 m.
    assert_ratio(
        "equivalent aperture",
        equivalent_aperture_m(200.0, 0.4),
        EQUIVALENT_APERTURE_M,
        0.06,
    );
}

#[test]
fn fresnel_scale_and_crossing_time() {
    let f = fresnel_scale_m(A_MBA_AU);
    assert_ratio("Fresnel scale", f, FRESNEL_MBA_M, 0.01);
    // "11 ms": 341.6 m at 30 km/s is 11.4 ms.
    assert_ratio("crossing time", f / V_PERP_M_S, FRESNEL_TIME_MBA_S, 0.05);
    // "the 2× increase in Earth-occulter distance changes the Fresnel
    // scale by only sqrt(2)".
    assert_ratio(
        "Trojan / main belt",
        fresnel_scale_m(A_TROJAN_AU) / f,
        2.0_f64.sqrt(),
        1e-12,
    );
}

#[test]
fn eq4_event_rate() {
    // Eq. (4) prefactor "≈ 10": ours 9.8.
    let n = expected_events(
        SURVEY_YEARS,
        DUTY_CYCLE,
        18.0,
        A_MBA_AU,
        EVENTS_REFERENCE_WIDTH_KM,
    );
    assert_ratio("events, reference case", n, EVENTS_REFERENCE, 0.05);
    // The duty cycle is 0.32 x 0.65.
    assert_ratio(
        "duty cycle",
        VISIBLE_FRACTION * WEATHER_FACTOR,
        DUTY_CYCLE,
        0.02,
    );
    // "the sky area subtended by the annual track of a Trojan is 4× lower".
    assert_ratio(
        "area factor",
        annual_swept_area_deg2(A_MBA_AU, 1.0) / annual_swept_area_deg2(A_TROJAN_AU, 1.0),
        TROJAN_AREA_FACTOR,
        0.05,
    );
    // "a Trojan of a given size is 3 mag fainter".
    assert_ratio(
        "Trojan dimming",
        fainter_by_mag(A_MBA_AU, A_TROJAN_AU),
        TROJAN_FAINTER_MAG,
        0.02,
    );
}

#[test]
fn trojans_and_tnos_are_starved_on_a_200_km_array() {
    // Section 3.3: "the Trojans and particularly the TNOs will be starved
    // for occultations, with <N_e> < 4 unless we increase the array length
    // well beyond 200 km."
    for a in [A_TROJAN_AU, A_TNO_AU] {
        let n = expected_events(SURVEY_YEARS, DUTY_CYCLE, 18.0, a, 200.0);
        eprintln!("a = {a} AU: {n:.3} events at G < 18");
        assert!(n < EVENTS_NEEDED);
    }
    // Section 3.6: 100 telescopes at 100 km reach four events per TNO "for
    // m_G ≈ 19": ours 19.13.
    let m = magnitude_for_events(
        EVENTS_NEEDED,
        SURVEY_YEARS,
        DUTY_CYCLE,
        A_TNO_AU,
        TNO_ARRAY.0 * TNO_ARRAY.1,
    );
    eprintln!("TNO array: four events at G = {m:.2} (paper ~{TNO_FOUR_EVENTS_MAG})");
    assert!((m - TNO_FOUR_EVENTS_MAG).abs() < 0.3);
}

#[test]
fn timing_scheduling_and_yield_arithmetic() {
    assert_ratio("1 ms", V_PERP_M_S * 1.0e-3, TIMING_ERROR_1MS_M, 1e-12);
    // "systematic timing errors be kept below 1 microsecond": 1 µs is
    // 3 cm, two thirds of the 4.4 cm σ_tot it must not spoil.
    assert_ratio(
        "1 us over sigma_tot",
        V_PERP_M_S * 1.0e-6 / SIGMA_TOT_MBA_M,
        0.68,
        0.01,
    );
    assert_ratio(
        "slots per hour",
        200.0 * 60.0 / MINUTES_PER_EVENT,
        EVENTS_PER_HOUR,
        1e-12,
    );
    // "≈ 0.1" and "≈ 40%": 0.107 and 0.368.
    assert_ratio("lost at f = 0.5", fraction_lost(0.5), LOSS_AT_HALF, 0.10);
    assert_ratio("lost at f = 1", fraction_lost(1.0), LOSS_AT_ONE, 0.10);
    assert_ratio("TNO shapes", TNO_FRACTION * TNO_KNOWN, TNO_SHAPES, 1e-12);
    // "~9000 km": 8700 km.
    assert_ratio(
        "300 mas at 40 AU",
        subtended_km(300.0, 40.0),
        TNO_PATH_UNCERTAINTY_KM,
        0.05,
    );
}

#[test]
fn section_3_4_apsidal_precession_shift() {
    // "a shift of ≈ 5 e_T meters from apsidal precession over 10 years":
    // ours 4.5 e_T m (ratio 0.90), the largest along-track displacement
    // 2 a e Δϖ for the precession rate averaged over perihelion direction.
    let per_e = planet_x().precession_shift_m_per_e(A_MBA_AU, SURVEY_YEARS);
    assert_ratio(
        "shift per unit e (m)",
        per_e,
        PRECESSION_SHIFT_M_PER_E,
        0.15,
    );
}

#[test]
fn section_3_4_quadrupole_oscillation_is_twice_the_published_amplitude() {
    // DOES NOT REPRODUCE to better than a factor of 2. Published "≈ ±10 cm
    // on each orbit"; the forced twice-per-orbit solution has a radial
    // amplitude ε a = 20 cm and an along-track amplitude (11/8) ε a = 28 cm
    // for a perturber in the orbital plane (two thirds of that averaged
    // over the sky). ε a / 2 = 10 cm is what treating the orbit as a simple
    // oscillator of frequency n driven at 2n gives, which may be the
    // published estimate. Order of magnitude agrees.
    let x = planet_x();
    let radial = x.quadrupole_radial_m(A_MBA_AU);
    let along = x.quadrupole_along_track_m(A_MBA_AU);
    eprintln!(
        "radial {radial:.3} m, along-track {along:.3} m; published {QUADRUPOLE_AMPLITUDE_M} m; ratios {:.2}, {:.2}",
        radial / QUADRUPOLE_AMPLITUDE_M,
        along / QUADRUPOLE_AMPLITUDE_M
    );
    assert!((radial - 0.2005).abs() < 0.002);
    assert!((radial / QUADRUPOLE_AMPLITUDE_M - 2.0).abs() < 0.05);
    assert!((along / QUADRUPOLE_AMPLITUDE_M).log10().abs() < 0.5);
}

#[test]
fn section_3_5_trojan_scalings() {
    // "factors of 5.6 and 16 larger for Trojans than MBAs".
    let x = planet_x();
    assert_ratio(
        "precession shift",
        x.precession_shift_m_per_e(A_TROJAN_AU, SURVEY_YEARS)
            / x.precession_shift_m_per_e(A_MBA_AU, SURVEY_YEARS),
        TROJAN_PRECESSION_FACTOR,
        0.02,
    );
    assert_ratio(
        "oscillation",
        x.quadrupole_radial_m(A_TROJAN_AU) / x.quadrupole_radial_m(A_MBA_AU),
        TROJAN_QUADRUPOLE_FACTOR,
        1e-9,
    );
}

#[test]
fn closed_forms_agree_with_direct_integration() {
    // The two main-belt signals above, from an Encke integration of the
    // perturbed orbit: the forced radial oscillation of a circular orbit
    // and the apsidal rotation of an e = 0.15 orbit for four perihelion
    // directions, each to 1%.
    let x = planet_x();
    let circular = integrate(&x, A_MBA_AU, 0.0, 0.0, 4);
    assert_ratio(
        "forced oscillation",
        -circular.radial_cos2 * AU_M,
        x.quadrupole_radial_m(A_MBA_AU),
        0.01,
    );
    let mut mean = 0.0;
    for delta_deg in [0.0_f64, 45.0, 90.0, 135.0] {
        let delta = delta_deg.to_radians();
        let run = integrate(&x, A_MBA_AU, 0.15, delta, 5);
        let rate = run.apsidal_rotation / run.duration_days;
        assert_ratio(
            &format!("precession, perihelion at {delta_deg} deg"),
            rate,
            x.precession_rate(A_MBA_AU, 0.15, delta),
            0.01,
        );
        mean += rate / 4.0;
    }
    assert_ratio(
        "mean precession",
        mean,
        x.mean_precession_rate(A_MBA_AU, 0.15),
        0.01,
    );
}

#[test]
fn section_3_6_tno_deflection_is_250_times_smaller_than_published() {
    // DOES NOT REPRODUCE. Published: "A Planet X at 800 AU will cause a
    // deflection of ≈ 180 km over 10 years". The tide of 5 Earth masses at
    // 800 AU on a body 42 AU from the Sun is at most 2 G M r / d³ =
    // 1.46e-14 m/s², i.e. 0.73 km in ten years: ratio 0.004. The planet's
    // whole pull, G M / d², would give 6.9 km (ratio 0.04), and that is not
    // observable because the Sun and the observer fall with the target.
    // We do not know how 180 km was obtained.
    let x = planet_x();
    let tide = drift_m(x.tidal_acceleration_m_s2(A_TNO_AU), SURVEY_YEARS);
    let whole = drift_m(x.direct_acceleration_m_s2(), SURVEY_YEARS);
    eprintln!(
        "tide {tide:.1} m (ratio {:.4}), whole pull {whole:.0} m (ratio {:.3}), published {TNO_DEFLECTION_M} m",
        tide / TNO_DEFLECTION_M,
        whole / TNO_DEFLECTION_M
    );
    assert!((tide / 727.5 - 1.0).abs() < 0.01);
    assert!((whole / 6929.0 - 1.0).abs() < 0.01);
    assert!((TNO_DEFLECTION_M / tide - 247.0).abs() < 5.0);
    // Against the published σ_tot = 1.3 km of the trans-Neptunian array the
    // published deflection is 140σ and ours is below 1σ.
    assert_ratio(
        "published deflection over sigma_tot",
        TNO_DEFLECTION_M / SIGMA_TOT_TNO_M,
        138.5,
        0.01,
    );
    assert_ratio(
        "our tide over sigma_tot",
        tide / SIGMA_TOT_TNO_M,
        0.56,
        0.02,
    );
    // It is still far larger than the main-belt signals, as the paper says.
    assert!(tide > 100.0 * x.precession_shift_m_per_e(A_MBA_AU, SURVEY_YEARS));
}

#[test]
fn section_5_detection_threshold() {
    // "A 5σ detection of a 5 M⊕ body at 800 AU ... is achieved if
    // σ_M = 0.125 M⊕ (the tidal field of such a planet would be 8 times
    // weaker than an equal mass at 400 AU)."
    let weaker = (PLANET_X_AU / FISHER_DISTANCE_AU).powi(3);
    assert_eq!(weaker, 8.0);
    assert_ratio(
        "sigma_M",
        PLANET_X_EARTH / weaker / 5.0,
        SIGMA_M_THRESHOLD_EARTH,
        1e-12,
    );
    // Consistency only, using the PUBLISHED σ_tot (not reproduced here):
    // the 20 cm oscillation is 4.6 σ_tot and the precession shift of an
    // e = 0.15 asteroid is 15 σ_tot, the right order for a 5σ detection
    // once degeneracies are marginalised.
    let x = planet_x();
    let oscillation = x.quadrupole_radial_m(A_MBA_AU) / SIGMA_TOT_MBA_M;
    let precession = 0.15 * x.precession_shift_m_per_e(A_MBA_AU, SURVEY_YEARS) / SIGMA_TOT_MBA_M;
    eprintln!(
        "signal / published sigma_tot: oscillation {oscillation:.1}, precession {precession:.1}"
    );
    assert!((2.0..10.0).contains(&oscillation));
    assert!(precession > 5.0);
}
