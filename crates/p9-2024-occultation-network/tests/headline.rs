//! Survey cases in this file retain the legacy fixed-0.10 albedo control.
//! The default catalogue-based survey and its persistent headline miss are
//! tested separately in `albedo_survey.rs`.
//!
//! Headline reproduction of Gomes & Bernstein (2025), arXiv:2410.16348.
//!
//! Every headline number is compared with the published one. Numbers the
//! paper introduces with "≈" are held to 5-15% and exact arithmetic to
//! round-off. Where the model built from the paper's stated inputs does not
//! give the published value, the test asserts what the model gives, prints
//! the ratio, and its comment says which input is missing. Those are:
//!
//! * σ_tot of the Trojan survey (1.4× published) and of the trans-Neptunian
//!   array (70× smaller than published);
//! * the σ_M sky map: 1.65× the published σ_M, so 5σ over 9% of the sky
//!   rather than over 90%;
//! * "≈ ±10 cm" and "≈ 180 km" of Sections 3.4 and 3.6.
//!
//! The paper-scale survey runs are `#[ignore]`d; the default suite runs the
//! same code on a subsample.

use p9_2024_occultation_network::albedo::Albedo;
use p9_2024_occultation_network::array::*;
use p9_2024_occultation_network::fisher::{
    KboFloor, Nuisance, SharedFisher, SkySummary, SIGMA_DETECTION,
};
use p9_2024_occultation_network::noise::{
    absolute_magnitude, sigma_gaia_along_m, sigma_photon_m, sky_rate_hz, star_rate_hz,
    ALBEDO_DEFAULT,
};
use p9_2024_occultation_network::parametric::Scenario;
use p9_2024_occultation_network::population::Population;
use p9_2024_occultation_network::reference::*;
use p9_2024_occultation_network::stars::Stars;
use p9_2024_occultation_network::survey::{Array, Outcome, Survey};
use p9_2024_occultation_network::tides::{drift_m, envelope, integrate, rescaled, PlanetX};
use p9_core::constants::AU_M;
use std::sync::OnceLock;

fn assert_ratio(label: &str, ours: f64, published: f64, tol: f64) {
    let ratio = ours / published;
    eprintln!("{label}: ours {ours:.4e}, published {published:.4e}, ratio {ratio:.3}");
    assert!(
        (ratio - 1.0).abs() < tol,
        "{label}: ratio {ratio:.3} outside {tol}"
    );
}

/// A documented miss: the model's value, held to `tol`, next to the
/// published one.
fn assert_model(label: &str, ours: f64, model: f64, tol: f64, published: f64) {
    eprintln!(
        "{label}: ours {ours:.4e}, published {published:.4e}, ratio {:.3} (DOES NOT REPRODUCE)",
        ours / published
    );
    assert!(
        (ours / model - 1.0).abs() < tol,
        "{label}: {ours:.4e} is not the documented {model:.4e}"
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
fn fig1_usable_populations() {
    // The star ending the main-belt curve of Fig. 1: the LSST Science Book
    // size distribution cut at m = 24.4 gives 3.58 million.
    assert_ratio(
        "usable main-belt asteroids",
        Population::MainBelt.usable(),
        MBA_USABLE,
        0.05,
    );
    // Section 3.6: the faintest LSST trans-Neptunian objects are "near
    // d_T = 100 km": 98 km.
    assert_ratio(
        "smallest TNO (km)",
        Population::Tno.smallest_diameter_km(),
        TNO_SMALLEST_KM,
        0.05,
    );
    assert_ratio("LSST TNOs", Population::Tno.usable(), TNO_KNOWN, 1e-9);
}

#[test]
fn fig2_single_event_noise() {
    // Appendix B (Eqs. B8-B13) for the left panel of Fig. 2: a 3 km body at
    // 2.6 AU, 0.5 m telescope, dark sky. The curve is read off the plot, so
    // 15%.
    let fresnel = fresnel_scale_m(A_MBA_AU);
    for (m, published) in FIG2_PHOTON_NOISE_M {
        let ours = sigma_photon_m(
            3000.0,
            fresnel,
            V_PERP_M_S,
            star_rate_hz(m, 0.5),
            sky_rate_hz(0.5, 1.0),
        );
        assert_ratio(&format!("photon noise at G = {m}"), ours, published, 0.15);
    }
    // The Gaia DR5 curve, from the ESA science-performance formula the
    // paper cites.
    for (m, published) in FIG2_GAIA_M {
        assert_ratio(
            &format!("Gaia DR5 at G = {m}"),
            sigma_gaia_along_m(m, A_MBA_AU),
            published,
            0.15,
        );
    }
}

#[test]
fn fig3_detection_curve_is_not_the_appendix_b_curve() {
    // DOES NOT REPRODUCE, and the paper disagrees with itself here. The
    // σ_γ = d_T / 4 curve drawn in Fig. 3 lies brighter than Eq. (B11)
    // with the Appendix B zero points gives: by 0.35 mag for a 0.68 km
    // body, 0.50 mag at 1 km and 0.73 mag at 3 km, although the same
    // Eq. (B11) reproduces Fig. 2 (previous test). The plotting code is
    // not published. Our survey therefore detects somewhat fainter stars
    // than the paper's Fig. 3 shows.
    let scenario = Scenario::main_belt(5.0);
    let documented = [0.35, 0.50, 0.73];
    let differences = FIG3_DETECTION_LIMIT.map(|(d_km, published)| {
        let ours = scenario.detection_limit_mag(absolute_magnitude(d_km, ALBEDO_DEFAULT));
        eprintln!(
            "d = {d_km} km: detected to G = {ours:.2}, Fig. 3 {published}, difference {:+.2}",
            ours - published
        );
        ours - published
    });
    for (difference, expected) in differences.into_iter().zip(documented) {
        assert!((difference - expected).abs() < 0.15);
    }
}

#[test]
fn section_3_4_sigma_tot_main_belt() {
    // Published 4.4 cm (Fig. 3; D = 2 km in the caption, 5 km in the panel
    // label). Eq. (2) over the LSST size distribution, Eq. (4) event rates,
    // Appendix B noise, Gaia DR5 and 5% shape noise: 3.8 cm and 3.7 cm.
    for spacing_km in [2.0, 5.0] {
        let merit = Scenario::main_belt(spacing_km).evaluate();
        eprintln!(
            "D = {spacing_km} km: {:.3e} events detected, {:.3e} counted on {:.3e} bodies; peak at {:.2} km, G = {:.2}",
            merit.events_detected,
            merit.events_counted,
            merit.bodies_contributing,
            merit.peak_diameter_km,
            merit.peak_star_mag
        );
        assert_ratio(
            &format!("sigma_tot, main belt, D = {spacing_km} km (m)"),
            merit.sigma_tot_m,
            SIGMA_TOT_MBA_M,
            0.20,
        );
        // Fig. 3: the information peaks near 1.3 km and G = 16.8.
        assert_ratio(
            "peak diameter (km)",
            merit.peak_diameter_km,
            FIG3_PEAK.0,
            0.30,
        );
        assert!((merit.peak_star_mag - FIG3_PEAK.1).abs() < 0.5);
    }
}

#[test]
fn section_3_5_sigma_tot_trojans_is_above_published() {
    // DOES NOT REPRODUCE to better than 40%. Published 23 cm, "≈ 5× less
    // sensitive" than the main belt; ours 31 cm and 8.6×. The Trojan size
    // distribution is printed in neither this paper nor Gomes et al.
    // (2023): it is read off Fig. 1 as 2.0e5 bodies at the LSST limit with
    // a slope of 0.50 dex/mag. σ_tot ∝ N^(-1/2) at fixed slope, so the
    // published value needs 1.9× that many bodies of every size, or a
    // different albedo: not something a reading of Fig. 1 can settle.
    let trojan = Scenario::trojan().evaluate().sigma_tot_m;
    let main_belt = Scenario::main_belt(5.0).evaluate().sigma_tot_m;
    assert_model(
        "sigma_tot, Trojans (m)",
        trojan,
        0.314,
        0.03,
        SIGMA_TOT_TROJAN_M,
    );
    assert_model(
        "Trojan / main-belt sigma_tot",
        trojan / main_belt,
        8.56,
        0.03,
        TROJAN_OVER_MBA_SIGMA_TOT,
    );
}

#[test]
fn section_3_6_sigma_tot_tno_is_70_times_below_published() {
    // DOES NOT REPRODUCE. Published 1.34 km (Fig. 5); the stated inputs
    // give 19 m. With 30,000 bodies of at least 98 km, shape noise is at
    // least 4.9 km per event, so 1.34 km is the information of at most
    // (4.9 / 1.34)² ≈ 13 events. Eq. (4) with the stated array
    // (100 × 100 km) gives each of those bodies four events on stars
    // brighter than G = 19.1, and Appendix B detects them to G ≈ 20: about
    // 4e5 events in all. The published figure is therefore not Eq. (2)
    // evaluated on the published inputs; what was weighted differently in
    // Fig. 5 is not stated.
    let merit = Scenario::tno().evaluate();
    eprintln!(
        "TNO array: {:.3e} events detected, {:.3e} counted",
        merit.events_detected, merit.events_counted
    );
    assert_model(
        "sigma_tot, TNOs (m)",
        merit.sigma_tot_m,
        19.3,
        0.03,
        SIGMA_TOT_TNO_M,
    );
    let floor_m = 0.05 * 1.0e3 * Population::Tno.smallest_diameter_km();
    let events_implied = (floor_m / SIGMA_TOT_TNO_M).powi(2);
    eprintln!("published sigma_tot is {events_implied:.0} events at the shape-noise floor");
    assert!(events_implied < 30.0);
    assert!(merit.events_counted > 1.0e5);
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
fn section_3_4_ten_centimetres_is_the_2023_estimate_rescaled() {
    // Published "≈ ±10 cm on each orbit". Gomes et al. (2023) Eq. (9)
    // estimates the oscillation as ε d_T / 4, "≈ 6 m" for 5 Earth masses at
    // 400 AU acting at 5.2 AU, with along-track motion twice the radial.
    // Moved to 800 AU and 2.6 AU by the d_T⁴ rule of Section 3 that is
    // 9.4 cm along the track; evaluated rather than rescaled, ε a / 2 =
    // 10.0 cm. That is the published number.
    let x = planet_x();
    let from_2023 = envelope::ALONG_OVER_RADIAL
        * rescaled(envelope::QUADRUPOLE_M, &x, A_MBA_AU, 4, SURVEY_YEARS, 0);
    assert_ratio(
        "2023 estimate rescaled (m)",
        from_2023,
        QUADRUPOLE_AMPLITUDE_M,
        0.10,
    );
    assert_ratio(
        "eps a / 2 (m)",
        envelope::ALONG_OVER_RADIAL * x.envelope_quadrupole_m(A_MBA_AU),
        QUADRUPOLE_AMPLITUDE_M,
        0.01,
    );
    // DOES NOT REPRODUCE from the paper's own stated tide: the forced
    // twice-per-orbit response of an orbit to it is ε a = 20 cm radially
    // and (11/8) ε a = 28 cm along the track for a planet in the orbital
    // plane, which direct integration confirms below. The published value
    // is the earlier order-of-magnitude estimate; ours follows from the
    // stated assumptions and is 2 to 2.8 times larger.
    let radial = x.quadrupole_radial_m(A_MBA_AU);
    let along = x.quadrupole_along_track_m(A_MBA_AU);
    assert_model(
        "radial oscillation (m)",
        radial,
        0.2005,
        0.01,
        QUADRUPOLE_AMPLITUDE_M,
    );
    assert_model(
        "along-track oscillation (m)",
        along,
        0.2757,
        0.01,
        QUADRUPOLE_AMPLITUDE_M,
    );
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
fn section_3_6_180_km_is_the_2023_drift_scaled_as_the_fourth_power() {
    // Published: "A Planet X at 800 AU will cause a deflection of ≈ 180 km
    // over 10 years". Gomes et al. (2023) Eq. (3) is the drift of a body
    // under a constant tidal acceleration, k r T² / 2 ≈ 500 m for 5 Earth
    // masses at 400 AU, 5.2 AU and 12 years. Scaled to 800 AU, 42 AU and
    // 10 years with the d_T⁴ rule that Section 3 gives "for a fixed number
    // of orbits", it is 185 km: the published number.
    let x = planet_x();
    let fourth_power = rescaled(envelope::DRIFT_M, &x, A_TNO_AU, 4, SURVEY_YEARS, 2);
    assert_ratio(
        "2023 drift scaled as a^4 (m)",
        fourth_power,
        TNO_DEFLECTION_M,
        0.05,
    );
    // DOES NOT REPRODUCE from the paper's own description. The same
    // sentence says the body is "essentially in inertial motion" and the
    // deflection "grows quadratically in time"; a drift at fixed time
    // grows as d_T, not d_T⁴, and is then 0.35 km (0.73 km on the axis
    // toward the planet, where the tide is 2 k r): 250 to 500 times less
    // than published. Ours follows from the stated assumptions.
    let first_power = rescaled(envelope::DRIFT_M, &x, A_TNO_AU, 1, SURVEY_YEARS, 2);
    assert_ratio(
        "2023 drift scaled as a (m)",
        first_power,
        x.envelope_drift_m(A_TNO_AU, SURVEY_YEARS),
        0.05,
    );
    let tide = drift_m(x.tidal_acceleration_m_s2(A_TNO_AU), SURVEY_YEARS);
    assert_model(
        "TNO drift, on axis (m)",
        tide,
        727.5,
        0.01,
        TNO_DEFLECTION_M,
    );
    assert!((TNO_DEFLECTION_M / tide - 247.0).abs() < 5.0);
    // The planet's whole pull would give 6.9 km, and is not observable
    // because the Sun and the observer fall with the target.
    let whole = drift_m(x.direct_acceleration_m_s2(), SURVEY_YEARS);
    assert!((whole / 6929.0 - 1.0).abs() < 0.01);
    // Against the published σ_tot = 1.34 km of the trans-Neptunian array
    // the published deflection is 134σ and ours is below 1σ; against the
    // 19 m that Eq. (2) gives (previous section) ours is 38σ. Either way
    // it is far larger than the main-belt signals, as the paper says.
    assert_ratio(
        "published deflection over published sigma_tot",
        TNO_DEFLECTION_M / SIGMA_TOT_TNO_M,
        134.3,
        0.01,
    );
    assert!(tide / SIGMA_TOT_TNO_M < 1.0);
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
    assert_eq!(SIGMA_DETECTION, SIGMA_M_THRESHOLD_EARTH);
    // With our σ_tot the 20 cm oscillation is 5.5 σ_tot and the precession
    // shift of an e = 0.15 asteroid is 18 σ_tot: the right order for a 5σ
    // detection once degeneracies are marginalised.
    let x = planet_x();
    let sigma_tot = Scenario::main_belt(5.0).evaluate().sigma_tot_m;
    let oscillation = x.quadrupole_radial_m(A_MBA_AU) / sigma_tot;
    let precession = 0.15 * x.precession_shift_m_per_e(A_MBA_AU, SURVEY_YEARS) / sigma_tot;
    eprintln!("signal / sigma_tot: oscillation {oscillation:.1}, precession {precession:.1}");
    assert!((2.0..10.0).contains(&oscillation));
    assert!(precession > 5.0);
}

/// The three populations surveyed with one array.
struct Run {
    main_belt: Outcome,
    trojan: Outcome,
    tno: Outcome,
}

impl Run {
    fn of(survey: &Survey) -> Self {
        Self {
            main_belt: survey.run(Population::MainBelt),
            trojan: survey.run(Population::Trojan),
            tno: survey.run(Population::Tno),
        }
    }

    fn joint(&self) -> SharedFisher {
        self.main_belt.fisher + self.trojan.fisher
    }
}

/// Sky summaries of σ_M without and with the Kuiper-belt floor.
fn sky(label: &str, fisher: &SharedFisher) -> (SkySummary, SkySummary) {
    let tidal = fisher.tidal(Nuisance::ALL);
    let bare = SkySummary::of(&tidal.sky_map(3000, None));
    let floored = SkySummary::of(&tidal.sky_map(3000, Some(&KboFloor::published())));
    for (name, s) in [("no floor", &bare), ("KBO floor", &floored)] {
        eprintln!(
            "{label}, {name}: sigma_M min {:.4}, median {:.4}, 90% of sky {:.4}, max {:.3} at latitude {:.0}; 5 sigma over {:.1}% of the sky",
            s.min,
            s.median,
            s.p90,
            s.max,
            s.worst_latitude_deg,
            100.0 * s.fraction_detected
        );
    }
    (bare, floored)
}

fn report(label: &str, run: &Run) {
    for (name, o) in [
        ("main belt", &run.main_belt),
        ("Trojans", &run.trojan),
        ("TNOs", &run.tno),
    ] {
        eprintln!(
            "{label}, {name}: {:.3e} bodies, {:.3e} occulted, {:.3e} with four events, {:.3e} events; per clear hour p10/p50/p90 {:.0}/{:.0}/{:.0}; arc {:.2} deg/yr, {:.2} beyond 50 deg elongation, {:.2} observable",
            o.bodies,
            o.bodies_seen,
            o.bodies_tracked,
            o.events,
            o.hourly_rate[0],
            o.hourly_rate[1],
            o.hourly_rate[2],
            o.arc_deg_per_year[0],
            o.arc_deg_per_year[1],
            o.arc_deg_per_year[2]
        );
    }
}

fn reduced_run() -> &'static Run {
    static RUN: OnceLock<Run> = OnceLock::new();
    RUN.get_or_init(|| {
        let run = Run::of(&Survey {
            main_belt_albedo: Albedo::Fixed(0.1),
            ..Survey::reduced(Array::HEADLINE)
        });
        report("reduced", &run);
        run
    })
}

/// The assertions shared by the reduced and the paper-scale headline runs.
fn check_headline(label: &str, run: &Run, tol: f64) {
    let (bare, floored) = sky(label, &run.joint());
    // DOES NOT REPRODUCE. Published (Figs. 6, 8, 9): σ_M ≤ 0.125 Earth
    // masses over 90% of the sky with the Kuiper-belt floor and ≤ 0.088
    // without, hence 5σ on 5 Earth masses at 800 AU over > 90% of the sky.
    // The survey simulated as Section 4 describes it gives 0.21 and 0.18,
    // and 5σ over 9% of the sky (5% on the subsample). See
    // `legacy_observable_arc_and_event_rate_are_below_parametric_values`.
    assert_model(
        "sigma_M over 90% of sky, KBO floor",
        floored.p90,
        0.206,
        tol,
        SIGMA_M_P90_FLOOR,
    );
    assert_model(
        "sigma_M over 90% of sky, no floor",
        bare.p90,
        0.184,
        tol,
        SIGMA_M_P90_NO_FLOOR,
    );
    assert_model(
        "smallest sigma_M, KBO floor",
        floored.min,
        0.115,
        tol,
        SIGMA_M_MIN_FLOOR,
    );
    assert_model(
        "smallest sigma_M, no floor",
        bare.min,
        0.096,
        tol,
        SIGMA_M_MIN_NO_FLOOR,
    );
    eprintln!(
        "{label}: 5 sigma over {:.1}% of the sky, published > {:.0}% (DOES NOT REPRODUCE)",
        100.0 * floored.fraction_detected,
        100.0 * SKY_FRACTION_DETECTED
    );
    assert!((0.02..0.16).contains(&floored.fraction_detected));
    // The poles are the weakest directions, as in Fig. 7.
    assert!(floored.worst_latitude_deg.abs() > 60.0);
    // "MBA surveys achieve 2 − 3× lower uncertainties than the Trojan
    // ones": 2.8× in the sky median.
    let (mba, _) = sky(&format!("{label}, main belt only"), &run.main_belt.fisher);
    let (trojan, _) = sky(&format!("{label}, Trojans only"), &run.trojan.fisher);
    let ratio = trojan.median / mba.median;
    eprintln!("{label}: Trojan / main-belt median sigma_M {ratio:.2}");
    assert!((TROJAN_OVER_MBA_SIGMA_M.0..TROJAN_OVER_MBA_SIGMA_M.1 + 0.2).contains(&ratio));
}

#[test]
fn section_5_sky_map_subsample() {
    // One body in 40 on 240 orbits, each event carrying 40 bodies' worth
    // of information: the paper-scale numbers to about 10%.
    check_headline("reduced", reduced_run(), 0.10);
}

#[test]
fn legacy_observable_arc_and_event_rate_are_below_parametric_values() {
    // Section 5 quotes "2000–3000" successful observations per hour on
    // clear nights. The simulation gives a median of 880: 0.35 of the
    // published rate.
    let run = reduced_run();
    let hourly = run.main_belt.hourly_rate[1] + run.trojan.hourly_rate[1];
    let published = 0.5 * (HOURLY_RATE.0 + HOURLY_RATE.1);
    assert_model("events per clear hour", hourly, 900.0, 0.12, published);
    // The reason is the fraction of a main-belt asteroid's track on which
    // it can be observed. Eq. (4) takes f_duty = 0.21 = 0.32 × 0.65 of the
    // whole track. Following the track through the nights of a site at
    // 35° N with the Section 4.1 cuts (Sun below −18°, airmass < 2.3, Moon,
    // 70% clear) leaves 0.063 of the arc swept beyond 50° elongation and
    // 0.030 of the whole track: the published 0.32 does not include the
    // fraction of the day that is dark.
    let arc = run.main_belt.arc_deg_per_year;
    let of_elongation_arc = arc[2] / arc[1];
    let of_track = arc[2] / arc[0];
    eprintln!(
        "main belt: {of_elongation_arc:.3} of the arc beyond 50 deg elongation is observable, {of_track:.3} of the track; f_duty = {DUTY_CYCLE}"
    );
    assert!((0.055..0.072).contains(&of_elongation_arc));
    assert!(of_track < 0.2 * DUTY_CYCLE);
    // Section 5: "6% of the TNOs" are occulted at least once by the
    // headline array. DOES NOT REPRODUCE: ours 27%. Eq. (4) itself gives
    // each TNO 0.4 events on G < 19 stars with this array, i.e. 33%, so
    // the published 6% is also below the paper's parametric model; the
    // TNO orbits used (CFEPS L7) and the star map are the unpublished
    // inputs.
    let seen = run.tno.bodies_seen / run.tno.bodies;
    assert_model("fraction of TNOs occulted", seen, 0.27, 0.12, TNO_FRACTION);
}

#[test]
#[ignore = "paper-scale survey: every LSST occulter on 1000 orbits per population, 20 s on 6 threads"]
fn section_5_sky_map_at_paper_scale() {
    let run = Run::of(&legacy_full(Array::HEADLINE));
    report("full", &run);
    check_headline("full", &run, 0.03);
    // The mean star-density law of Section 3.3 instead of the Gaia DR3
    // map: fewer events in crowded fields, a flatter map, the same miss.
    let law = Run::of(&Survey {
        stars: Stars::MeanLaw,
        ..legacy_full(Array::HEADLINE)
    });
    report("full, mean law", &law);
    let (bare, floored) = sky("full, mean law", &law.joint());
    assert_model(
        "mean law: sigma_M over 90% of sky, KBO floor",
        floored.p90,
        0.191,
        0.03,
        SIGMA_M_P90_FLOOR,
    );
    assert_model(
        "mean law: sigma_M over 90% of sky, no floor",
        bare.p90,
        0.170,
        0.03,
        SIGMA_M_P90_NO_FLOOR,
    );
    // The main-belt-only array of Fig. 6 (D = 2 km).
    let dense = legacy_full(Array::MAIN_BELT_ONLY).run(Population::MainBelt);
    let (_, floored) = sky("full, main belt only, D = 2 km", &dense.fisher);
    assert_model(
        "main belt, D = 2 km: sigma_M over 90% of sky, KBO floor",
        floored.p90,
        0.223,
        0.03,
        SIGMA_M_P90_FLOOR,
    );
}

#[test]
#[ignore = "paper-scale surveys with 100, 200 and 400 telescopes, 50 s on 6 threads"]
fn doubling_the_event_rate_recovers_the_published_map() {
    let run = |telescopes: f64| {
        let run = Run::of(&legacy_full(Array {
            telescopes,
            ..Array::HEADLINE
        }));
        report(&format!("N = {telescopes}"), &run);
        sky(&format!("N = {telescopes}"), &run.joint())
    };
    let (bare_100, _) = run(100.0);
    let (bare_200, _) = run(200.0);
    let (bare_400, floored_400) = run(400.0);
    // Section 5: σ_M ∝ 1/N "approximately" without the floor. Ours is
    // steeper, N^-1.16, because bodies with too few events to fix their
    // own orbits start to count.
    let exponent = (bare_400.median / bare_100.median).log2() / 2.0;
    eprintln!("sigma_M ∝ N^{exponent:.2} (published {SIGMA_M_EXPONENT_IN_N})");
    assert!((-1.25..-1.05).contains(&exponent));
    assert!(bare_200.median < bare_100.median && bare_400.median < bare_200.median);
    // With 400 telescopes the simulation observes 1800 events per clear
    // hour, close to the published 2000-3000 for 200, and its map is the
    // published one. This is sensitivity to event density, not proof that
    // the other model substitutions contribute nothing to the miss.
    assert_ratio(
        "N = 400: sigma_M over 90% of sky, KBO floor",
        floored_400.p90,
        SIGMA_M_P90_FLOOR,
        0.10,
    );
    assert_ratio(
        "N = 400: sigma_M over 90% of sky, no floor",
        bare_400.p90,
        SIGMA_M_P90_NO_FLOOR,
        0.10,
    );
    assert_ratio(
        "N = 400: smallest sigma_M, KBO floor",
        floored_400.min,
        SIGMA_M_MIN_FLOOR,
        0.10,
    );
    assert_ratio(
        "N = 400: smallest sigma_M, no floor",
        bare_400.min,
        SIGMA_M_MIN_NO_FLOOR,
        0.25,
    );
    eprintln!(
        "N = 400: 5 sigma over {:.1}% of the sky",
        100.0 * floored_400.fraction_detected
    );
    assert!((floored_400.fraction_detected - SKY_FRACTION_DETECTED).abs() < 0.05);
}

// These archived regression expectations describe the original fixed-albedo model.
// The default source-based model is tested separately in albedo_survey.rs.
fn legacy_full(array: Array) -> Survey {
    Survey {
        main_belt_albedo: Albedo::Fixed(0.1),
        ..Survey::full(array)
    }
}
