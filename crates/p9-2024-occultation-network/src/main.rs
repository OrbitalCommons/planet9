//! Prints the numbers of Gomes & Bernstein (2025) next to ours.

use p9_2024_occultation_network::array::*;
use p9_2024_occultation_network::fisher::{KboFloor, Nuisance, SkySummary};
use p9_2024_occultation_network::parametric::Scenario;
use p9_2024_occultation_network::population::Population;
use p9_2024_occultation_network::reference::*;
use p9_2024_occultation_network::survey::{Array, Survey};
use p9_2024_occultation_network::tides::{drift_m, envelope, integrate, rescaled, PlanetX};
use p9_core::constants::{AU_M, YEAR_DAYS};

fn row(label: &str, published: f64, ours: f64) {
    println!(
        "{label:<60} {published:>10.3e} {ours:>10.3e} {:>7.3}",
        ours / published
    );
}

fn main() {
    println!("Gomes & Bernstein (2025), arXiv:2410.16348");
    println!(
        "{:<60} {:>10} {:>10} {:>7}",
        "quantity", "published", "ours", "ratio"
    );
    row(
        "Eq 1  cost, 100 x 0.5 m (USD)",
        COST_100_STATIONS_USD,
        capital_cost_usd(100.0, 0.5),
    );
    row(
        "Eq 1  cost, 200 x 0.4 m (USD)",
        COST_HEADLINE_USD,
        capital_cost_usd(200.0, 0.4),
    );
    row(
        "Eq 1  cost, 100 x 0.4 m (USD)",
        COST_TNO_ARRAY_USD,
        capital_cost_usd(100.0, 0.4),
    );
    row(
        "equivalent aperture of 200 x 0.4 m (m)",
        EQUIVALENT_APERTURE_M,
        equivalent_aperture_m(200.0, 0.4),
    );
    row("duty cycle", DUTY_CYCLE, VISIBLE_FRACTION * WEATHER_FACTOR);
    let fresnel = fresnel_scale_m(A_MBA_AU);
    row("Fresnel scale, main belt (m)", FRESNEL_MBA_M, fresnel);
    row(
        "Fresnel crossing time (s)",
        FRESNEL_TIME_MBA_S,
        fresnel / V_PERP_M_S,
    );
    row(
        "Eq 4  events per main-belt asteroid, reference case",
        EVENTS_REFERENCE,
        expected_events(
            SURVEY_YEARS,
            DUTY_CYCLE,
            18.0,
            A_MBA_AU,
            EVENTS_REFERENCE_WIDTH_KM,
        ),
    );
    row(
        "main-belt / Trojan swept sky area",
        TROJAN_AREA_FACTOR,
        annual_swept_area_deg2(A_MBA_AU, 1.0) / annual_swept_area_deg2(A_TROJAN_AU, 1.0),
    );
    row(
        "Trojan fainter than same-size main-belt (mag)",
        TROJAN_FAINTER_MAG,
        fainter_by_mag(A_MBA_AU, A_TROJAN_AU),
    );
    row(
        "G at four events, TNO array 100 x 100 km",
        TNO_FOUR_EVENTS_MAG,
        magnitude_for_events(
            EVENTS_NEEDED,
            SURVEY_YEARS,
            DUTY_CYCLE,
            A_TNO_AU,
            TNO_ARRAY.0 * TNO_ARRAY.1,
        ),
    );
    row(
        "300 mas at 40 AU (km)",
        TNO_PATH_UNCERTAINTY_KM,
        subtended_km(300.0, 40.0),
    );
    row(
        "1 ms of Earth motion (m)",
        TIMING_ERROR_1MS_M,
        V_PERP_M_S * 1.0e-3,
    );
    row(
        "events x telescopes per hour, 200 stations",
        EVENTS_PER_HOUR,
        200.0 * 60.0 / MINUTES_PER_EVENT,
    );
    row(
        "fraction lost at subscription 0.5",
        LOSS_AT_HALF,
        fraction_lost(0.5),
    );
    row(
        "fraction lost at subscription 1",
        LOSS_AT_ONE,
        fraction_lost(1.0),
    );
    row("TNO shapes", TNO_SHAPES, TNO_FRACTION * TNO_KNOWN);

    let x = PlanetX {
        mass_earth: PLANET_X_EARTH,
        distance_au: PLANET_X_AU,
    };
    println!("\nTide of {PLANET_X_EARTH} Earth masses at {PLANET_X_AU} AU:");
    row(
        "precession shift in 10 yr, per unit e (m)",
        PRECESSION_SHIFT_M_PER_E,
        x.precession_shift_m_per_e(A_MBA_AU, SURVEY_YEARS),
    );
    row(
        "twice-per-orbit oscillation, radial (m)",
        QUADRUPOLE_AMPLITUDE_M,
        x.quadrupole_radial_m(A_MBA_AU),
    );
    row(
        "twice-per-orbit oscillation, along track (m)",
        QUADRUPOLE_AMPLITUDE_M,
        x.quadrupole_along_track_m(A_MBA_AU),
    );
    row(
        "Trojan / main-belt precession shift",
        TROJAN_PRECESSION_FACTOR,
        x.precession_shift_m_per_e(A_TROJAN_AU, SURVEY_YEARS)
            / x.precession_shift_m_per_e(A_MBA_AU, SURVEY_YEARS),
    );
    row(
        "Trojan / main-belt oscillation",
        TROJAN_QUADRUPOLE_FACTOR,
        x.quadrupole_radial_m(A_TROJAN_AU) / x.quadrupole_radial_m(A_MBA_AU),
    );
    row(
        "TNO deflection in 10 yr, tide (m)",
        TNO_DEFLECTION_M,
        drift_m(x.tidal_acceleration_m_s2(A_TNO_AU), SURVEY_YEARS),
    );
    row(
        "TNO deflection in 10 yr, whole pull (m)",
        TNO_DEFLECTION_M,
        drift_m(x.direct_acceleration_m_s2(), SURVEY_YEARS),
    );
    row(
        "sigma_M for 5 sigma (Earth masses at 400 AU)",
        SIGMA_M_THRESHOLD_EARTH,
        PLANET_X_EARTH * (FISHER_DISTANCE_AU / PLANET_X_AU).powi(3) / 5.0,
    );

    println!("\nDirect integration (Encke, RK4), main-belt orbit:");
    let circular = integrate(&x, A_MBA_AU, 0.0, 0.0, 4);
    println!(
        "  forced radial oscillation: {:.4} m (closed form {:.4} m)",
        circular.radial_cos2.abs() * AU_M,
        x.quadrupole_radial_m(A_MBA_AU)
    );
    for delta_deg in [0.0_f64, 45.0, 90.0, 135.0] {
        let run = integrate(&x, A_MBA_AU, 0.15, delta_deg.to_radians(), 5);
        println!(
            "  e = 0.15, perihelion {delta_deg:>5.1} deg from the planet: {:+.3e} rad/yr (closed form {:+.3e})",
            run.apsidal_rotation / run.duration_days * YEAR_DAYS,
            x.precession_rate(A_MBA_AU, 0.15, delta_deg.to_radians()) * YEAR_DAYS
        );
    }

    println!("\nWhere the two discrepant numbers of Section 3 come from:");
    row(
        "2023 Eq 9 oscillation x 2, rescaled as a^4 (m)",
        QUADRUPOLE_AMPLITUDE_M,
        envelope::ALONG_OVER_RADIAL
            * rescaled(envelope::QUADRUPOLE_M, &x, A_MBA_AU, 4, SURVEY_YEARS, 0),
    );
    row(
        "2023 Eq 3 drift, rescaled as a^4 (m)",
        TNO_DEFLECTION_M,
        rescaled(envelope::DRIFT_M, &x, A_TNO_AU, 4, SURVEY_YEARS, 2),
    );
    row(
        "2023 Eq 3 drift, rescaled as a (m)",
        TNO_DEFLECTION_M,
        rescaled(envelope::DRIFT_M, &x, A_TNO_AU, 1, SURVEY_YEARS, 2),
    );

    println!("\nFigure of merit, Eq 2:");
    let main_belt = Scenario::main_belt(5.0).evaluate();
    row(
        "sigma_tot, main belt, D = 2 km (m)",
        SIGMA_TOT_MBA_M,
        Scenario::main_belt(2.0).evaluate().sigma_tot_m,
    );
    row(
        "sigma_tot, main belt, D = 5 km (m)",
        SIGMA_TOT_MBA_M,
        main_belt.sigma_tot_m,
    );
    row(
        "sigma_tot, Trojans (m)",
        SIGMA_TOT_TROJAN_M,
        Scenario::trojan().evaluate().sigma_tot_m,
    );
    row(
        "sigma_tot, TNO array (m)",
        SIGMA_TOT_TNO_M,
        Scenario::tno().evaluate().sigma_tot_m,
    );
    row(
        "usable main-belt asteroids",
        MBA_USABLE,
        Population::MainBelt.usable(),
    );

    println!("\nSurvey simulation and Fisher forecast, 200 x 0.4 m at 5 km, 10 yr:");
    let survey = Survey::full(Array::HEADLINE);
    let mba = survey.run(Population::MainBelt);
    let trojan = survey.run(Population::Trojan);
    let tno = survey.run(Population::Tno);
    let tidal = (mba.fisher + trojan.fisher).tidal(Nuisance::ALL);
    let bare = SkySummary::of(&tidal.sky_map(3000, None));
    let floored = SkySummary::of(&tidal.sky_map(3000, Some(&KboFloor::published())));
    row(
        "sigma_M over 90% of sky, KBO floor (Earth masses)",
        SIGMA_M_P90_FLOOR,
        floored.p90,
    );
    row(
        "sigma_M over 90% of sky, no floor",
        SIGMA_M_P90_NO_FLOOR,
        bare.p90,
    );
    row(
        "smallest sigma_M, KBO floor",
        SIGMA_M_MIN_FLOOR,
        floored.min,
    );
    row("smallest sigma_M, no floor", SIGMA_M_MIN_NO_FLOOR, bare.min);
    row(
        "sky fraction with 5 sigma on 5 Earth masses at 800 AU",
        SKY_FRACTION_DETECTED,
        floored.fraction_detected,
    );
    row(
        "events per clear hour (median)",
        0.5 * (HOURLY_RATE.0 + HOURLY_RATE.1),
        mba.hourly_rate[1] + trojan.hourly_rate[1],
    );
    row(
        "fraction of TNOs occulted at least once",
        TNO_FRACTION,
        tno.bodies_seen / tno.bodies,
    );
    println!(
        "  main belt: {:.3e} events on {:.3e} bodies with four or more; Trojans: {:.3e} on {:.3e}",
        mba.events, mba.bodies_tracked, trojan.events, trojan.bodies_tracked
    );
    println!(
        "  observable fraction of the main-belt arc beyond 50 deg elongation: {:.3} (Eq 4 assumes {DUTY_CYCLE})",
        mba.arc_deg_per_year[2] / mba.arc_deg_per_year[1]
    );
}
