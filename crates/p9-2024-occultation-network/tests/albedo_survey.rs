//! Source-driven albedo is independent of the paper's event-rate target.
use p9_2024_occultation_network::albedo::Albedo;
use p9_2024_occultation_network::population::Population;
use p9_2024_occultation_network::survey::{Array, Survey};

#[test]
fn conditional_albedo_preserves_count_meanings_and_thread_reproducibility() {
    let survey = Survey {
        years: 1.0,
        orbits: 12,
        body_fraction: 0.0001,
        threads: 1,
        ..Survey::full(Array::HEADLINE)
    };
    let one = survey.run(Population::MainBelt);
    let two = Survey {
        threads: 2,
        ..survey
    }
    .run(Population::MainBelt);
    assert_eq!(one.events, two.events);
    assert_eq!(one.candidate_events, two.candidate_events);
    assert_eq!(one.chord_observations, two.chord_observations);
    assert_eq!(one.fisher.0, two.fisher.0);
    assert!(one.events > 0.0);
    assert!(one.candidate_events >= one.events);
    assert!(one.chord_observations >= one.events);
    let old = Survey {
        main_belt_albedo: Albedo::Fixed(0.1),
        ..survey
    }
    .run(Population::MainBelt);
    assert_ne!(one.events, old.events);
}

/// Full 1000-orbit, ten-year survey on the source-based albedo model.
/// The catalogue is an input, not an event-rate calibration; the headline
/// miss survives. The paired configurations and extra seeds are archived
/// in data/albedo-audit.csv (about 30 s for all four cases on six threads).
#[test]
#[ignore = "full occultation survey, about 10 s on six threads"]
fn source_based_forecast_remains_a_miss() {
    use p9_2024_occultation_network::fisher::{KboFloor, Nuisance, SkySummary};
    use p9_2024_occultation_network::reference::{HOURLY_RATE, SIGMA_M_P90_FLOOR};
    let survey = Survey::full(Array::HEADLINE);
    let mba = survey.run(Population::MainBelt);
    let trojan = survey.run(Population::Trojan);
    let tidal = (mba.fisher + trojan.fisher).tidal(Nuisance::ALL);
    let summary = SkySummary::of(&tidal.sky_map(3000, Some(&KboFloor::published())));
    assert!(summary.p90 > 1.5 * SIGMA_M_P90_FLOOR);
    assert!(mba.hourly_rate[1] + trojan.hourly_rate[1] < HOURLY_RATE.0);
    assert!(summary.fraction_detected < 0.2);
    assert!((summary.p90 - 0.205166483).abs() < 1e-8);
}
