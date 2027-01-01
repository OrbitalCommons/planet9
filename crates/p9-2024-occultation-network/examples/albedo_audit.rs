//! Paired model configurations, not fitted to the published forecast.
use p9_2024_occultation_network::albedo::Albedo;
use p9_2024_occultation_network::fisher::{KboFloor, Nuisance, SkySummary};
use p9_2024_occultation_network::population::Population;
use p9_2024_occultation_network::survey::{Array, Survey};

fn main() {
    let base = Survey::full(Array::HEADLINE);
    let trojan = base.run(Population::Trojan);
    println!("model,seed,mba_events,mba_candidates,mba_chords,mba_median_per_clear_hour,trojan_median_per_clear_hour,mass_sigma_p90,sky_fraction_detected");
    for (name, albedo, seed) in [
        ("fixed_0.10", Albedo::Fixed(0.1), base.seed),
        ("murray_2023", Albedo::Murray2023, base.seed),
        ("murray_2023", Albedo::Murray2023, base.seed + 1),
        ("murray_2023", Albedo::Murray2023, base.seed + 2),
    ] {
        let survey = Survey {
            main_belt_albedo: albedo,
            seed,
            ..base
        };
        let mba = survey.run(Population::MainBelt);
        // Trojan control held fixed across the albedo comparison.
        let tidal = (mba.fisher + trojan.fisher).tidal(Nuisance::ALL);
        let map = SkySummary::of(&tidal.sky_map(3000, Some(&KboFloor::published())));
        println!(
            "{name},{seed},{:.6},{:.6},{:.6},{:.6},{:.6},{:.9},{:.9}",
            mba.events,
            mba.candidate_events,
            mba.chord_observations,
            mba.hourly_rate[1],
            trojan.hourly_rate[1],
            map.p90,
            map.fraction_detected
        );
    }
}
