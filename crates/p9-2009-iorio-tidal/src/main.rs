//! Prints the reproduced distances next to the published ones.

use p9_2009_iorio_tidal::bounds::{
    ecliptic_profile, implied_rate, min_distance_au, peak_longitudes, pulsar_distance_au,
    sky_fraction_below, sky_map, Allowance, MAS_PER_CY,
};
use p9_2009_iorio_tidal::precession::{direction, PerihelionResponse};
use p9_2009_iorio_tidal::reference::{mars, CANDIDATES, PEAK_LONGITUDES_DEG};
use std::f64::consts::FRAC_PI_2;

fn main() {
    let response = PerihelionResponse::new(&mars());
    let allowance = Allowance::mars();
    let pole = response.coefficient(&direction(0.0, FRAC_PI_2));
    let k_pole = allowance.k_max(pole);

    println!("minimum distance (AU), ours / Iorio (2009)");
    println!(
        "{:<12} {:>17} {:>17} {:>17}",
        "mass", "z axis", "ecliptic peak", "pulsar timing"
    );
    for c in CANDIDATES {
        let peak = ecliptic_profile(&response, &allowance, c.gm)
            .into_iter()
            .fold(0.0, f64::max);
        let pulsar = c.pulsar_au.map_or("-".to_string(), |published| {
            format!("{:.1} / {published}", pulsar_distance_au(c.gm))
        });
        println!(
            "{:<12} {:>17} {:>17} {:>17}",
            c.label,
            format!("{:.0} / {}", min_distance_au(c.gm, k_pole), c.z_axis_au),
            format!("{:.0} / {}", peak, c.upper_au),
            pulsar
        );
    }

    let sun = CANDIDATES[5];
    println!(
        "\nprecession implied by the z-axis distances: {:.3} mas/cy",
        implied_rate(sun.gm, sun.z_axis_au, pole) / MAS_PER_CY
    );
    let mars_mass = CANDIDATES[0].gm;
    println!(
        "ecliptic peaks at {:?} deg, published {PEAK_LONGITUDES_DEG:?}",
        peak_longitudes(&ecliptic_profile(&response, &allowance, mars_mass))
    );
    println!("\nMars mass, sky sampling: smallest distance, sky fraction below 20 AU");
    for step in [10.0, 5.0, 1.0, 0.25] {
        let map = sky_map(&response, &allowance, mars_mass, step);
        let smallest = map.iter().map(|m| m.2).fold(f64::INFINITY, f64::min);
        println!(
            "  {step:>5} deg: {smallest:>5.1} AU, {:.4}",
            sky_fraction_below(&map, 20.0)
        );
    }
}
