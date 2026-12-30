//! Prints the reproduction of arXiv:1404.0258 next to the published numbers.

use p9_2014_iorio_vp113::published::*;
use p9_2014_iorio_vp113::{ecliptic_scan, rescale_distance, Constraint};

fn main() {
    println!("Iorio (2014), arXiv:1404.0258: perihelion bounds on a super-Earth at 200-300 au\n");

    println!(
        "Rescaling d ~ m^(1/3) of the published 0.7 M_earth bound, {:.0}-{:.0} au:",
        D_07_AU.0, D_07_AU.1
    );
    for (mass, (lo_pub, hi_pub)) in [(2.0, D_2_AU), (15.0, D_15_AU)] {
        println!(
            "  {mass:>4.0} M_earth: ours {:.1}-{:.1} au; published {lo_pub:.0}-{hi_pub:.0}",
            rescale_distance(D_07_AU.0, REFERENCE_MASS_EARTH, mass),
            rescale_distance(D_07_AU.1, REFERENCE_MASS_EARTH, mass)
        );
    }

    let constraints = [Constraint::mars(), Constraint::saturn()];
    println!("\n1-sigma bound for 0.7 M_earth in the ecliptic, from the tidal model (au):");
    println!("  planet   sigma (mas/cy)   across apsides   along apsides");
    for c in &constraints {
        println!(
            "  {:<7}  {:>8.3}         {:>8.1}         {:>8.1}",
            c.name,
            c.bound_mas_cy,
            c.lower_bound_au(REFERENCE_MASS_EARTH, c.varpi_deg + 90.0, 0.0),
            c.lower_bound_au(REFERENCE_MASS_EARTH, c.varpi_deg, 0.0)
        );
    }
    println!("  published: {:.0}-{:.0}", D_07_AU.0, D_07_AU.1);

    println!("\nStronger of Mars and Saturn around the ecliptic (beta = 0), au:");
    println!(
        "  mass   min (at lambda)    median    max    fraction >= published floor   published"
    );
    for (mass, (lo_pub, hi_pub)) in [
        (REFERENCE_MASS_EARTH, D_07_AU),
        (2.0, D_2_AU),
        (15.0, D_15_AU),
    ] {
        let s = ecliptic_scan(&constraints, mass, 0.0);
        println!(
            "  {mass:>4.1}   {:>6.0} ({:>3.0} deg)   {:>6.0}   {:>6.0}   {:>6.2}                        {lo_pub:.0}-{hi_pub:.0}",
            s.min_au, s.min_lambda_deg, s.median_au, s.max_au, s.fraction_above_published_floor
        );
    }

    println!("\nSaturn's rate for the Trujillo & Sheppard body, in units of the 0.47 mas/cy bound");
    println!("(ecliptic, across Saturn's apsidal line):");
    let saturn = &constraints[1];
    for mass in [TS14_MASS_EARTH.0, TS14_MASS_EARTH.1] {
        for d in [TS14_DISTANCE_AU.0, TS14_DISTANCE_AU.1] {
            let rate = saturn.rate_mas_cy(mass, d, saturn.varpi_deg + 90.0, 0.0);
            println!(
                "  {mass:>4.0} M_earth at {d:.0} au: {rate:>8.2} mas/cy = {:>6.1} sigma",
                rate.abs() / saturn.bound_mas_cy
            );
        }
    }
}
