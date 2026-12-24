//! Prints the numbers and figure statements of Koprucu & Tekin (2024) next
//! to ours.

use p9_2023_small_spacecraft::flyby::{Case, Flyby};
use p9_2023_small_spacecraft::orders::*;
use p9_2023_small_spacecraft::perturbations::{
    drag, giant_planets, magnetic, planet_nine, planet_nine_fixed, radiation_pressure,
};
use p9_2023_small_spacecraft::reference::*;
use p9_core::constants::YEAR_DAYS;
use std::f64::consts::PI;

fn row(label: &str, published: f64, ours: f64) {
    println!(
        "{label:<58} {published:>9.2e} {ours:>9.2e} {:>6.2}",
        ours / published
    );
}

fn main() {
    let v = speed_from_beta(BETA);
    println!("Koprucu & Tekin (2024), arXiv:2309.11863");
    println!(
        "{:<58} {:>9} {:>9} {:>6}",
        "quantity", "published", "ours", "ratio"
    );
    row("0.001c (AU/yr)", SPEED_AU_YR, v * YEAR_DAYS);
    row(
        "kinetic / potential energy",
        KINETIC_OVER_POTENTIAL,
        kinetic_over_potential(v, IMPACT_AU),
    );
    row(
        "Eq 15 deflection (rad)",
        DEFLECTION_RAD,
        deflection_angle(v, IMPACT_AU),
    );
    row(
        "Eq 16 Sun / P9 acceleration",
        SUN_OVER_P9_ACCELERATION,
        sun_over_p9_acceleration(),
    );
    row("Eq 17 Sun / P9 tide", SUN_OVER_P9_TIDE, sun_over_p9_tide());
    row(
        "Eq 22 P9 / Kuiper Belt ring",
        P9_OVER_KUIPER,
        p9_over_kuiper(),
    );
    row(
        "Eq 32 P9 / frame-dragging, solar system",
        P9_OVER_FRAME_DRAGGING_SOLAR_SYSTEM,
        p9_over_frame_dragging_solar_system(v),
    );
    row(
        "Eq 34 P9 / frame-dragging, P9 orbit",
        P9_OVER_FRAME_DRAGGING_P9_ORBIT,
        p9_over_frame_dragging_p9_orbit(v),
    );
    row(
        "Eq 36 P9 / frame-dragging, extremal black hole",
        P9_OVER_FRAME_DRAGGING_BLACK_HOLE,
        p9_over_frame_dragging_black_hole(v),
    );
    row(
        "Eq 38 P9 / Schwarzschild, Sun",
        P9_OVER_SCHWARZSCHILD_SUN,
        p9_over_schwarzschild_sun(v),
    );
    row(
        "Eq 39 P9 / Schwarzschild, P9",
        P9_OVER_SCHWARZSCHILD_P9,
        p9_over_schwarzschild_p9(v),
    );
    row("Eq 41 P9 / geodetic", P9_OVER_GEODETIC, p9_over_geodetic(v));

    let speeds = [SLOWEST_AU_YR, 30.0, 45.0, v * YEAR_DAYS];
    for (case, figure) in [(Case::A, "Fig. 5, case A"), (Case::B, "Fig. 6, case B")] {
        println!("\n{figure}: three-body / two-body (Eq. 15) deflection");
        println!(
            "{:>8} {}",
            "rho AU",
            speeds.map(|s| format!("{s:>7.1} AU/yr")).join(" ")
        );
        for rho in IMPACTS_AU {
            let ratios = speeds.map(|s| {
                let f = Flyby::new(case, rho, s);
                f.deflection(&planet_nine(&f)).transverse / deflection_angle(f.speed, rho)
            });
            println!(
                "{rho:>8} {}",
                ratios.map(|r| format!("{r:>13.3}")).join(" ")
            );
        }
    }

    println!("\nCase B, rho = 30 AU: deflection over the measurement window (rad)");
    println!(
        "{:>7} {:>10} {:>10} {:>10} {:>21} {:>21} {:>21}",
        "AU/yr",
        "P9 fixed",
        "P9 3-body",
        "planets",
        "magnetic",
        "drag  transv/total",
        "SRP  transv/total"
    );
    for s in speeds {
        let f = Flyby::new(Case::B, IMPACT_AU, s);
        let two = f.deflection(&planet_nine_fixed(&f)).transverse;
        let three = f.deflection(&planet_nine(&f)).transverse;
        let planets = [0.0, 0.5 * PI, PI, 1.5 * PI]
            .map(|l| f.deflection(&giant_planets(l)).transverse)
            .into_iter()
            .fold(0.0, f64::max);
        let mag = f.deflection(&magnetic()).transverse;
        let d = f.deflection(&drag());
        let srp = f.deflection(&radiation_pressure());
        println!(
            "{s:>7.1} {two:>10.2e} {three:>10.2e} {planets:>10.2e} {mag:>21.2e} {:>10.2e}/{:<10.2e} {:>10.2e}/{:<10.2e}",
            d.transverse, d.total, srp.transverse, srp.total
        );
    }
    println!("(planets: largest of four longitudes; threshold {THRESHOLD_RAD:.0e} rad)");
}
