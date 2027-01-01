//! Prints the reproduction of arXiv:2212.09594 next to the published numbers.
//!
//! `cargo run --release -p p9-2022-gomes-tracking` runs the paper's model
//! (343 asteroids; about a minute). Pass `--reduced` for the quick version
//! of the default test suite.

use p9_2022_gomes_tracking::bodies::SolarSystem;
use p9_2022_gomes_tracking::envelope::{
    detection_distance_au, sigma_at_distance, sigma_needed_at_400, Setup,
};
use p9_2022_gomes_tracking::fisher::{
    table_4, Forecast, ForecastConfig, Scenario, SkySummary, TidalFisher, SKY_POINTS,
};
use p9_2022_gomes_tracking::kuiper::{
    kuiper_covariance, l7_model, large_tno_covariance, neptune_longitude, paper_samples,
    stochastic_covariance, variation_in_paper_units, Frame, MassLaw, Reading, ResonantMotion,
};
use p9_2022_gomes_tracking::nbody::Layout;
use p9_2022_gomes_tracking::observations::inpop_cassini_scatter;
use p9_2022_gomes_tracking::published::*;
use p9_core::constants::{EARTH_MASS_SOLAR, GM_MARS, GM_SUN};

fn row(label: &str, ours: f64, published: f64, unit: &str) {
    println!(
        "  {label:<44} ours {ours:>10.3e} {unit:<4} published {published:>9.2e}   ratio {:.2}",
        ours / published
    );
}

fn print_summary(label: &str, s: &SkySummary) {
    println!(
        "  {label:<34} {:>7.3} {:>7.3} {:>7.2}   {:>5.1}% {:>5.1}%",
        s.min,
        s.median,
        s.max,
        100.0 * s.f400,
        100.0 * s.f800
    );
}

fn main() {
    let x = Setup::nominal();
    println!("Gomes et al. (2023), arXiv:2212.09594\n");
    println!("Section 2, 5 M_earth at 400 AU acting on a body at 5.2 AU, t = 12 yr:");
    row(
        "eq. 2  tidal / solar acceleration",
        x.epsilon(),
        EPSILON,
        "",
    );
    row(
        "eq. 3  constant-acceleration shift",
        x.constant_acceleration_shift_m(T_YEARS),
        CONSTANT_SHIFT_M,
        "m",
    );
    row(
        "eq. 4  the same as an angle",
        x.constant_acceleration_shift_uas(T_YEARS),
        CONSTANT_SHIFT_UAS,
        "uas",
    );
    row(
        "eq. 5  radial shift at fixed period",
        x.radial_shift_m(),
        RADIAL_SHIFT_M,
        "m",
    );
    row(
        "eq. 6  period lag",
        x.period_lag_uas(T_YEARS),
        PERIOD_LAG_UAS,
        "uas",
    );
    row(
        "eq. 7  nodal precession / sin i",
        x.precession_uas(T_YEARS),
        NODAL_PRECESSION_UAS,
        "uas",
    );
    row(
        "eq. 7  apsidal precession / e",
        2.0 * x.precession_uas(T_YEARS),
        APSIDAL_PRECESSION_UAS,
        "uas",
    );
    row(
        "eq. 8  apsidal range signal / e",
        x.apsidal_range_m(T_YEARS),
        APSIDAL_RANGE_M,
        "m",
    );
    row(
        "eq. 9  quadrupole oscillation",
        x.quadrupole_m(),
        QUADRUPOLE_M,
        "m",
    );
    row(
        "eq. 10 the same as an angle",
        x.quadrupole_uas(),
        QUADRUPOLE_UAS,
        "uas",
    );

    println!("\nM_X / d_X^3 scalings:");
    row(
        "sigma_M for 5 sigma on 5 M_earth at 800 AU",
        sigma_needed_at_400(5.0, 800.0, 5.0),
        SIGMA_CONCLUSIVE,
        "M_E",
    );
    row(
        "Earth mass, 5 sigma over 90% of the sky",
        detection_distance_au(1.0, 5.0, SIGMA_90_PERCENT),
        EARTH_MASS_REACH_AU,
        "AU",
    );
    row(
        "Mars mass, 5 sigma over 90% of the sky",
        detection_distance_au(GM_MARS / (GM_SUN * EARTH_MASS_SOLAR), 5.0, SIGMA_90_PERCENT),
        MARS_MASS_REACH_AU,
        "AU",
    );
    row(
        "Fienga et al. (2020): 5 M_earth, 600 AU, 3 sigma",
        sigma_needed_at_400(5.0, 600.0, 3.0),
        FIENGA_2020_SIGMA,
        "M_E",
    );
    row(
        "floor from 1e-5 M_earth KBO masses at 40 AU",
        sigma_at_distance(KBO_MASS_UNCERTAINTY_EARTH, 400.0 * 400.0 / KBO_DISTANCE_AU),
        KBO_MASS_FLOOR_EARTH,
        "M_E",
    );

    println!("\nINPOP19a Cassini residuals (round-trip metres, RMS about zero):");
    let (groups, collective) = inpop_cassini_scatter();
    for g in &groups {
        println!("  {:?}: {} points, RMS {:.2} m", g.group, g.n, g.rms_m);
    }
    row(
        "collective (sum n / rms^2)^-1/2 vs Table 3",
        collective,
        0.2,
        "m",
    );

    let reduced = std::env::args().any(|a| a == "--reduced");
    let config = if reduced {
        ForecastConfig::REDUCED
    } else {
        ForecastConfig::PAPER
    };
    let system = SolarSystem::archived();
    let model = l7_model();
    let kuiper = kuiper_covariance(&system, &model, Reading::ADOPTED, paper_samples());

    println!(
        "\nFisher forecast, sigma_M at 400 AU (M_earth): {} asteroids, {} day step",
        config.n_asteroids, config.step_days
    );
    let forecast = Forecast::build(&system, config);
    println!("  {} parameters", forecast.n_parameters());
    println!(
        "  {:<34} {:>7} {:>7} {:>7}   {:>6} {:>6}",
        "", "min", "median", "max", "f400", "f800"
    );
    for (index, ours) in table_4(&forecast, &kuiper) {
        let (name, sigma, f) = TABLE_4[index];
        print_summary(name, &ours);
        println!(
            "  {:<34} {:>7.3} {:>7.3} {:>7.2}   {:>5.1}% {:>5.1}%",
            "    published", sigma[0], sigma[1], sigma[2], f[0], f[1]
        );
    }
    let nominal = Scenario::nominal();
    let p90 = forecast
        .tidal(&nominal)
        .with_added_covariance(&kuiper)
        .summary(SKY_POINTS)
        .p90;
    row(
        "nominal sigma_M below which 90% of sky lies",
        p90,
        SIGMA_90_PERCENT,
        "M_E",
    );

    println!("\nWhat sets the nominal sigma_M (same columns):");
    print_summary(
        "no Kuiper-belt covariance",
        &forecast.tidal(&nominal).summary(SKY_POINTS),
    );
    let layout = forecast.layout();
    let with_fixed = |label: &str, free: &dyn Fn(usize) -> bool| {
        print_summary(
            label,
            &forecast
                .tidal_with(&nominal, free)
                .with_added_covariance(&kuiper)
                .summary(SKY_POINTS),
        );
    };
    with_fixed("asteroid masses fixed", &|c| {
        !(Layout::ASTEROID..=layout.tide()).contains(&c)
    });
    with_fixed("Kuiper-belt ring masses fixed", &|c| {
        !(Layout::KUIPER_RING..Layout::ASTEROID).contains(&c)
    });
    with_fixed("only the planets' states free", &|c| {
        c < Layout::PLANET_MASS
    });

    println!("\nSection 5.2.2, nominal case with degraded ranging (same columns):");
    for factor in [10.0, 100.0] {
        for (label, scenario) in [
            ("Juno/Cassini", Scenario::degraded(factor, 1.0)),
            ("Mars", Scenario::degraded(1.0, factor)),
        ] {
            print_summary(
                &format!("{label} errors x {factor}"),
                &forecast
                    .tidal(&scenario)
                    .with_added_covariance(&kuiper)
                    .summary(SKY_POINTS),
            );
        }
    }

    println!("\nOther readings of Section 3.3 (KBO floor, then the nominal case):");
    let longitude = neptune_longitude(&system);
    let tnos = large_tno_covariance(&system);
    for (label, reading) in [
        ("adopted", Reading::ADOPTED),
        (
            "equal masses",
            Reading {
                masses: MassLaw::Equal,
                ..Reading::ADOPTED
            },
        ),
        (
            "fixed axes",
            Reading {
                frame: Frame::Inertial,
                ..Reading::ADOPTED
            },
        ),
        (
            "Keplerian mean motions",
            Reading {
                motion: ResonantMotion::Keplerian,
                ..Reading::ADOPTED
            },
        ),
    ] {
        let (tensor, masses) = stochastic_covariance(&model, reading, longitude, paper_samples());
        let (in_plane, out_of_plane) = variation_in_paper_units(&tensor);
        println!(
            "  {label}: variations {in_plane:.1e} (in plane), {out_of_plane:.1e} (out of plane) M_CFEPS/(40 AU)^3"
        );
        let covariance = masses + tnos;
        print_summary(
            "    KBO floor",
            &TidalFisher::from_covariance(&covariance).summary(SKY_POINTS),
        );
        print_summary(
            "    nominal",
            &forecast
                .tidal(&nominal)
                .with_added_covariance(&covariance)
                .summary(SKY_POINTS),
        );
    }
}
