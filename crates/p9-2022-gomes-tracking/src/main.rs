//! Prints the reproduction of arXiv:2212.09594 next to the published numbers.

use p9_2022_gomes_tracking::envelope::{
    detection_distance_au, sigma_at_distance, sigma_needed_at_400, Setup,
};
use p9_2022_gomes_tracking::fisher::{
    juno_cassini, mars_ranging, Nuisance, RangeSet, SkySummary, TidalFisher,
};
use p9_2022_gomes_tracking::published::*;
use p9_core::constants::{EARTH_MASS_SOLAR, GM_MARS, GM_SUN};

const SKY_POINTS: usize = 3000;

fn row(label: &str, ours: f64, published: f64, unit: &str) {
    println!(
        "  {label:<44} ours {ours:>10.3e} {unit:<4} published {published:>9.2e}   ratio {:.2}",
        ours / published
    );
}

fn forecast(label: &str, sets: &[RangeSet], nuisance: Nuisance) {
    let s = SkySummary::of(&TidalFisher::from_ranging(sets, 1.0, nuisance).sky_map(SKY_POINTS));
    println!(
        "  {label:<44} {:>6.3} {:>6.3} {:>6.2}   {:>5.1}% {:>5.1}%   worst at beta {:>5.1}",
        s.min,
        s.median,
        s.max,
        100.0 * s.f400,
        100.0 * s.f800,
        s.max_latitude_deg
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

    let jc = juno_cassini();
    let mut all = jc.clone();
    all.extend(mars_ranging());
    println!(
        "\nReduced Fisher forecast, sigma_M at 400 AU (M_earth): two-body orbits, ranging only"
    );
    println!(
        "  {:<44} {:>6} {:>6} {:>6}   {:>6} {:>6}",
        "", "min", "median", "max", "f400", "f800"
    );
    forecast("Juno/Cassini, states only", &jc, Nuisance::STATES_ONLY);
    forecast(
        "Juno/Cassini, + Sun's mass, Kuiper rings",
        &jc,
        Nuisance::WITH_RINGS,
    );
    let (name, sigma, f) = TABLE_4[ROW_OLD_JUNO_CASSINI];
    println!(
        "  {:<44} {:>6.3} {:>6.3} {:>6.2}   {:>5.1}% {:>5.1}%",
        format!("paper, Old {name}"),
        sigma[0],
        sigma[1],
        sigma[2],
        f[0],
        f[1]
    );
    forecast("J/C + Mars, states only", &all, Nuisance::STATES_ONLY);
    forecast(
        "J/C + Mars, + Sun's mass, Kuiper rings",
        &all,
        Nuisance::WITH_RINGS,
    );
    let (name, sigma, f) = TABLE_4[ROW_NOMINAL];
    println!(
        "  {:<44} {:>6.3} {:>6.3} {:>6.2}   {:>5.1}% {:>5.1}%",
        format!("paper, {name}"),
        sigma[0],
        sigma[1],
        sigma[2],
        f[0],
        f[1]
    );
    forecast(
        "Mars only, + Sun's mass, Kuiper rings",
        &mars_ranging(),
        Nuisance::WITH_RINGS,
    );
}
