//! Prints the reproduced numbers of Chen et al. (2022), arXiv:2209.13089,
//! next to the published ones. The clone run here is the reduced default
//! (8 clones, 1 Myr); the long runs are the `#[ignore]` tests.

use p9_2022_low_inclination::clones::{integrate_clones, sample_clones, DT_DAYS};
use p9_2022_low_inclination::orbit::{
    delta_varpi_deg, diameter_km, nominal_elements, perihelion_au, ALBEDO_HIGH, ALBEDO_LOW, H_TABLE,
};
use p9_2022_low_inclination::secular::{
    ecliptic_inclination_range, inclination_to_pole, invariable_pole, quadrupole_nodal_period_yr,
};
use p9_core::analysis::resonance::resonance_semi_major_axis;
use p9_core::constants::{A_NEPTUNE_AU, RAD2DEG};
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::types::P9Params;

fn main() {
    let el = nominal_elements();
    let bodies = giant_planets_j2000();
    let hp = P9Params::mcmc_2021();

    println!("Chen et al. (2022), arXiv:2209.13089: 2016 SD106");
    println!("{:<44} {:>12} {:>12}", "quantity", "published", "ours");
    let row = |name: &str, publ: &str, ours: f64| println!("{name:<44} {publ:>12} {ours:>12.2}");

    row("perihelion q (au)", "42.6", perihelion_au(&el));
    row(
        "longitude of perihelion (deg)",
        "~22",
        el.longitude_of_perihelion() * RAD2DEG,
    );
    row(
        "Δϖ to Brown & Batygin (2021) planet (deg)",
        "in cluster",
        delta_varpi_deg(&el, &hp),
    );
    row(
        "diameter at p = 0.51 (km)",
        "~80",
        diameter_km(H_TABLE, ALBEDO_HIGH),
    );
    row(
        "diameter at p = 0.05 (km)",
        "~250",
        diameter_km(H_TABLE, ALBEDO_LOW),
    );
    row(
        "1:40 resonance with Neptune (au)",
        "~351",
        resonance_semi_major_axis(40, 1, A_NEPTUNE_AU),
    );
    row(
        "1:41 resonance with Neptune (au)",
        "~357",
        resonance_semi_major_axis(41, 1, A_NEPTUNE_AU),
    );

    let pole = invariable_pole(&bodies);
    let i_inv = pole.z.acos();
    let i_free = inclination_to_pole(&el, &pole);
    let (i_lo, i_hi) = ecliptic_inclination_range(i_free, i_inv);
    row("ecliptic i, secular minimum (deg)", "4", i_lo * RAD2DEG);
    row("ecliptic i, secular maximum (deg)", "7", i_hi * RAD2DEG);
    row(
        "i oscillation period, quadrupole (Myr)",
        "~100",
        quadrupole_nodal_period_yr(&el, &bodies, i_free) / 1e6,
    );

    let clones = sample_clones(8, 2022, &bodies);
    let hist = integrate_clones(&clones, 1.0e6, DT_DAYS, 200);
    let survived = hist.iter().filter(|h| h.survived).count();
    let max_dq = hist.iter().map(|h| h.max_dq()).fold(0.0, f64::max);
    let period = hist[0].nodal_period_yr();
    println!("N-body, 8 clones x 1 Myr, four giant planets, dt = {DT_DAYS} d:");
    row(
        "clones surviving (fraction)",
        "1.00 (1 Gyr)",
        survived as f64 / hist.len() as f64,
    );
    row("max |Δq| (au)", "< 1", max_dq);
    row("nodal period, best fit (Myr)", "~100", period / 1e6);
}
