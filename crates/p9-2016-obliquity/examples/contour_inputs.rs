//! Canonical inputs and old/new inclination conventions for the Fig. 2 audit.
//! Run: cargo run --release -p p9-2016-obliquity --example contour_inputs
use p9_2016_obliquity::secular_hamiltonian::{integrate_obliquity, SecularParams, SpinOrbitState};
use p9_2016_obliquity::solar_model::{I_HAT, K2_SUN, P_SUN_INITIAL_DAYS, P_SUN_PRESENT_DAYS};
use p9_core::constants::{EARTH_MASS_SOLAR, GYR_DAYS, G_AU3_MSUN_DAY2, RADIUS_SUN_AU, YEAR_DAYS};
use p9_core::initial_conditions::giant_planets::{
    giant_planet_angular_momentum, p9_angular_momentum, GIANT_PLANETS,
};
use serde_json::json;
fn solve(mass: f64, a: f64, e: f64, mutual: bool) -> Option<f64> {
    let lg = giant_planet_angular_momentum();
    let l9 = p9_angular_momentum(mass * EARTH_MASS_SOLAR, a, e);
    let tilt = |i: f64| {
        let init = if mutual {
            SpinOrbitState::from_mutual_inclination(i.to_radians(), 0.0, lg, l9)
        } else {
            SpinOrbitState::from_inclinations(i.to_radians(), 0.0, lg, l9)
        };
        let params = SecularParams {
            m9_solar: mass * EARTH_MASS_SOLAR,
            a9: a,
            e9: e,
            t_total: 4.5 * GYR_DAYS,
            dt: 5e4 * YEAR_DAYS,
        };
        integrate_obliquity(init, &params, params.t_total)
            .last()
            .unwrap()
            .obliquity
            .to_degrees()
            - 6.0
    };
    let (mut lo, mut hi) = (5.0, 50.0);
    let flo = tilt(lo);
    if flo * tilt(hi) > 0.0 {
        return None;
    }
    for _ in 0..24 {
        let mid = (lo + hi) / 2.0;
        if tilt(mid) * flo > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some((lo + hi) / 2.0)
}
fn main() {
    let mut cells = Vec::new();
    for mass in [10.0, 15.0, 20.0] {
        for (a, e) in [
            (400.0, 0.3),
            (400.0, 0.4),
            (400.0, 0.5),
            (500.0, 0.5),
            (600.0, 0.6),
        ] {
            cells.push(json!({"mass_earth":mass,"a_au":a,"e":e,
                "legacy_i_deg":solve(mass,a,e,false),"mutual_i_deg":solve(mass,a,e,true)}));
        }
    }
    println!(
        "{}",
        json!({"g":G_AU3_MSUN_DAY2,"gyr_days":GYR_DAYS,"earth_mass_solar":EARTH_MASS_SOLAR,
        "giants":GIANT_PLANETS,"r_sun_au":RADIUS_SUN_AU,"i_hat":I_HAT,"k2":K2_SUN,
        "initial_period_days":P_SUN_INITIAL_DAYS,"present_period_days":P_SUN_PRESENT_DAYS,"cells":cells})
    );
}
