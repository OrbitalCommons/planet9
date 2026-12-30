//! Cowley & Hughes (2017), Modelling the Dynamics of a Hypothetical Planet X
//! by way of Gravitational N-body Simulator, arXiv:1701.07711v1,
//! https://arxiv.org/abs/1701.07711.
//!
//! Section 2: Jupiter mass, period 3600 yr, perihelion 1 AU -> a=234.9 AU,
//! e~0.996 and perihelion speed 42.1 km/s. Independently derive these from
//! Kepler/vis-viva, then audit Table 2's rounded Cartesian state using core
//! orbital conversion. High eccentricity alone does not make a two-body orbit
//! unstable. Table 3 reports period changes [.11,.30,31.7,-3.10] days for
//! Mercury, Venus, Earth, Mars; Venus's listed 225.2-224.7 actually equals .5.
//! We run a labelled comparison N-body experiment, not the unavailable exact
//! AstroGrav collision setup: archived Horizons DE441 heliocentric J2000
//! states at 1992-12-21 TDB, interpret Table 2 in that same frame, integrate
//! 20 Julian years using core Wisdom-Holman with/without the perturber.
//! Paper-specific GUI orientation/epoch and the exact pre-collision stopping
//! event are not fully specified. Consequently Table 3 need not agree; every
//! difference is printed, never fitted by rotating the added planet.
//! Earth-Moon barycentre replaces Earth; no lunar/relativistic terms.
use nalgebra::Vector3;
use p9_core::constants::{
    AU_KM, DAY_S, GM_EARTH_MOON, GM_JUPITER, GM_MARS, GM_MERCURY, GM_NEPTUNE, GM_SATURN, GM_SUN,
    GM_URANUS, GM_VENUS, KMS_TO_AUDAY, YEAR_DAYS,
};
use p9_core::integrator::whm::WhmIntegrator;
use p9_core::types::{cartesian_to_elements, MassiveBody, OrbitalElements, SimConfig, StateVector};
use serde::Deserialize;
use std::f64::consts::TAU;
pub fn inferred_orbit() -> (f64, f64, f64) {
    let mu = GM_SUN + GM_JUPITER;
    let period = 3600.0 * YEAR_DAYS;
    let a = (mu * (period / TAU).powi(2)).cbrt();
    let e = 1.0 - 1.0 / a;
    let vp = (mu * (2.0 - 1.0 / a)).sqrt() * AU_KM / DAY_S;
    (a, e, vp)
}
pub fn table_state() -> StateVector {
    StateVector::new(
        Vector3::new(4.60, -39.9, 0.0),
        Vector3::new(0.30, 6.35, 0.0) * KMS_TO_AUDAY,
    )
}
pub fn table_elements() -> OrbitalElements {
    cartesian_to_elements(&table_state(), GM_SUN + GM_JUPITER)
}
#[derive(Deserialize)]
struct Row {
    body: usize,
    state: [f64; 6],
}
fn planets() -> Vec<MassiveBody> {
    let gm = [
        GM_MERCURY,
        GM_VENUS,
        GM_EARTH_MOON,
        GM_MARS,
        GM_JUPITER,
        GM_SATURN,
        GM_URANUS,
        GM_NEPTUNE,
    ];
    let rows: Vec<Row> = serde_json::from_str(include_str!("../data/states-1992.json")).unwrap();
    rows.into_iter()
        .map(|r| MassiveBody {
            name: format!("planet {}", r.body),
            gm: gm[r.body - 1],
            mass: gm[r.body - 1] / GM_SUN,
            radius_au: 0.0,
            state: StateVector::new(
                Vector3::new(r.state[0], r.state[1], r.state[2]),
                Vector3::new(r.state[3], r.state[4], r.state[5]),
            ),
        })
        .collect()
}
fn osculating_period_days(body: &MassiveBody) -> f64 {
    let mu = GM_SUN + body.gm;
    let a = (2.0 / body.state.pos.norm() - body.state.vel.norm_squared() / mu).recip();
    TAU * (a.powi(3) / mu).sqrt()
}
#[derive(Debug)]
pub struct Encounter {
    pub period_changes_days: [f64; 4],
    pub closest_earth_au: f64,
    pub minimum_planet_x_radius_au: f64,
}
pub fn experiment(step_days: f64) -> Encounter {
    assert!(step_days > 0.0 && step_days <= 1.0);
    let mut without = planets();
    let mut with = without.clone();
    with.push(MassiveBody {
        name: "Table 2 Planet X".into(),
        gm: GM_JUPITER,
        mass: GM_JUPITER / GM_SUN,
        radius_au: 0.0,
        state: table_state(),
    });
    let integrator = WhmIntegrator::new();
    let config = SimConfig::standard_4gyr();
    let count = (20.0 * YEAR_DAYS / step_days).ceil() as usize;
    let dt = 20.0 * YEAR_DAYS / count as f64;
    let mut closest = f64::INFINITY;
    let mut q = f64::INFINITY;
    for _ in 0..count {
        integrator.step(&mut with, &mut [], &mut [], dt, &config);
        integrator.step(&mut without, &mut [], &mut [], dt, &config);
        closest = closest.min((with[8].state.pos - with[2].state.pos).norm());
        q = q.min(with[8].state.pos.norm());
    }
    Encounter {
        period_changes_days: std::array::from_fn(|i| {
            osculating_period_days(&with[i]) - osculating_period_days(&without[i])
        }),
        closest_earth_au: closest,
        minimum_planet_x_radius_au: q,
    }
}
