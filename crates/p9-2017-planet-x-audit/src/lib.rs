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
//! This earlier baseline used the WRONG epoch: page 7 specifies August 28.
//! The new `reconstruct` corrects this and extends through closest approach.
//! Paper-specific GUI orientation and the exact pre-collision stopping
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
fn planets_from(data: &str) -> Vec<MassiveBody> {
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
    let rows: Vec<Row> = serde_json::from_str(data).unwrap();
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
    let mut without = planets_from(include_str!("../data/states-1992.json"));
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

/// Days from the explicitly stated 1992-08-28 to 2012-12-21, midnight.
pub const PAPER_SPAN_DAYS: f64 = 7420.0;
#[derive(Clone, Copy, Debug)]
pub enum Frame {
    Ecliptic,
    Equatorial,
}
#[derive(Clone, Copy, Debug)]
pub enum Method {
    WisdomHolman,
    Verlet,
}
/// Pairwise direct Newtonian heliocentric accelerations, including solar recoil.
fn accelerations(bodies: &[MassiveBody]) -> Vec<Vector3<f64>> {
    bodies
        .iter()
        .enumerate()
        .map(|(i, b)| {
            let mut a = -(GM_SUN + b.gm) * b.state.pos / b.state.pos.norm().powi(3);
            for (j, c) in bodies.iter().enumerate() {
                if i != j {
                    let d = c.state.pos - b.state.pos;
                    a += c.gm * (d / d.norm().powi(3) - c.state.pos / c.state.pos.norm().powi(3));
                }
            }
            a
        })
        .collect()
}
fn verlet_step(bodies: &mut [MassiveBody], dt: f64) {
    let a = accelerations(bodies);
    for (b, a) in bodies.iter_mut().zip(a) {
        b.state.vel += 0.5 * dt * a;
        b.state.pos += dt * b.state.vel;
    }
    let a = accelerations(bodies);
    for (b, a) in bodies.iter_mut().zip(a) {
        b.state.vel += 0.5 * dt * a;
    }
}
#[derive(Debug)]
pub struct Reconstruction {
    /// Osculating-period differences at the paper's calendar endpoint.
    pub endpoint_changes_days: [f64; 4],
    /// Same differences at the minimum Earth separation in the extended run.
    pub closest_changes_days: [f64; 4],
    pub closest_earth_au: f64,
    pub closest_day_from_start: f64,
    pub perihelion_au: f64,
    pub perihelion_day_from_start: f64,
    pub endpoint_separation_au: f64,
}
/// Start at the paper's exact date, with its unmodified rounded state.
/// Continue 365 days beyond the named encounter to locate the actual approach.
/// No angles, speeds or stopping times are fitted to Table 3.
pub fn reconstruct(step_days: f64, frame: Frame, method: Method) -> Reconstruction {
    use p9_core::coords::sky::equatorial_to_ecliptic_matrix;
    assert!(step_days > 0.0 && step_days <= 10.0);
    let mut without = planets_from(include_str!("../data/august-1992/states.json"));
    let mut with = without.clone();
    let mut state = table_state();
    if matches!(frame, Frame::Equatorial) {
        let rotation = equatorial_to_ecliptic_matrix();
        state = StateVector::new(rotation * state.pos, rotation * state.vel);
    }
    with.push(MassiveBody {
        name: "Table 2 Planet X".into(),
        gm: GM_JUPITER,
        mass: GM_JUPITER / GM_SUN,
        radius_au: 0.0,
        state,
    });
    let integrator = WhmIntegrator::new();
    let config = SimConfig::standard_4gyr();
    let mut out = Reconstruction {
        endpoint_changes_days: [0.0; 4],
        closest_changes_days: [0.0; 4],
        closest_earth_au: f64::INFINITY,
        closest_day_from_start: 0.0,
        perihelion_au: f64::INFINITY,
        perihelion_day_from_start: 0.0,
        endpoint_separation_au: 0.0,
    };
    let mut time = 0.0;
    for end in [PAPER_SPAN_DAYS, PAPER_SPAN_DAYS + 365.0] {
        while time < end - 1e-9 {
            let dt = step_days.min(end - time);
            match method {
                Method::WisdomHolman => {
                    integrator.step(&mut with, &mut [], &mut [], dt, &config);
                    integrator.step(&mut without, &mut [], &mut [], dt, &config);
                }
                Method::Verlet => {
                    verlet_step(&mut with, dt);
                    verlet_step(&mut without, dt);
                }
            }
            time += dt;
            let distance = (with[8].state.pos - with[2].state.pos).norm();
            if distance < out.closest_earth_au {
                out.closest_earth_au = distance;
                out.closest_day_from_start = time;
                out.closest_changes_days = std::array::from_fn(|i| {
                    osculating_period_days(&with[i]) - osculating_period_days(&without[i])
                });
            }
            let r = with[8].state.pos.norm();
            if r < out.perihelion_au {
                out.perihelion_au = r;
                out.perihelion_day_from_start = time;
            }
        }
        if end == PAPER_SPAN_DAYS {
            out.endpoint_changes_days = std::array::from_fn(|i| {
                osculating_period_days(&with[i]) - osculating_period_days(&without[i])
            });
            out.endpoint_separation_au = (with[8].state.pos - with[2].state.pos).norm();
        }
    }
    out
}

/// Two-body range allowed by half a last printed digit in Table 2. This is
/// a precision audit, not a posterior or a search for a successful collision.
pub fn table_precision_envelope() -> ([f64; 2], [f64; 2]) {
    let mut arrival = [f64::INFINITY, f64::NEG_INFINITY];
    let mut perihelion = arrival;
    for bits in 0..16 {
        let sign = |j| if bits & (1 << j) == 0 { -1.0 } else { 1.0 };
        let s = StateVector::new(
            Vector3::new(4.60 + sign(0) * 0.005, -39.9 + sign(1) * 0.05, 0.0),
            Vector3::new(0.30 + sign(2) * 0.005, 6.35 + sign(3) * 0.005, 0.0) * KMS_TO_AUDAY,
        );
        let el = cartesian_to_elements(&s, GM_SUN + GM_JUPITER);
        assert!(el.e < 1.0);
        let t = (TAU - el.mean_anomaly) / el.mean_motion(GM_SUN + GM_JUPITER);
        let q = el.a * (1.0 - el.e);
        arrival[0] = arrival[0].min(t);
        arrival[1] = arrival[1].max(t);
        perihelion[0] = perihelion[0].min(q);
        perihelion[1] = perihelion[1].max(q);
    }
    (arrival, perihelion)
}
