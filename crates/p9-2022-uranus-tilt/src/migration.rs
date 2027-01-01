//! Migrating five-planet forcing and inertial spin integration.
//!
//! Equations: Lu & Laughlin (2022), Eqs. 10–11 and 18. Numerical initial
//! elements are documented in `data/README.md`; only parameter facts were
//! consulted in the unlicensed author repository. No author code is included.
//! This independent implementation calls the core democratic-heliocentric
//! WHM directly, uses Jacobi initial/output elements, and integrates the
//! inertial vector torque with RK4. It is not the authors' IAS15 solver.

use p9_core::constants::{GM_SUN, YEAR_DAYS};
use p9_core::integrator::whm::WhmIntegrator;
use p9_core::types::{
    cartesian_to_elements, elements_to_cartesian, MassiveBody, OrbitalElements, SimConfig,
    StateVector,
};
use serde::{Deserialize, Serialize};
pub fn initial() -> Vec<MassiveBody> {
    let raw: [[f64; 6]; 5] = [
        [0.0009548, 5.2035, 0.0485, 0.02275, 1.7543, 0.2427],
        [0.00028588, 9.5407, 0.05497, 0.04342, 1.9827, 1.612],
        [4.366e-5, 19.19, 0.04723, 0.0135, 1.292, 2.9834],
        [5.151e-5, 30.075, 0.0087, 0.0309, 2.3, 0.7728],
        [3e-5, 40.0, 0.5, 20_f64.to_radians(), 0.017, 4.311],
    ];
    let build = |incs: &[f64]| {
        let mut bodies: Vec<MassiveBody> = Vec::new();
        for (k, r) in raw.iter().enumerate() {
            let interior = 1.0 + bodies.iter().map(|p| p.mass).sum::<f64>();
            let mut state = elements_to_cartesian(
                &OrbitalElements {
                    a: r[1],
                    e: r[2],
                    i: incs[k],
                    omega_big: r[4],
                    omega: r[5] - r[4],
                    mean_anomaly: 0.0,
                },
                GM_SUN * (interior + r[0]),
            );
            for p in &bodies {
                state.pos += p.state.pos * (p.mass / interior);
                state.vel += p.state.vel * (p.mass / interior);
            }
            bodies.push(MassiveBody {
                name: k.to_string(),
                gm: GM_SUN * r[0],
                mass: r[0],
                radius_au: 0.0,
                state,
            });
        }
        bodies
    };
    let b = build(&raw.map(|r| r[3]));
    // Explicit Sun-at-origin convention for the otherwise unarchived Horizons
    // Sun offset. Source inclination reassignment is not a rigid rotation.
    let l = b
        .iter()
        .map(|p| p.state.pos.cross(&p.state.vel) * p.mass)
        .reduce(|a, x| a + x)
        .unwrap()
        .normalize();
    let incs: Vec<_> = b
        .iter()
        .map(|p| {
            p.state
                .pos
                .cross(&p.state.vel)
                .normalize()
                .dot(&l)
                .clamp(-1.0, 1.0)
                .acos()
        })
        .collect();
    build(&incs)
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| a[k] * b[k]).sum()
}
fn normal(a: [f64; 3]) -> [f64; 3] {
    let r = dot(a, a).sqrt();
    a.map(|v| v / r)
}
fn add(a: [f64; 3], b: [f64; 3], scale: f64) -> [f64; 3] {
    std::array::from_fn(|k| a[k] + scale * b[k])
}
fn torque(s: [f64; 3], n: [f64; 3], e: f64, alpha: f64) -> [f64; 3] {
    let factor = alpha.to_radians() / 3600.0 * dot(s, n) / (1.0 - e * e).powf(1.5);
    [
        s[1] * n[2] - s[2] * n[1],
        s[2] * n[0] - s[0] * n[2],
        s[0] * n[1] - s[1] * n[0],
    ]
    .map(|x| x * factor)
}
fn spin_step(
    s: [f64; 3],
    n0: [f64; 3],
    n1: [f64; 3],
    e0: f64,
    e1: f64,
    alpha: f64,
    h: f64,
) -> [f64; 3] {
    let mid = normal(std::array::from_fn(|k| 0.5 * (n0[k] + n1[k])));
    let k1 = torque(s, n0, e0, alpha);
    let k2 = torque(add(s, k1, h / 2.0), mid, (e0 + e1) / 2.0, alpha);
    let k3 = torque(add(s, k2, h / 2.0), mid, (e0 + e1) / 2.0, alpha);
    let k4 = torque(add(s, k3, h), n1, e1, alpha);
    normal(std::array::from_fn(|k| {
        s[k] + h / 6.0 * (k1[k] + 2.0 * k2[k] + 2.0 * k3[k] + k4[k])
    }))
}
fn advance_spin(
    s: [f64; 3],
    prev: ([f64; 3], f64),
    now: ([f64; 3], f64),
    alpha: f64,
    span: f64,
) -> Option<[f64; 3]> {
    let e = prev.1.max(now.1);
    let angle = span * alpha.to_radians() / 3600.0 / (1.0 - e * e).powf(1.5);
    let n = (angle / 0.01).ceil().max(1.0) as usize;
    if n > 100_000 {
        return None;
    }
    let mut spin = s;
    for k in 0..n {
        let interpolate = |f: f64| {
            (
                normal(std::array::from_fn(|j| {
                    prev.0[j] * (1.0 - f) + now.0[j] * f
                })),
                prev.1 * (1.0 - f) + now.1 * f,
            )
        };
        let a = interpolate(k as f64 / n as f64);
        let b = interpolate((k + 1) as f64 / n as f64);
        spin = spin_step(spin, a.0, b.0, a.1, b.1, alpha, span / n as f64);
    }
    Some(spin)
}
fn jacobi(b: &[MassiveBody], k: usize) -> (StateVector, f64) {
    let interior = 1.0 + b[..k].iter().map(|p| p.mass).sum::<f64>();
    let mut state = b[k].state;
    for p in &b[..k] {
        state.pos -= p.state.pos * (p.mass / interior);
        state.vel -= p.state.vel * (p.mass / interior);
    }
    (state, GM_SUN * (interior + b[k].mass))
}
fn pole(b: &[MassiveBody]) -> ([f64; 3], f64) {
    let (state, gm) = jacobi(b, 2);
    let p = state.pos.cross(&state.vel).normalize();
    let e = cartesian_to_elements(&state, gm).e;
    ([p.x, p.y, p.z], e)
}
fn migration(b: &mut [MassiveBody], dt: f64, tau: f64) {
    let (state, _) = jacobi(b, 4);
    b[4].state.vel += state.vel * (dt / (4.0 * tau)).exp_m1();
}

fn dt_limit(b: &[MassiveBody], max: f64) -> f64 {
    let mut dt = max;
    for i in 0..b.len() {
        for j in i + 1..b.len() {
            let d = (b[i].state.pos - b[j].state.pos).norm();
            let hills = b[i].state.pos.norm() * (b[i].mass / 3.0).cbrt()
                + b[j].state.pos.norm() * (b[j].mass / 3.0).cbrt();
            if d < 3.0 * hills {
                let dynamical = (d.powi(3) / (b[i].gm + b[j].gm)).sqrt();
                let crossing = d / (b[i].state.vel - b[j].state.vel).norm();
                dt = dt.min(0.025 * dynamical.min(crossing));
            }
        }
    }
    dt
}

/// The paper's Fig. 9 rate, fixed before integration; never fitted to a peak.
pub const SHOWCASE_ALPHA: f64 = 5.305;
/// Published caption and body differ by 0.03 degrees.
pub const PUBLISHED_PEAK_CAPTION: f64 = 103.46;
pub const PUBLISHED_PEAK_TEXT: f64 = 103.49;
pub const PUBLISHED_FINAL_A: f64 = 445.39;

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct Config {
    pub duration_yr: f64,
    pub max_step_yr: f64,
    pub migration_tau_yr: f64,
    pub spin_step_yr: f64,
    pub output_step_yr: f64,
}
impl Default for Config {
    fn default() -> Self {
        Self {
            duration_yr: 1e8,
            max_step_yr: 0.25,
            migration_tau_yr: 4e7,
            spin_step_yr: 100.0,
            output_step_yr: 20_000.0,
        }
    }
}
#[derive(Debug, Serialize, Deserialize)]
pub struct Snapshot {
    pub time_yr: f64,
    pub a9_au: f64,
    pub a_uranus_au: f64,
    pub a_neptune_au: f64,
    pub e_uranus: f64,
    pub inclination_uranus_deg: f64,
    pub obliquity_deg: [f64; 2],
}
#[derive(Debug, Serialize, Deserialize)]
pub struct Run {
    pub config: Config,
    pub status: String,
    pub completed_yr: f64,
    pub steps: u64,
    pub refined_steps: u64,
    pub minimum_step_days: f64,
    pub alpha_arcsec_yr: [f64; 2],
    pub peak_deg: [f64; 2],
    pub snapshots: Vec<Snapshot>,
}
fn snapshot(b: &[MassiveBody], t: f64, obliquity_deg: [f64; 2]) -> Snapshot {
    let elements: Vec<_> = (0..b.len())
        .map(|k| {
            let (s, gm) = jacobi(b, k);
            cartesian_to_elements(&s, gm)
        })
        .collect();
    Snapshot {
        time_yr: t / YEAR_DAYS,
        a9_au: elements[4].a,
        a_uranus_au: elements[2].a,
        a_neptune_au: elements[3].a,
        e_uranus: elements[2].e,
        inclination_uranus_deg: elements[2].i.to_degrees(),
        obliquity_deg,
    }
}
/// Full integration, returning an explicit termination status if the bound
/// orbit/spin model ceases to apply. A partial history is never a 100 Myr peak.
pub fn integrate(config: Config) -> Run {
    for x in [
        config.duration_yr,
        config.max_step_yr,
        config.migration_tau_yr,
        config.spin_step_yr,
        config.output_step_yr,
    ] {
        assert!(x.is_finite() && x > 0.0);
    }
    let mut bodies = initial();
    let wh = WhmIntegrator {
        parallel: false,
        extra_forces: vec![],
    };
    let sim = SimConfig::standard_4gyr();
    let base = config.max_step_yr * YEAR_DAYS;
    let tau = config.migration_tau_yr * YEAR_DAYS;
    let stop = config.duration_yr * YEAR_DAYS;
    let mut t = 0.0;
    let mut prev = pole(&bodies);
    // Source spin orientation is 2.5 deg to z, not necessarily to the orbit.
    let mut spins = [[0.0, 2.5_f64.to_radians().sin(), 2.5_f64.to_radians().cos()]; 2];
    let mut tilt = spins.map(|s| dot(s, prev.0).clamp(-1.0, 1.0).acos().to_degrees());
    let mut run = Run {
        config,
        status: "completed".into(),
        completed_yr: 0.0,
        steps: 0,
        refined_steps: 0,
        minimum_step_days: base,
        alpha_arcsec_yr: [SHOWCASE_ALPHA, 0.045],
        peak_deg: tilt,
        snapshots: vec![snapshot(&bodies, t, tilt)],
    };
    let mut next_output = config.output_step_yr * YEAR_DAYS;
    'outer: while t < stop {
        let end = (t + config.spin_step_yr * YEAR_DAYS).min(stop);
        let span = (end - t) / YEAR_DAYS;
        while t < end {
            let dt = dt_limit(&bodies, base).min(end - t);
            if !dt.is_finite() || dt < 1e-6 {
                run.status = "unresolved massive encounter".into();
                break 'outer;
            }
            if dt < base * 0.99 {
                run.refined_steps += 1;
            }
            run.minimum_step_days = run.minimum_step_days.min(dt);
            migration(&mut bodies, dt, tau);
            wh.step(&mut bodies, &mut [], &mut [], dt, &sim);
            migration(&mut bodies, dt, tau);
            t += dt;
            run.steps += 1;
        }
        let now = pole(&bodies);
        if !now.1.is_finite() || now.1 >= 1.0 {
            run.status = "Uranus osculating orbit unbound; spin model stopped".into();
            break;
        }
        for k in 0..2 {
            let Some(next) = advance_spin(spins[k], prev, now, run.alpha_arcsec_yr[k], span) else {
                run.status = "unresolved spin integration near parabolic Uranus orbit".into();
                break 'outer;
            };
            spins[k] = next;
            tilt[k] = dot(spins[k], now.0).clamp(-1.0, 1.0).acos().to_degrees();
            run.peak_deg[k] = run.peak_deg[k].max(tilt[k]);
        }
        prev = now;
        if t >= next_output || t >= stop {
            let s = snapshot(&bodies, t, tilt);
            if s.a9_au < 0.0 || bodies[4].state.pos.norm() > 10000.0 {
                run.status = "Planet Nine ejected; comparison stopped".into();
                run.snapshots.push(s);
                break;
            }
            run.snapshots.push(s);
            next_output += config.output_step_yr * YEAR_DAYS;
        }
    }
    run.completed_yr = t / YEAR_DAYS;
    run
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn jacobi_elements_round_trip() {
        let b = initial();
        for (k, a) in [5.2035, 9.5407, 19.19, 30.075, 40.0]
            .into_iter()
            .enumerate()
        {
            let (s, gm) = jacobi(&b, k);
            assert!((cartesian_to_elements(&s, gm).a - a).abs() < 1e-10);
        }
    }
    #[test]
    fn fixed_orbit_spin_has_constant_obliquity() {
        let n = [0.0, 0.0, 1.0];
        let mut s = [0.3, 0.4, (0.75_f64).sqrt()];
        let z = s[2];
        for _ in 0..1000 {
            s = spin_step(s, n, n, 0.1, 0.1, SHOWCASE_ALPHA, 100.0);
        }
        assert!((s[2] - z).abs() < 1e-11);
        assert!((dot(s, s) - 1.0).abs() < 1e-14);
    }
    #[test]
    fn isolated_migration_has_the_requested_exponential_rate() {
        let mut b = initial();
        let old = jacobi(&b, 4).0.vel;
        migration(&mut b, 10.0, 1e4);
        let new = jacobi(&b, 4).0.vel;
        assert!((new.norm() / old.norm() - (10.0_f64 / 4e4).exp()).abs() < 1e-14);
        // No spurious relative kick to an interior planet.
        assert_eq!(b[2].state.vel, initial()[2].state.vel);
    }
    #[test]
    fn forcing_prefix_matches_independent_ias15() {
        let reference: serde_json::Value =
            serde_json::from_str(include_str!("../data/forcing-validation.json")).unwrap();
        let cfg = Config {
            duration_yr: 10000.0,
            max_step_yr: 0.125,
            output_step_yr: 10000.0,
            ..Config::default()
        };
        let run = integrate(cfg);
        assert_eq!(run.status, "completed");
        let last = run.snapshots.last().unwrap();
        assert!((last.a9_au - reference["a9_au"].as_f64().unwrap()).abs() < 1e-4);
        assert!((last.a_uranus_au - reference["a_uranus_au"].as_f64().unwrap()).abs() < 1e-5);
        assert!((last.e_uranus - reference["e_uranus"].as_f64().unwrap()).abs() < 3e-6);
        assert!(
            (last.inclination_uranus_deg - reference["inclination_uranus_deg"].as_f64().unwrap())
                .abs()
                < 4e-6
        );
    }
    #[test]
    fn short_forcing_and_spin_converge_when_step_is_halved() {
        let cfg = Config {
            duration_yr: 10000.0,
            output_step_yr: 10000.0,
            ..Config::default()
        };
        let a = integrate(cfg);
        let b = integrate(Config {
            max_step_yr: 0.125,
            ..cfg
        });
        assert_eq!(a.status, "completed");
        assert_eq!(b.status, "completed");
        let x = a.snapshots.last().unwrap();
        let y = b.snapshots.last().unwrap();
        assert!((x.a9_au - y.a9_au).abs() < 0.02, "{} {}", x.a9_au, y.a9_au);
        assert!((a.peak_deg[0] - b.peak_deg[0]).abs() < 0.01);
    }
}
