//! Conditional mean-plane likelihood of Siraj, Chyba & Tremaine Eq. 16.
//! beta = gamma*m removes the unit-vector constraint. This fits observed
//! positions and orbital poles; it is separate from the illustrative torque model.
use nalgebra::{Matrix3, Vector3};
use p9_core::analysis::circular::ln_bessel_i0;
use p9_core::constants::GM_SUN;
use p9_core::types::OrbitalElements;
use serde::{Deserialize, Serialize};

/// Section 3, sqrt(2 Delta log L) for 80-200 and 80-400 AU, respectively.
pub const PUBLISHED_LR_STATISTICS: [f64; 2] = [2.52, 2.74];

#[derive(Deserialize)]
pub struct Object {
    pub name: String,
    pub paper_a_au: f64,
    pub epoch_jd: f64,
    pub a_au: f64,
    pub e: f64,
    pub i_deg: f64,
    pub node_deg: f64,
    pub argp_deg: f64,
    pub mean_anomaly_deg: f64,
}
#[derive(Deserialize)]
pub struct Frame {
    pub date: String,
    pub jd: f64,
    pub sun_pos_au: [f64; 3],
    pub sun_vel_au_day: [f64; 3],
}
#[derive(Deserialize)]
struct Source {
    frames: Vec<Frame>,
}
pub fn objects() -> Vec<Object> {
    serde_json::from_str(include_str!("../data/table1_mpc.json")).unwrap()
}
pub fn frames() -> Vec<Frame> {
    serde_json::from_str::<Source>(include_str!("../data/source.json"))
        .unwrap()
        .frames
}
#[derive(Clone)]
pub struct Observation {
    pub position: Vector3<f64>,
    pub pole: Vector3<f64>,
}
pub fn observation(o: &Object, frame: &Frame) -> Observation {
    let el = OrbitalElements {
        a: o.a_au,
        e: o.e,
        i: o.i_deg.to_radians(),
        omega: o.argp_deg.to_radians(),
        omega_big: o.node_deg.to_radians(),
        mean_anomaly: o.mean_anomaly_deg.to_radians()
            + (GM_SUN / o.a_au.powi(3)).sqrt() * (frame.jd - o.epoch_jd),
    };
    let state = el.to_state_vector(GM_SUN);
    let r = state.pos + Vector3::from(frame.sun_pos_au);
    let v = state.vel + Vector3::from(frame.sun_vel_au_day);
    Observation {
        position: r.normalize(),
        pole: r.cross(&v).normalize(),
    }
}
/// Equation 16, with the beta-independent normalization omitted.
pub fn log_likelihood(data: &[Observation], beta: &Vector3<f64>) -> f64 {
    data.iter()
        .map(|o| beta.dot(&o.pole) - ln_bessel_i0(beta.cross(&o.position).norm()))
        .sum()
}
/// Concave likelihood maximization in the three unconstrained beta components.
/// Damped Newton with central finite differences; no paper output in the fit.
fn maximize(data: &[Observation]) -> (Vector3<f64>, bool) {
    let mut x = Vector3::zeros();
    for _ in 0..100 {
        let f = log_likelihood(data, &x);
        let h = 1e-4 * (1. + x.norm());
        let basis = [Vector3::x() * h, Vector3::y() * h, Vector3::z() * h];
        let mut g = Vector3::zeros();
        let mut hes = Matrix3::zeros();
        for j in 0..3 {
            let a = log_likelihood(data, &(x + basis[j]));
            let b = log_likelihood(data, &(x - basis[j]));
            g[j] = (a - b) / (2. * h);
            hes[(j, j)] = (a - 2. * f + b) / (h * h);
            for k in 0..j {
                let v = (log_likelihood(data, &(x + basis[j] + basis[k]))
                    - log_likelihood(data, &(x + basis[j] - basis[k]))
                    - log_likelihood(data, &(x - basis[j] + basis[k]))
                    + log_likelihood(data, &(x - basis[j] - basis[k])))
                    / (4. * h * h);
                hes[(j, k)] = v;
                hes[(k, j)] = v;
            }
        }
        if g.norm() < 1e-7 {
            return (x, true);
        }
        let Some(step) = (-hes).lu().solve(&g) else {
            return (x, false);
        };
        let mut rate = 1.;
        let mut found = false;
        for _ in 0..30 {
            if log_likelihood(data, &(x + rate * step)) >= f {
                found = true;
                break;
            }
            rate *= 0.5;
        }
        if !found {
            return (x, g.norm() < 1e-5);
        }
        x += rate * step;
        if (rate * step).norm() < 1e-7 * (1. + x.norm()) {
            return (x, true);
        }
    }
    (x, false)
}
/// Profile gamma again at the null plane, not at the best-plane gamma.
fn fixed_plane(data: &[Observation], pole: &Vector3<f64>) -> f64 {
    let mut high = 16.;
    while log_likelihood(data, &(pole * high)) > log_likelihood(data, &(pole * (high / 2.)))
        && high < 65536.
    {
        high *= 2.;
    }
    let (mut lo, mut hi) = (0., high);
    for _ in 0..100 {
        let a = lo + (hi - lo) / 3.;
        let b = hi - (hi - lo) / 3.;
        if log_likelihood(data, &(pole * a)) < log_likelihood(data, &(pole * b)) {
            lo = a;
        } else {
            hi = b;
        }
    }
    log_likelihood(data, &(pole * ((lo + hi) / 2.)))
}
#[derive(Serialize)]
pub struct Fit {
    pub n: usize,
    pub inclination_deg: f64,
    pub node_deg: f64,
    pub gamma: f64,
    pub log_likelihood: f64,
    pub null_log_likelihood: f64,
    /// Paper's likelihood-ratio statistic sqrt(2 Delta log L), not a 1-d Gaussian Z.
    pub sqrt_2_delta_log_likelihood: f64,
    /// Chi-square with two orientation parameters, as in Section 3.
    pub false_alarm_probability: f64,
    pub converged: bool,
}
pub fn fit(data: &[Observation]) -> Fit {
    let (beta, converged) = maximize(data);
    let gamma = beta.norm();
    let pole = beta / gamma;
    let i = 1.6_f64.to_radians();
    let node = 107_f64.to_radians();
    let inv = Vector3::new(i.sin() * node.sin(), -i.sin() * node.cos(), i.cos());
    let ll = log_likelihood(data, &beta);
    let null = fixed_plane(data, &inv);
    let delta = (ll - null).max(0.);
    Fit {
        n: data.len(),
        inclination_deg: pole.z.clamp(-1., 1.).acos().to_degrees(),
        node_deg: pole.x.atan2(-pole.y).to_degrees().rem_euclid(360.),
        gamma,
        log_likelihood: ll,
        null_log_likelihood: null,
        sqrt_2_delta_log_likelihood: (2. * delta).sqrt(),
        false_alarm_probability: (-delta).exp(),
        converged,
    }
}
pub fn results() -> serde_json::Value {
    let objects = objects();
    serde_json::json!(frames()
        .iter()
        .map(|frame| {
            let bins: Vec<_> = [(80., 200.), (200., 400.), (80., 400.)]
                .iter()
                .map(|&(lo, hi)| {
                    let data: Vec<_> = objects
                        .iter()
                        .filter(|o| o.paper_a_au >= lo && o.paper_a_au < hi)
                        .map(|o| observation(o, frame))
                        .collect();
                    serde_json::json!({"lo_au":lo,"hi_au":hi,"fit":fit(&data)})
                })
                .collect();
            serde_json::json!({"epoch_jd":frame.jd,"date":frame.date,"bins":bins})
        })
        .collect::<Vec<_>>())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn conditional_poles_are_normal_to_positions_and_fits_converge() {
        let rows = objects();
        assert_eq!(rows.len(), 46);
        for f in frames() {
            let data: Vec<_> = rows.iter().map(|r| observation(r, &f)).collect();
            assert!(data.iter().all(|o| o.position.dot(&o.pole).abs() < 1e-12));
            let fit = fit(&data);
            assert!(fit.converged);
            assert!(fit.log_likelihood >= fit.null_log_likelihood);
            assert!((0.0..=1.0).contains(&fit.false_alarm_probability));
        }
    }
    #[test]
    fn symmetric_orbits_recover_the_known_plane() {
        let tilt = 20_f64.to_radians();
        let mut data = Vec::new();
        for k in 0..24 {
            let node = std::f64::consts::TAU * k as f64 / 24.;
            let pole = Vector3::new(
                tilt.sin() * node.sin(),
                -tilt.sin() * node.cos(),
                tilt.cos(),
            );
            let u = Vector3::z().cross(&pole).normalize();
            let v = pole.cross(&u);
            for j in 0..8 {
                let t = std::f64::consts::TAU * j as f64 / 8.;
                data.push(Observation {
                    position: u * t.cos() + v * t.sin(),
                    pole,
                });
            }
        }
        let result = fit(&data);
        assert!(result.converged);
        assert!(result.inclination_deg < 1e-4);
    }
    #[test]
    fn likelihood_is_rotation_invariant() {
        let f = &frames()[0];
        let d: Vec<_> = objects().iter().map(|o| observation(o, f)).collect();
        let r = nalgebra::Rotation3::from_euler_angles(0.3, -0.6, 1.2);
        let b = Vector3::new(1., 2., 10.);
        let rot: Vec<_> = d
            .iter()
            .map(|o| Observation {
                position: r * o.position,
                pole: r * o.pole,
            })
            .collect();
        assert!((log_likelihood(&d, &b) - log_likelihood(&rot, &(r * b))).abs() < 1e-10);
    }
}
