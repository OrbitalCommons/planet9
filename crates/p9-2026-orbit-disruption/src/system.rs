//! The outer solar system of the paper's integrations: Sun, Jupiter, Saturn,
//! Uranus, Neptune and a massive Planet Nine, with a passing star.
//!
//! # While a star passes
//!
//! [`integrate_window`] steps the five bodies with p9-core's Wisdom–Holman
//! map ([`WhmIntegrator::step`]) at the paper's 192-day timestep
//! (Section 3.1). The star follows its Sun–star hyperbola
//! ([`kepler_drift`] about G(M☉ + m)) and acts on every body through the
//! heliocentric tide ([`perturbation_acceleration`]: direct pull minus its
//! pull on the Sun), applied as a kick between map steps, so the whole
//! scheme stays second order. The planets do not act back on the star (a
//! 10⁻³ effect on its path).
//!
//! The paper uses the same map in Jacobi coordinates with the star as the
//! outermost body; p9-core's map is in democratic heliocentric coordinates,
//! where a solar-mass body cannot be a member (its momentum would dominate
//! the solar-drift term), hence the external-tide form here.
//!
//! # Between stars
//!
//! Stars that matter are tens of Myr apart, and a direct integration of the
//! planets over 4.4 Gyr costs 8 × 10⁹ steps per run. Between windows the
//! planets act on P9 only secularly (q₉ ≥ 280 AU, far outside Neptune), so
//! [`propagate_secular`] advances P9's node and perihelion at the
//! orbit-averaged quadrupole rates of the four planets about their
//! invariable plane, leaving a and e fixed. `tests/headline.rs` checks those
//! rates, and the constancy of a and e, against the direct map.
//!
//! # P9's elements
//!
//! P9's orbit is measured in Jacobi form: relative to the barycentre of the
//! Sun and the four planets, with their summed mass. Heliocentric elements
//! carry the Sun's 12 m/s reflex motion about Jupiter, a ±16 AU wobble in
//! a9 at 700 AU. The paper's Fig. 4 plots a9 with that wobble, so its
//! elements are heliocentric; [`WindowResult`] reports both so that the
//! ensemble can count close encounters either way.
//!
//! Pluto (7 × 10⁻⁹ M☉) and general relativity, which the paper includes for
//! completeness, are left out: neither moves P9.

use crate::encounter::Encounter;
use nalgebra::{Matrix3, Vector3};
use p9_core::constants::{DEG2RAD, EARTH_MASS_SOLAR, GM_SUN};
use p9_core::forces::j2_secular::effective_j2;
use p9_core::initial_conditions::giant_planets::GIANT_PLANETS;
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::integrator::kepler_step::kepler_drift;
use p9_core::integrator::kick::perturbation_acceleration;
use p9_core::integrator::whm::{total_angular_momentum, WhmIntegrator};
use p9_core::types::{cartesian_to_elements, MassiveBody, OrbitalElements, SimConfig, StateVector};

/// Timestep of the ensemble integrations (days), Section 3.1.
pub const DT_DAYS: f64 = 192.0;

/// Number of giant planets ahead of P9 in the body list.
pub const N_GIANTS: usize = 4;

/// A present-day P9 orbit and mass (Fig. 2 caption).
#[derive(Debug, Clone, Copy)]
pub struct P9Orbit {
    pub mass_earth: f64,
    pub a_au: f64,
    pub e: f64,
    pub i_deg: f64,
    pub node_deg: f64,
    pub peri_deg: f64,
}

/// de la Fuente Marcos et al. (2016) orbit of the three 700 AU sets:
/// m9 = 10 M⊕, a9 = 700 AU, e9 = 0.6, I9 = 30° (Fig. 2), with Ω = 89° and
/// ω = 142° from Fig. 1.
pub const P9_SET_700: P9Orbit = P9Orbit {
    mass_earth: 10.0,
    a_au: 700.0,
    e: 0.6,
    i_deg: 30.0,
    node_deg: 89.0,
    peri_deg: 142.0,
};

/// Batygin & Brown (2021) orbit of the first set: m9 = 5 M⊕, a9 = 500 AU,
/// e9 = 0.25, I9 = 20° (Fig. 2). The paper does not print its node and
/// perihelion; the Fig. 1 angles are reused (the stars are isotropic and
/// the orbit precesses, so they do not enter the statistics).
pub const P9_SET_500: P9Orbit = P9Orbit {
    mass_earth: 5.0,
    a_au: 500.0,
    e: 0.25,
    i_deg: 20.0,
    node_deg: 89.0,
    peri_deg: 142.0,
};

impl P9Orbit {
    /// Jacobi elements at mean anomaly `mean_anomaly` (rad).
    pub fn elements(&self, mean_anomaly: f64) -> OrbitalElements {
        OrbitalElements {
            a: self.a_au,
            e: self.e,
            i: self.i_deg * DEG2RAD,
            omega_big: self.node_deg * DEG2RAD,
            omega: self.peri_deg * DEG2RAD,
            mean_anomaly,
        }
    }
}

/// Barycentre of the Sun and the bodies in `inner`, relative to the Sun,
/// and their summed GM (Sun included).
fn inner_barycentre(inner: &[MassiveBody]) -> (StateVector, f64) {
    let mut gm = GM_SUN;
    let mut pos = Vector3::zeros();
    let mut vel = Vector3::zeros();
    for b in inner {
        gm += b.gm;
        pos += b.gm * b.state.pos;
        vel += b.gm * b.state.vel;
    }
    (StateVector::new(pos / gm, vel / gm), gm)
}

/// Jacobi elements of P9, the last body of `bodies`.
pub fn p9_elements(bodies: &[MassiveBody]) -> OrbitalElements {
    let (inner, p9) = bodies.split_at(bodies.len() - 1);
    let (bary, gm_in) = inner_barycentre(inner);
    let rel = StateVector::new(p9[0].state.pos - bary.pos, p9[0].state.vel - bary.vel);
    cartesian_to_elements(&rel, gm_in + p9[0].gm)
}

/// Heliocentric osculating elements of P9, the last body of `bodies`. These
/// carry the Sun's reflex motion about the planets.
pub fn p9_heliocentric_elements(bodies: &[MassiveBody]) -> OrbitalElements {
    let p9 = &bodies[bodies.len() - 1];
    cartesian_to_elements(&p9.state, GM_SUN + p9.gm)
}

/// Put P9, the last body of `bodies`, on the Jacobi orbit `el`.
pub fn place_p9(bodies: &mut [MassiveBody], el: &OrbitalElements) {
    let n = bodies.len() - 1;
    let (bary, gm_in) = inner_barycentre(&bodies[..n]);
    let rel = el.to_state_vector(gm_in + bodies[n].gm);
    bodies[n].state = StateVector::new(rel.pos + bary.pos, rel.vel + bary.vel);
}

/// The four giant planets (DE440 at J2000, heliocentric ecliptic) and P9 on
/// `orbit` at mean anomaly `mean_anomaly`.
pub fn outer_solar_system(orbit: &P9Orbit, mean_anomaly: f64) -> Vec<MassiveBody> {
    let mut bodies = giant_planets_j2000();
    let mass = orbit.mass_earth * EARTH_MASS_SOLAR;
    bodies.push(MassiveBody {
        name: "Planet Nine".to_string(),
        gm: mass * GM_SUN,
        mass,
        state: StateVector::zero(),
        radius_au: 0.0,
    });
    place_p9(&mut bodies, &orbit.elements(mean_anomaly));
    bodies
}

/// Heliocentric semi-major axis of each giant planet (AU); negative if
/// unbound.
pub fn giant_semimajor_axes(bodies: &[MassiveBody]) -> [f64; N_GIANTS] {
    let mut a = [0.0; N_GIANTS];
    for (k, b) in bodies.iter().take(N_GIANTS).enumerate() {
        let energy = 0.5 * b.state.vel.norm_squared() - (GM_SUN + b.gm) / b.state.pos.norm();
        a[k] = -(GM_SUN + b.gm) / (2.0 * energy);
    }
    a
}

/// Outcome of one stellar passage.
#[derive(Debug, Clone, Copy)]
pub struct WindowResult {
    /// P9's Jacobi elements when the star is at the start distance inbound.
    pub before: OrbitalElements,
    /// The same when it is back at that distance outbound (e ≥ 1 if P9 was
    /// unbound).
    pub after: OrbitalElements,
    /// P9's heliocentric osculating elements at the same two instants.
    pub before_heliocentric: OrbitalElements,
    pub after_heliocentric: OrbitalElements,
    /// Closest star–P9 distance (AU).
    pub d9_min_au: f64,
    /// Number of map steps taken.
    pub n_steps: usize,
}

fn kick_from_star(bodies: &mut [MassiveBody], star_pos: &Vector3<f64>, gm_star: f64, dt: f64) {
    for b in bodies.iter_mut() {
        b.state.vel += dt * perturbation_acceleration(&b.state.pos, star_pos, gm_star);
    }
}

/// Minimum of the parabola through three equally spaced samples of d², with
/// the smallest in the middle.
fn parabola_minimum(d2: [f64; 3]) -> f64 {
    let curv = d2[0] - 2.0 * d2[1] + d2[2];
    if curv <= 0.0 {
        return d2[1];
    }
    let x = 0.5 * (d2[0] - d2[2]) / curv;
    (d2[1] - 0.25 * (d2[0] - d2[2]) * x).max(0.0)
}

/// Integrate the planets and P9 through `enc`, from the star at `d_au` from
/// the Sun inbound until it is at `d_au` outbound, with map step `dt` (days).
pub fn integrate_window(
    bodies: &mut [MassiveBody],
    enc: &Encounter,
    d_au: f64,
    dt: f64,
) -> WindowResult {
    let whm = WhmIntegrator {
        parallel: false,
        extra_forces: Vec::new(),
    };
    let config = SimConfig::standard_4gyr();
    let gm_star = GM_SUN * enc.mass_solar;
    let mu = enc.mu();
    let mut star = enc.incoming_state(d_au);
    let before = p9_elements(bodies);
    let before_heliocentric = p9_heliocentric_elements(bodies);
    let p9 = bodies.len() - 1;
    let dist2 = |bodies: &[MassiveBody], star: &StateVector| {
        (bodies[p9].state.pos - star.pos).norm_squared()
    };

    let mut d2 = [f64::INFINITY, f64::INFINITY, dist2(bodies, &star)];
    let mut d2_min = d2[2];
    let mut n_steps = 0;
    kick_from_star(bodies, &star.pos, gm_star, 0.5 * dt);
    loop {
        whm.step(bodies, &mut [], &mut [], dt, &config);
        star = kepler_drift(&star, dt, mu);
        n_steps += 1;
        d2 = [d2[1], d2[2], dist2(bodies, &star)];
        if d2[1] <= d2[0] && d2[1] <= d2[2] {
            d2_min = d2_min.min(parabola_minimum(d2));
        }
        d2_min = d2_min.min(d2[2]);
        let outbound = star.pos.dot(&star.vel) > 0.0;
        if outbound && star.pos.norm_squared() >= d_au * d_au {
            kick_from_star(bodies, &star.pos, gm_star, 0.5 * dt);
            break;
        }
        kick_from_star(bodies, &star.pos, gm_star, dt);
    }
    WindowResult {
        before,
        after: p9_elements(bodies),
        before_heliocentric,
        after_heliocentric: p9_heliocentric_elements(bodies),
        d9_min_au: d2_min.sqrt(),
        n_steps,
    }
}

/// Step the planets and P9 with no star for `n_steps` map steps of `dt`.
pub fn integrate_quiet(bodies: &mut [MassiveBody], n_steps: usize, dt: f64) {
    let whm = WhmIntegrator {
        parallel: false,
        extra_forces: Vec::new(),
    };
    let config = SimConfig::standard_4gyr();
    for _ in 0..n_steps {
        whm.step(bodies, &mut [], &mut [], dt, &config);
    }
}

/// Rotation from the ecliptic frame to the invariable-plane frame of the
/// giant planets in `bodies` (z along their total angular momentum).
pub fn invariable_frame(bodies: &[MassiveBody]) -> Matrix3<f64> {
    let z = total_angular_momentum(&bodies[..N_GIANTS]).normalize();
    let x = Vector3::z().cross(&z);
    let x = if x.norm() > 1e-12 {
        x.normalize()
    } else {
        Vector3::x()
    };
    let y = z.cross(&x);
    Matrix3::from_rows(&[x.transpose(), y.transpose(), z.transpose()])
}

/// Secular rates (dω/dt, dΩ/dt) in rad/day of an exterior orbit with
/// semi-major axis `a`, eccentricity `e` and inclination `inc` to the
/// planets' plane: the orbit-averaged quadrupole of the four giant planets,
/// each a ring of J₂R² = m a_p² / 2M.
pub fn secular_rates(a: f64, e: f64, inc: f64) -> (f64, f64) {
    let (mut j2, mut gm) = (0.0, GM_SUN);
    for &(mass, a_p) in &GIANT_PLANETS {
        j2 += effective_j2(mass, a_p, 1.0);
        gm += mass * GM_SUN;
    }
    let n = (gm / a.powi(3)).sqrt();
    let k = n * j2 / (a * (1.0 - e * e)).powi(2);
    let cos_i = inc.cos();
    (0.75 * k * (5.0 * cos_i * cos_i - 1.0), -1.5 * k * cos_i)
}

/// Advance the Jacobi elements `el` (ecliptic frame) by `dt_days` of secular
/// precession about the invariable plane `frame` (from [`invariable_frame`]).
/// The mean anomaly is left alone.
pub fn propagate_secular(
    el: &OrbitalElements,
    dt_days: f64,
    frame: &Matrix3<f64>,
) -> OrbitalElements {
    // The elements ↔ state conversion only serves to rotate the orbit; any
    // positive GM gives the same shape and orientation back.
    let s = el.to_state_vector(GM_SUN);
    let mut inv = cartesian_to_elements(&StateVector::new(frame * s.pos, frame * s.vel), GM_SUN);
    let (peri_rate, node_rate) = secular_rates(inv.a, inv.e, inv.i);
    inv.omega += peri_rate * dt_days;
    inv.omega_big += node_rate * dt_days;
    let s = inv.to_state_vector(GM_SUN);
    let back = frame.transpose();
    let mut out = cartesian_to_elements(&StateVector::new(back * s.pos, back * s.vel), GM_SUN);
    out.a = el.a;
    out.e = el.e;
    out.mean_anomaly = el.mean_anomaly;
    out
}
