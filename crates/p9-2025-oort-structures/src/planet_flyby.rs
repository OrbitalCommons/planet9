//! Single stellar flyby of the full Solar System analogue: Sun, the four
//! giant planets, the perturbing star and the test-particle disk (the paper's
//! "Extended 1" / "Compact 1" runs of Sect. 2.1 and the A/B-star runs of
//! Appendix A).
//!
//! Everything massive is integrated as an N-body system in heliocentric
//! coordinates: for body `i` with heliocentric position `r_i`,
//!
//! `r̈_i = −GM_⊙ r_i/|r_i|³ + Σ_{j≠i} GM_j (r_j − r_i)/|r_j − r_i|³ − A_⊙`,
//!
//! with `A_⊙ = Σ_j GM_j r_j/|r_j|³` the Sun's own acceleration (the indirect
//! term). The star is one of the bodies: it starts on the two-body hyperbola
//! of [`Encounter`] (pericentre at 10 kyr) and is then perturbed by, and
//! perturbs, the planets. Test particles feel the Sun, every planet and the
//! star. The paper uses REBOUND's IAS15; we use an adaptive Dormand–Prince
//! 5(4) step with relative tolerance [`RTOL`], the same scheme as the
//! planet-free [`Encounter::run`].
//!
//! Particles are integrated in chunks of [`CHUNK`], each chunk carrying its
//! own copy of the massive bodies, so the result does not depend on the
//! number of threads. A particle that comes within
//! [`COLLISION_RADIUS_AU`] of the Sun or the star, or inside a planet, is
//! removed.

use nalgebra::Vector3;
use rayon::prelude::*;

use p9_core::constants::{GM_SUN, YEAR_DAYS};
use p9_core::integrator::kepler_step::kepler_drift;
use p9_core::types::{MassiveBody, StateVector};

use crate::flyby::{
    worker_pool, Disk, Encounter, FinalOrbit, Outcome, COLLISION_RADIUS_AU, DURATION_YR,
    PERICENTRE_TIME_YR,
};
use crate::planets::barycentre;

/// Relative tolerance of the Dormand–Prince step (per body, on position and
/// velocity).
pub const RTOL: f64 = 1e-10;

/// Test particles per integration chunk.
pub const CHUNK: usize = 8;

/// After pericentre, a particle bound to the star (negative two-body energy
/// about it) on an orbit whose semimajor axis is less than this fraction of
/// the star's distance from the Sun is leaving with the star. It is flagged
/// as captured and no longer integrated; its state at 20 kyr is the star's
/// plus its Kepler orbit about the star. Without this a particle on a tight
/// orbit around the receding star drives the adaptive step to minutes.
pub const CAPTURE_FRACTION: f64 = 0.1;

/// A particle that forces the step below this [days] is in an orbit of under
/// a day around some body, far inside any body's collision radius at the next
/// pericentre; it is removed as collided.
pub const MIN_STEP_DAYS: f64 = 1.0e-3;

/// What the star's initial hyperbola is drawn about.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StarOrigin {
    /// The barycentre of the Sun and planets: the star then reaches the
    /// stated pericentre distance.
    Barycentre,
    /// The Sun. The Sun moves at ~12 m/s around the barycentre (Jupiter),
    /// and the star, 10 kyr before pericentre, has only ~150 m/s
    /// (q = 75 au) to ~300 m/s (q = 300 au) of transverse velocity. Adding
    /// the one to the other changes the star's angular momentum about the
    /// system, and its real pericentre distance, by up to ±15% depending on
    /// where Jupiter is at the start.
    Sun,
}

/// Run `encounter` (star orbit with node along `+x` and argument of
/// pericentre `arg_peri_deg`, about the barycentre of the Sun and planets)
/// on `disk` around a Sun carrying `planets`.
pub fn run_with_planets(
    encounter: &Encounter,
    arg_peri_deg: f64,
    disk: &Disk,
    planets: &[MassiveBody],
) -> Outcome {
    run_with_planets_from(
        encounter,
        arg_peri_deg,
        disk,
        planets,
        StarOrigin::Barycentre,
    )
}

/// [`run_with_planets`] with the star's initial hyperbola drawn about
/// `origin`.
pub fn run_with_planets_from(
    encounter: &Encounter,
    arg_peri_deg: f64,
    disk: &Disk,
    planets: &[MassiveBody],
    origin: StarOrigin,
) -> Outcome {
    let starts = disk.sample();
    let gm_star = encounter.gm_star();
    let (bary, mu) = match origin {
        StarOrigin::Barycentre => {
            let (bary, mu_system) = barycentre(planets);
            (bary, mu_system + gm_star)
        }
        StarOrigin::Sun => (StateVector::zero(), GM_SUN + gm_star),
    };
    let rel0 = kepler_drift(
        &encounter.pericentre_state_with(arg_peri_deg, mu),
        -PERICENTRE_TIME_YR * YEAR_DAYS,
        mu,
    );
    let star0 = StateVector::new(bary.pos + rel0.pos, bary.vel + rel0.vel);
    let results: Vec<Chunk> = worker_pool().install(|| {
        starts
            .par_chunks(CHUNK)
            .map(|chunk| integrate_chunk(planets, &star0, gm_star, chunk))
            .collect()
    });
    Outcome {
        halted_chunks: results.iter().filter(|r| r.halted).count(),
        planets: results.first().map_or(Vec::new(), |r| r.planets.clone()),
        star_closest_au: results.first().map_or(f64::NAN, |r| r.star_closest_au),
        orbits: results.into_iter().flat_map(|r| r.orbits).collect(),
    }
}

/// Result of one integration chunk.
struct Chunk {
    orbits: Vec<FinalOrbit>,
    planets: Vec<MassiveBody>,
    halted: bool,
    /// Smallest Sun–star distance at an accepted step [au].
    star_closest_au: f64,
}

/// Heliocentric accelerations of `nm` massive bodies followed by the test
/// particles, written into the velocity-derivative half of `dy`.
fn derivative(gm: &[f64], frozen: &[bool], y: &[f64], dy: &mut [f64]) {
    let nm = gm.len();
    let n = y.len() / 6;
    let pos = |k: usize| Vector3::new(y[6 * k], y[6 * k + 1], y[6 * k + 2]);
    let mut sun = Vector3::zeros();
    for (j, gmj) in gm.iter().enumerate() {
        let r = pos(j);
        sun += r * (gmj / r.norm().powi(3));
    }
    for k in 0..n {
        let o = 6 * k;
        if k >= nm && frozen[k - nm] {
            dy[o..o + 6].fill(0.0);
            continue;
        }
        let r = pos(k);
        let mut acc = -r * (GM_SUN / r.norm().powi(3)) - sun;
        for (j, gmj) in gm.iter().enumerate() {
            if j != k {
                let d = pos(j) - r;
                acc += d * (gmj / d.norm().powi(3));
            }
        }
        dy[o..o + 3].copy_from_slice(&y[o + 3..o + 6]);
        dy[o + 3] = acc.x;
        dy[o + 4] = acc.y;
        dy[o + 5] = acc.z;
    }
}

/// Dormand–Prince 5(4) coefficients (the system is autonomous, so the stage
/// times are not needed).
const A: [[f64; 6]; 7] = [
    [0.0; 6],
    [0.2, 0.0, 0.0, 0.0, 0.0, 0.0],
    [3.0 / 40.0, 9.0 / 40.0, 0.0, 0.0, 0.0, 0.0],
    [44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0, 0.0, 0.0, 0.0],
    [
        19372.0 / 6561.0,
        -25360.0 / 2187.0,
        64448.0 / 6561.0,
        -212.0 / 729.0,
        0.0,
        0.0,
    ],
    [
        9017.0 / 3168.0,
        -355.0 / 33.0,
        46732.0 / 5247.0,
        49.0 / 176.0,
        -5103.0 / 18656.0,
        0.0,
    ],
    [
        35.0 / 384.0,
        0.0,
        500.0 / 1113.0,
        125.0 / 192.0,
        -2187.0 / 6784.0,
        11.0 / 84.0,
    ],
];
const B5: [f64; 7] = [
    35.0 / 384.0,
    0.0,
    500.0 / 1113.0,
    125.0 / 192.0,
    -2187.0 / 6784.0,
    11.0 / 84.0,
    0.0,
];
const B4: [f64; 7] = [
    5179.0 / 57600.0,
    0.0,
    7571.0 / 16695.0,
    393.0 / 640.0,
    -92097.0 / 339200.0,
    187.0 / 2100.0,
    1.0 / 40.0,
];

/// Scratch space of one chunk's integration.
struct Stepper {
    k: Vec<Vec<f64>>,
    stage: Vec<f64>,
    next: Vec<f64>,
    err: Vec<f64>,
}

impl Stepper {
    fn new(len: usize) -> Self {
        Self {
            k: vec![vec![0.0; len]; 7],
            stage: vec![0.0; len],
            next: vec![0.0; len],
            err: vec![0.0; len],
        }
    }

    /// One trial step of size `h` from `y`; the 5th-order result is left in
    /// `self.next`. Returns the error norm (the largest, over bodies, of the
    /// position and velocity error relative to `RTOL` times that body's
    /// distance and speed) and the index of the body that sets it.
    fn trial(&mut self, gm: &[f64], frozen: &[bool], y: &[f64], h: f64) -> (f64, usize) {
        let len = y.len();
        for (s, row) in A.iter().enumerate() {
            self.stage.copy_from_slice(y);
            for (j, a) in row.iter().enumerate().take(s) {
                let w = h * a;
                if w != 0.0 {
                    for (stage, k) in self.stage.iter_mut().zip(&self.k[j]) {
                        *stage += w * k;
                    }
                }
            }
            derivative(gm, frozen, &self.stage, &mut self.k[s]);
        }
        self.next.copy_from_slice(y);
        self.err.fill(0.0);
        for s in 0..7 {
            for i in 0..len {
                self.next[i] += h * B5[s] * self.k[s][i];
                self.err[i] += h * (B5[s] - B4[s]) * self.k[s][i];
            }
        }
        let nm = gm.len();
        let norm3 = |v: &[f64]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        let mut worst = (0.0, 0);
        for k in 0..len / 6 {
            if k >= nm && frozen[k - nm] {
                continue;
            }
            let o = 6 * k;
            let e_pos = norm3(&self.err[o..o + 3]) / (RTOL * norm3(&y[o..o + 3]));
            let e_vel = norm3(&self.err[o + 3..o + 6]) / (RTOL * norm3(&y[o + 3..o + 6]));
            let e = e_pos.max(e_vel);
            if e > worst.0 || !e.is_finite() {
                worst = (e, k);
            }
        }
        worst
    }
}

/// A particle removed by a collision.
fn removed(a0: f64, state: StateVector) -> FinalOrbit {
    FinalOrbit {
        a0,
        energy: f64::NAN,
        state,
        collided: true,
        captured: false,
    }
}

fn state_at(y: &[f64], k: usize) -> StateVector {
    let o = 6 * k;
    StateVector::new(
        Vector3::new(y[o], y[o + 1], y[o + 2]),
        Vector3::new(y[o + 3], y[o + 4], y[o + 5]),
    )
}

fn integrate_chunk(
    planets: &[MassiveBody],
    star0: &StateVector,
    gm_star: f64,
    starts: &[(f64, f64)],
) -> Chunk {
    let np = planets.len();
    let nm = np + 1;
    let mut gm: Vec<f64> = planets.iter().map(|b| b.gm).collect();
    gm.push(gm_star);
    let mut y = Vec::with_capacity(6 * (nm + starts.len()));
    let mut push = |s: &StateVector| {
        y.extend_from_slice(&[s.pos.x, s.pos.y, s.pos.z, s.vel.x, s.vel.y, s.vel.z]);
    };
    for b in planets {
        push(&b.state);
    }
    push(star0);
    for &(a0, phase) in starts {
        let v = (GM_SUN / a0).sqrt();
        let (s, c) = phase.sin_cos();
        push(&StateVector::new(
            Vector3::new(a0 * c, a0 * s, 0.0),
            Vector3::new(-v * s, v * c, 0.0),
        ));
    }
    let n = starts.len();
    // A frozen particle is no longer integrated; `fate` says why.
    let mut frozen = vec![false; n];
    let mut fate: Vec<Option<FinalOrbit>> = vec![None; n];
    // Star-centred state and time at which a particle was seen captured.
    let mut captured: Vec<Option<(StateVector, f64)>> = vec![None; n];
    let mut stepper = Stepper::new(y.len());
    let t_peri = PERICENTRE_TIME_YR * YEAR_DAYS;
    let t_end = DURATION_YR * YEAR_DAYS;
    let mut t = 0.0;
    let mut h: f64 = 1.0;
    let mut halted = false;
    let mut star_closest_au = f64::INFINITY;
    while t < t_end {
        h = h.min(t_end - t);
        let (err, worst) = stepper.trial(&gm, &frozen, &y, h);
        if err <= 1.0 {
            t += h;
            y.copy_from_slice(&stepper.next);
            let star = state_at(&y, np);
            star_closest_au = star_closest_au.min(star.pos.norm());
            for k in 0..n {
                if frozen[k] {
                    continue;
                }
                let state = state_at(&y, nm + k);
                let r = state.pos;
                let hit_planet = planets
                    .iter()
                    .enumerate()
                    .any(|(j, b)| (r - state_at(&y, j).pos).norm() < b.radius_au);
                let d_star = (r - star.pos).norm();
                if hit_planet || r.norm() < COLLISION_RADIUS_AU || d_star < COLLISION_RADIUS_AU {
                    frozen[k] = true;
                    fate[k] = Some(removed(starts[k].0, state));
                    continue;
                }
                let rel = StateVector::new(r - star.pos, state.vel - star.vel);
                let e_star = 0.5 * rel.vel.norm_squared() - gm_star / d_star;
                let a_star = -gm_star / (2.0 * e_star);
                if t > t_peri && e_star < 0.0 && a_star < CAPTURE_FRACTION * star.pos.norm() {
                    frozen[k] = true;
                    captured[k] = Some((rel, t));
                }
            }
        } else if h < MIN_STEP_DAYS && worst >= nm {
            // Orbit of under a day around some body: about to hit it.
            let k = worst - nm;
            frozen[k] = true;
            fate[k] = Some(removed(starts[k].0, state_at(&y, worst)));
        } else if h < MIN_STEP_DAYS {
            // Two massive bodies are colliding as point masses. Stop here
            // and report the orbits as they are.
            halted = true;
            break;
        }
        let factor = if err > 0.0 { 0.9 * err.powf(-0.2) } else { 5.0 };
        h *= if factor.is_finite() {
            factor.clamp(0.2, 5.0)
        } else {
            0.2
        };
    }

    let star_end = state_at(&y, np);
    let orbits = (0..n)
        .map(|k| {
            fate[k].unwrap_or_else(|| {
                // A captured particle is carried to the end on its Kepler
                // orbit about the star.
                let state = match captured[k] {
                    Some((rel, t_seen)) => {
                        let rel_end = kepler_drift(&rel, t - t_seen, gm_star);
                        StateVector::new(star_end.pos + rel_end.pos, star_end.vel + rel_end.vel)
                    }
                    None => state_at(&y, nm + k),
                };
                FinalOrbit {
                    a0: starts[k].0,
                    energy: 0.5 * state.vel.norm_squared() - GM_SUN / state.pos.norm(),
                    state,
                    collided: false,
                    captured: captured[k].is_some(),
                }
            })
        })
        .collect();
    let planets_end = planets
        .iter()
        .enumerate()
        .map(|(j, b)| MassiveBody {
            state: state_at(&y, j),
            ..b.clone()
        })
        .collect();
    Chunk {
        orbits,
        planets: planets_end,
        halted,
        star_closest_au,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flyby::V_INF_KMS;
    use crate::planets::{compact_planets, planet_orbit, COMPACT_PLANET_A_AU};

    /// Without planets the N-body path is the planet-free model: the same
    /// particles end on the same orbits.
    #[test]
    fn no_planets_matches_the_restricted_three_body_run() {
        let enc = Encounter {
            mass_msun: 1.0,
            q_au: 300.0,
            v_inf_kms: V_INF_KMS,
            inc_deg: 30.0,
        };
        let disk = Disk {
            a_in: 60.0,
            a_out: 150.0,
            n: 16,
            seed: 5,
        };
        let reduced = enc.run(&disk);
        let full = run_with_planets(&enc, 0.0, &disk, &[]);
        for (a, b) in reduced.orbits.iter().zip(&full.orbits) {
            if b.captured {
                assert!(a.unbound() && b.unbound());
                continue;
            }
            assert!(
                (a.energy / b.energy - 1.0).abs() < 1e-5,
                "{} vs {}",
                a.energy,
                b.energy
            );
        }
    }

    /// A distant flyby leaves the compact planets on their orbits.
    #[test]
    fn distant_flyby_keeps_the_planets() {
        let enc = Encounter {
            mass_msun: 1.0,
            q_au: 2000.0,
            v_inf_kms: V_INF_KMS,
            inc_deg: 0.0,
        };
        let disk = Disk {
            a_in: 20.0,
            a_out: 30.0,
            n: 2,
            seed: 1,
        };
        let out = run_with_planets(&enc, 0.0, &disk, &compact_planets(1));
        for (body, a0) in out.planets.iter().zip(COMPACT_PLANET_A_AU) {
            let (a, e) = planet_orbit(body);
            assert!(
                (a / a0 - 1.0).abs() < 0.02 && e < 0.05,
                "{}: {a} {e}",
                body.name
            );
        }
    }
}
