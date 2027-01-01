//! Single parabolic-to-hyperbolic stellar flyby through a cold test-particle
//! disk around the Sun (the paper's "Extended 1" / "Compact 1" experiments,
//! Sect. 2.1, and the A/B-star runs of Appendix A).
//!
//! The Sun sits at the origin of a heliocentric frame. The perturbing star
//! follows the exact two-body hyperbola of the Sun–star pair (relative
//! `μ = GM_⊙ + GM_⋆`), evaluated with `p9_core`'s universal-variable
//! [`kepler_drift`] from its pericentre state. Each massless particle feels
//! the Sun, the star's direct pull and the indirect term from the Sun's
//! acceleration towards the star, and is integrated with an adaptive
//! Dormand–Prince 5(4) step. Giant planets are not included here; the run
//! with them is [`crate::planet_flyby::run_with_planets`], which shares this
//! module's [`Disk`], [`Encounter`] and [`Outcome`].
//!
//! Geometry: the disk lies in the `xy` plane and rotates prograde about `+z`.
//! The star's orbit has inclination `i` to the disk, node along `+x` and
//! argument of pericentre 0 (pericentre on the line of nodes, in the disk
//! plane), i.e. the default `Ω = ω = 0` of a REBOUND `sim.add(inc=i)`.
//! Pericentre passage is at `t = 10 000 yr`, the run ends at `20 000 yr`
//! (Sect. 2.1), and "unbound" means positive heliocentric two-body energy at
//! the end, the definition of Sect. 4.

use std::sync::OnceLock;

use nalgebra::Vector3;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;

use p9_core::constants::{DEG2RAD, GM_SUN, KMS_TO_AUDAY, YEAR_DAYS};
use p9_core::integrator::kepler_step::kepler_drift;
use p9_core::types::{cartesian_to_elements, MassiveBody, OrbitalElements, StateVector};

/// Total integration time of each single-encounter run (Sect. 2.1) [yr].
pub const DURATION_YR: f64 = 20_000.0;
/// Time of closest approach (Sect. 2.1) [yr].
pub const PERICENTRE_TIME_YR: f64 = 10_000.0;
/// Relative velocity at infinity, "approximately 1 km/s" (Sect. 2.1).
pub const V_INF_KMS: f64 = 1.0;

/// Relative tolerance of the Dormand–Prince step.
const RTOL: f64 = 1e-10;

/// Collision radius around the Sun and the star [au] (~2 R_⊙). A particle
/// passing inside it is removed (counted neither bound nor unbound); without
/// this a near-radial plunge onto a point mass stalls the adaptive step.
pub const COLLISION_RADIUS_AU: f64 = 0.01;

/// One stellar encounter.
#[derive(Debug, Clone, Copy)]
pub struct Encounter {
    /// Perturber mass [M_⊙].
    pub mass_msun: f64,
    /// Pericentre distance `q⋆` [au].
    pub q_au: f64,
    /// Relative speed at infinity [km/s].
    pub v_inf_kms: f64,
    /// Inclination of the stellar orbit to the disk plane [deg].
    pub inc_deg: f64,
}

/// A flat, cold disk of test particles, uniform in semimajor axis.
#[derive(Debug, Clone, Copy)]
pub struct Disk {
    /// Inner edge [au].
    pub a_in: f64,
    /// Outer edge [au].
    pub a_out: f64,
    /// Number of test particles.
    pub n: usize,
    /// RNG seed for semimajor axes and orbital phases.
    pub seed: u64,
}

impl Disk {
    /// `(semimajor axis [au], orbital phase [rad])` of every particle. The
    /// planet-free and the with-planets runs draw the same particles.
    pub fn sample(&self) -> Vec<(f64, f64)> {
        let mut rng = StdRng::seed_from_u64(self.seed);
        (0..self.n)
            .map(|_| {
                (
                    rng.gen_range(self.a_in..self.a_out),
                    rng.gen_range(0.0..std::f64::consts::TAU),
                )
            })
            .collect()
    }
}

/// Worker threads used by every parallel run of this crate (the machine the
/// tests run on is shared).
pub const MAX_THREADS: usize = 6;

/// The crate's rayon pool of [`MAX_THREADS`] threads, shared by every run in
/// the process so that tests running side by side stay within the cap.
pub fn worker_pool() -> &'static rayon::ThreadPool {
    static POOL: OnceLock<rayon::ThreadPool> = OnceLock::new();
    POOL.get_or_init(|| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(MAX_THREADS)
            .build()
            .expect("thread pool")
    })
}

/// End state of one particle, heliocentric.
#[derive(Debug, Clone, Copy)]
pub struct FinalOrbit {
    /// Initial semimajor axis [au].
    pub a0: f64,
    /// Two-body specific energy with respect to the Sun [au² day⁻²].
    pub energy: f64,
    /// Heliocentric state at the end of the run (au, au/day).
    pub state: StateVector,
    /// Removed by passing within [`COLLISION_RADIUS_AU`] of the Sun or star.
    pub collided: bool,
    /// Left in orbit around the perturbing star (only set by
    /// [`crate::planet_flyby::run_with_planets`], which stops integrating
    /// such a particle and carries it to the end on its Kepler orbit about
    /// the star).
    pub captured: bool,
}

impl FinalOrbit {
    /// Positive heliocentric energy: an interstellar object.
    pub fn unbound(&self) -> bool {
        !self.collided && self.energy > 0.0
    }

    /// Survived with negative heliocentric energy.
    pub fn bound(&self) -> bool {
        !self.collided && self.energy <= 0.0
    }

    /// Final semimajor axis [au] (negative if unbound).
    pub fn a(&self) -> f64 {
        -GM_SUN / (2.0 * self.energy)
    }

    /// Heliocentric osculating elements at the end of the run.
    pub fn elements(&self) -> OrbitalElements {
        cartesian_to_elements(&self.state, GM_SUN)
    }

    /// Hyperbolic excess speed `v∞ = √(2E)` [km/s]; 0 if bound.
    pub fn v_inf_kms(&self) -> f64 {
        if self.unbound() {
            (2.0 * self.energy).sqrt() / KMS_TO_AUDAY
        } else {
            0.0
        }
    }
}

/// Outcome of one encounter.
#[derive(Debug, Clone)]
pub struct Outcome {
    pub orbits: Vec<FinalOrbit>,
    /// The planets at the end of the run (empty for the planet-free
    /// [`Encounter::run`]).
    pub planets: Vec<MassiveBody>,
    /// Integration chunks of [`crate::planet_flyby::run_with_planets`] that
    /// stopped before 20 kyr because two massive bodies collided as point
    /// masses (their particles are reported as they were at that moment).
    pub halted_chunks: usize,
    /// Smallest Sun–star distance reached at an integration step of
    /// [`crate::planet_flyby::run_with_planets`] [au] (within a few
    /// thousandths of an au of the true pericentre); the nominal `q⋆` for
    /// [`Encounter::run`].
    pub star_closest_au: f64,
}

impl Outcome {
    /// Fraction of particles with positive heliocentric energy (`f_ej`).
    pub fn unbound_fraction(&self) -> f64 {
        let n = self.orbits.iter().filter(|o| o.unbound()).count();
        n as f64 / self.orbits.len() as f64
    }

    /// Fraction of particles bound with `lo < a < hi` [au].
    pub fn bound_fraction_in(&self, lo: f64, hi: f64) -> f64 {
        let n = self
            .orbits
            .iter()
            .filter(|o| o.bound() && o.a() > lo && o.a() < hi)
            .count();
        n as f64 / self.orbits.len() as f64
    }

    /// Fraction of particles that end in orbit around the perturbing star
    /// (a subset of the unbound ones).
    pub fn captured_fraction(&self) -> f64 {
        let n = self.orbits.iter().filter(|o| o.captured).count();
        n as f64 / self.orbits.len() as f64
    }

    /// Fraction of particles removed by a collision.
    pub fn collided_fraction(&self) -> f64 {
        let n = self.orbits.iter().filter(|o| o.collided).count();
        n as f64 / self.orbits.len() as f64
    }

    /// The three families of Sect. 3.2.1 by Tisserand parameter with respect
    /// to a planet at `a_planet_au`,
    /// `T = a_p/a + 2 √((a/a_p)(1 − e²)) cos i`: fractions of the bound
    /// particles with `T < 2.5` ("scattered population"), `2.5 ≤ T < 3`
    /// ("scattered tail") and `T ≥ 3` ("lower tail"). (The paper's three
    /// fractions sum to 100%, so they are taken to be of the bound ones.)
    pub fn tisserand_families(&self, a_planet_au: f64) -> [f64; 3] {
        let mut counts = [0usize; 3];
        for o in self.orbits.iter().filter(|o| o.bound()) {
            let el = o.elements();
            let t = a_planet_au / el.a
                + 2.0 * (el.a / a_planet_au * (1.0 - el.e * el.e)).sqrt() * el.i.cos();
            counts[if t < 2.5 {
                0
            } else if t < 3.0 {
                1
            } else {
                2
            }] += 1;
        }
        let bound = counts.iter().sum::<usize>().max(1);
        counts.map(|c| c as f64 / bound as f64)
    }

    /// Median `v∞` of the unbound particles [km/s], `None` if there are none.
    pub fn median_v_inf_kms(&self) -> Option<f64> {
        let mut v: Vec<f64> = self
            .orbits
            .iter()
            .filter(|o| o.unbound())
            .map(FinalOrbit::v_inf_kms)
            .collect();
        if v.is_empty() {
            return None;
        }
        v.sort_by(f64::total_cmp);
        Some(v[v.len() / 2])
    }
}

impl Encounter {
    pub(crate) fn gm_star(&self) -> f64 {
        self.mass_msun * GM_SUN
    }

    /// State of the star at its pericentre relative to the body (or
    /// barycentre) it orbits, for a two-body orbit of gravitational parameter
    /// `mu` with node along `+x` and argument of pericentre `arg_peri_deg`.
    pub fn pericentre_state_with(&self, arg_peri_deg: f64, mu: f64) -> StateVector {
        let v_inf = self.v_inf_kms * KMS_TO_AUDAY;
        let v_peri = (v_inf * v_inf + 2.0 * mu / self.q_au).sqrt();
        let (si, ci) = (self.inc_deg * DEG2RAD).sin_cos();
        let (sw, cw) = (arg_peri_deg * DEG2RAD).sin_cos();
        StateVector::new(
            Vector3::new(cw, sw * ci, sw * si) * self.q_au,
            Vector3::new(-sw, cw * ci, cw * si) * v_peri,
        )
    }

    /// Heliocentric state of the star at its pericentre (`ω = 0`).
    fn pericentre_state(&self) -> StateVector {
        self.pericentre_state_with(0.0, GM_SUN + self.gm_star())
    }

    /// Run the encounter on every particle of `disk` (parallel over
    /// particles), without planets and with the star on its exact two-body
    /// hyperbola. This is the reduced model the crate started with; the
    /// paper's set-up, with the giant planets, is
    /// [`crate::planet_flyby::run_with_planets`].
    pub fn run(&self, disk: &Disk) -> Outcome {
        let starts = disk.sample();
        let peri = self.pericentre_state();
        let orbits = worker_pool().install(|| {
            starts
                .par_iter()
                .map(|&(a0, phase)| self.integrate_particle(&peri, a0, phase))
                .collect()
        });
        Outcome {
            orbits,
            planets: Vec::new(),
            halted_chunks: 0,
            star_closest_au: self.q_au,
        }
    }

    fn integrate_particle(&self, peri: &StateVector, a0: f64, phase: f64) -> FinalOrbit {
        let mu = GM_SUN + self.gm_star();
        let gm_star = self.gm_star();
        let t_peri = PERICENTRE_TIME_YR * YEAR_DAYS;
        let t_end = DURATION_YR * YEAR_DAYS;
        let star_at = |t: f64| kepler_drift(peri, t - t_peri, mu).pos;
        let accel = |t: f64, r: &Vector3<f64>| -> Vector3<f64> {
            let star = star_at(t);
            let d = r - star;
            let rn = r.norm();
            let dn = d.norm();
            let sn = star.norm();
            -GM_SUN * r / (rn * rn * rn) - gm_star * (d / (dn * dn * dn) + star / (sn * sn * sn))
        };

        let v_circ = (GM_SUN / a0).sqrt();
        let mut y = [
            a0 * phase.cos(),
            a0 * phase.sin(),
            0.0,
            -v_circ * phase.sin(),
            v_circ * phase.cos(),
            0.0,
        ];
        let deriv = |t: f64, y: &[f64; 6]| -> [f64; 6] {
            let a = accel(t, &Vector3::new(y[0], y[1], y[2]));
            [y[3], y[4], y[5], a.x, a.y, a.z]
        };

        let mut t = 0.0;
        let mut h = 2.0 * std::f64::consts::PI * (a0.powi(3) / GM_SUN).sqrt() / 200.0;
        while t < t_end {
            h = h.min(t_end - t);
            let (y_new, err) = dopri5_step(&deriv, t, &y, h);
            if err <= 1.0 {
                t += h;
                y = y_new;
                let r = Vector3::new(y[0], y[1], y[2]);
                if r.norm() < COLLISION_RADIUS_AU || (r - star_at(t)).norm() < COLLISION_RADIUS_AU {
                    return FinalOrbit {
                        a0,
                        energy: f64::NAN,
                        state: StateVector::new(r, Vector3::new(y[3], y[4], y[5])),
                        collided: true,
                        captured: false,
                    };
                }
            }
            let factor = if err > 0.0 { 0.9 * err.powf(-0.2) } else { 5.0 };
            h *= factor.clamp(0.2, 5.0);
        }

        let state = StateVector::new(
            Vector3::new(y[0], y[1], y[2]),
            Vector3::new(y[3], y[4], y[5]),
        );
        FinalOrbit {
            a0,
            energy: 0.5 * state.vel.norm_squared() - GM_SUN / state.pos.norm(),
            state,
            collided: false,
            captured: false,
        }
    }
}

/// One Dormand–Prince 5(4) step. Returns the 5th-order solution and the
/// error norm scaled by `RTOL` times the position and velocity magnitudes.
fn dopri5_step<F: Fn(f64, &[f64; 6]) -> [f64; 6]>(
    f: &F,
    t: f64,
    y: &[f64; 6],
    h: f64,
) -> ([f64; 6], f64) {
    const C: [f64; 7] = [0.0, 0.2, 0.3, 0.8, 8.0 / 9.0, 1.0, 1.0];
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

    let mut k = [[0.0; 6]; 7];
    for s in 0..7 {
        let mut ys = *y;
        for (j, kj) in k.iter().enumerate().take(s) {
            for (yi, kji) in ys.iter_mut().zip(kj) {
                *yi += h * A[s][j] * kji;
            }
        }
        k[s] = f(t + C[s] * h, &ys);
    }
    let mut y5 = *y;
    let mut e = [0.0; 6];
    for s in 0..7 {
        for i in 0..6 {
            y5[i] += h * B5[s] * k[s][i];
            e[i] += h * (B5[s] - B4[s]) * k[s][i];
        }
    }
    let r_scale = (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).sqrt();
    let v_scale = (y[3] * y[3] + y[4] * y[4] + y[5] * y[5]).sqrt();
    let e_pos = (e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sqrt() / (RTOL * r_scale);
    let e_vel = (e[3] * e[3] + e[4] * e[4] + e[5] * e[5]).sqrt() / (RTOL * v_scale);
    (y5, e_pos.max(e_vel))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A star far beyond the disk leaves circular orbits bound with their
    /// semimajor axes intact: checks the integrator and the energy bookkeeping.
    #[test]
    fn distant_flyby_leaves_disk_intact() {
        let enc = Encounter {
            mass_msun: 1.0,
            q_au: 20_000.0,
            v_inf_kms: V_INF_KMS,
            inc_deg: 0.0,
        };
        let disk = Disk {
            a_in: 40.0,
            a_out: 50.0,
            n: 4,
            seed: 1,
        };
        let out = enc.run(&disk);
        for o in &out.orbits {
            assert!(o.bound());
            assert!((o.a() / o.a0 - 1.0).abs() < 1e-3, "{} -> {}", o.a0, o.a());
        }
    }
}
