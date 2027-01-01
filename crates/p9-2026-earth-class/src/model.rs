//! Orbit-averaged (secular) model of a scattered disk sculpted for 4.5 Gyr by
//! the giant planets and, optionally, a distant Earth-class planet
//! ("Planet X2").
//!
//! Each test particle keeps its semimajor axis; its angular-momentum vector
//! `h` and eccentricity vector `e` evolve under the Gauss perturbation
//! equations averaged over the particle's orbit:
//!
//! ```text
//!   dh/dt = < r × F >,     de/dt = < F × h + v × (r × F) > / GM_sun,
//! ```
//!
//! with `F` the sum of
//! - the giant planets as an orbit-averaged J2/J4 ring field (Jupiter-Uranus
//!   from `combined_j2_jsu`, Neptune folded in the same way), and
//! - Planet X2 smeared over its own orbit (a 64-node Gauss ring with a small
//!   softening length, which regularises orbit-crossing geometries; the
//!   indirect term averages to zero). Planet X2's own apsidal and nodal
//!   precession under the same J2 field is applied as a rigid rotation of its
//!   ring.
//!
//! Neptune's scattering is represented only as a sink: a particle whose
//! perihelion falls below [`Q_NEPTUNE_SINK_AU`] is removed. There is no
//! semimajor-axis diffusion, no resonance sticking and no close encounter
//! with Planet X2. The final population is classified with the paper's
//! scheme (Section 2.3) over the Table 2 domain (a > 50 au, q > 25 au).

use nalgebra::Vector3;
use p9_core::constants::{A_NEPTUNE_AU, DEG2RAD, GM_SUN, MASS_NEPTUNE_SOLAR, TWO_PI, YEAR_DAYS};
use p9_core::forces::j2_secular::{combined_j2_jsu, effective_j2};
use p9_core::initial_conditions::scattered_disk::{generate_scattered_disk, ScatteredDiskConfig};
use p9_core::integrator::kick::j2_acceleration;
use p9_core::types::{cartesian_to_elements, OrbitalElements, P9Params};
use rand::rngs::StdRng;
use rand::SeedableRng;
use rayon::prelude::*;

/// Age of the Solar System used for the integrations (the paper's 4.5 Gyr).
pub const T_END_YEARS: f64 = 4.5e9;

/// Particles whose perihelion falls below Neptune's orbit are taken to be
/// scattered away by Neptune and are removed.
pub const Q_NEPTUNE_SINK_AU: f64 = 30.0;

/// Quadrature nodes per orbit (particle and Planet X2 rings).
pub const N_QUAD: usize = 64;

/// Planet X2 ring softening as a fraction of its semimajor axis.
pub const SOFTENING_FRAC: f64 = 0.01;

/// Effective J2 and J4 (reference radius 1 au) of the four giant planets
/// averaged into rings.
pub fn giant_planet_j2_j4() -> (f64, f64) {
    let (j2, j4, _) = combined_j2_jsu();
    (
        j2 + effective_j2(MASS_NEPTUNE_SOLAR, A_NEPTUNE_AU, 1.0),
        j4 - 0.375 * MASS_NEPTUNE_SOLAR * A_NEPTUNE_AU.powi(4),
    )
}

/// A Planet X2 configuration from Table 1. ω, Ω and M are not given in the
/// paper and are set to 0.
pub fn planet_x2(mass_earth: f64, a: f64, q: f64, i_deg: f64) -> P9Params {
    P9Params {
        mass_earth,
        a,
        e: 1.0 - q / a,
        i: i_deg * DEG2RAD,
        omega: 0.0,
        omega_big: 0.0,
        mean_anomaly: 0.0,
    }
}

/// Run configuration.
#[derive(Debug, Clone)]
pub struct RunConfig {
    /// Outer planet, or `None` for the control model.
    pub perturber: Option<P9Params>,
    pub n_particles: usize,
    /// Integration length in years.
    pub t_years: f64,
    pub seed: u64,
}

/// Initial scattered disk (our assumption; the paper scatters a 25-30 au
/// planetesimal disk with a migrating Neptune instead): a uniform in
/// 50-600 au, q uniform in 30-40 au (the scattered class of Section 2.3
/// beyond Neptune), inclinations half-normal with σ = 15°, angles uniform.
pub fn initial_disk(n: usize, seed: u64) -> Vec<OrbitalElements> {
    let cfg = ScatteredDiskConfig {
        a_min: 50.0,
        a_max: 600.0,
        q_min: 30.0,
        q_max: 40.0,
        sigma_i: 15.0 * DEG2RAD,
        n_particles: n,
    };
    generate_scattered_disk(&cfg, &mut StdRng::seed_from_u64(seed))
        .iter()
        .map(|s| cartesian_to_elements(s, GM_SUN))
        .collect()
}

/// Unit vectors (P, Q) of an orbit: P to perihelion, Q 90° ahead in the
/// orbit plane.
fn pq_from_angles(i: f64, omega: f64, omega_big: f64) -> (Vector3<f64>, Vector3<f64>) {
    let (so, co) = omega.sin_cos();
    let (sn, cn) = omega_big.sin_cos();
    let (si, ci) = i.sin_cos();
    let p = Vector3::new(co * cn - so * sn * ci, co * sn + so * cn * ci, so * si);
    let q = Vector3::new(-so * cn - co * sn * ci, -so * sn + co * cn * ci, co * si);
    (p, q)
}

/// Planet X2 smeared into a ring of `N_QUAD` mass points (positions and
/// weights summing to 1, equal steps in eccentric anomaly with the
/// dM = (1 − e cos E) dE Jacobian).
struct Ring {
    gm: f64,
    a: f64,
    e: f64,
    i: f64,
    omega0: f64,
    omega_big0: f64,
    /// Secular rates of ω and Ω under the giant-planet J2 (rad/day).
    domega: f64,
    domega_big: f64,
    softening2: f64,
}

impl Ring {
    fn new(p: &P9Params, j2: f64) -> Self {
        let n = (GM_SUN / p.a.powi(3)).sqrt();
        let f = n * j2 / (p.a * p.a * (1.0 - p.e * p.e).powi(2));
        Self {
            gm: p.gm(),
            a: p.a,
            e: p.e,
            i: p.i,
            omega0: p.omega,
            omega_big0: p.omega_big,
            domega: 0.75 * f * (5.0 * p.i.cos().powi(2) - 1.0),
            domega_big: -1.5 * f * p.i.cos(),
            softening2: (SOFTENING_FRAC * p.a).powi(2),
        }
    }

    fn nodes(&self, t: f64) -> Vec<(Vector3<f64>, f64)> {
        let (pv, qv) = pq_from_angles(
            self.i,
            self.omega0 + self.domega * t,
            self.omega_big0 + self.domega_big * t,
        );
        let b = self.a * (1.0 - self.e * self.e).sqrt();
        (0..N_QUAD)
            .map(|k| {
                let ea = (k as f64 + 0.5) * TWO_PI / N_QUAD as f64;
                let (s, c) = ea.sin_cos();
                let pos = self.a * (c - self.e) * pv + b * s * qv;
                (pos, (1.0 - self.e * c) / N_QUAD as f64)
            })
            .collect()
    }
}

/// Secular state of one particle: semimajor axis, specific angular momentum
/// vector and (dimensionless) eccentricity vector.
#[derive(Debug, Clone, Copy)]
pub struct SecularState {
    pub a: f64,
    pub h: Vector3<f64>,
    pub e: Vector3<f64>,
}

impl SecularState {
    pub fn from_elements(el: &OrbitalElements) -> Self {
        let (p, q) = pq_from_angles(el.i, el.omega, el.omega_big);
        let hmag = (GM_SUN * el.a * (1.0 - el.e * el.e)).sqrt();
        Self {
            a: el.a,
            h: hmag * p.cross(&q),
            e: el.e * p,
        }
    }

    pub fn ecc(&self) -> f64 {
        self.e.norm()
    }

    pub fn perihelion(&self) -> f64 {
        self.a * (1.0 - self.ecc())
    }

    pub fn inclination_deg(&self) -> f64 {
        (self.h.z / self.h.norm()).clamp(-1.0, 1.0).acos() / DEG2RAD
    }

    /// Unit vectors (P, Q, ĥ) of the orbit.
    fn frame(&self) -> (Vector3<f64>, Vector3<f64>, Vector3<f64>) {
        let hhat = self.h.normalize();
        let e = self.ecc();
        let p = if e > 1e-12 {
            // Project out any drift of e off the orbit plane.
            (self.e - self.e.dot(&hhat) * hhat).normalize()
        } else {
            let trial = if hhat.x.abs() < 0.9 {
                Vector3::x()
            } else {
                Vector3::y()
            };
            hhat.cross(&trial).normalize()
        };
        (p, hhat.cross(&p), hhat)
    }

    fn add(&self, dh: &Vector3<f64>, de: &Vector3<f64>, s: f64) -> Self {
        Self {
            a: self.a,
            h: self.h + s * dh,
            e: self.e + s * de,
        }
    }
}

/// The secular force model: giant-planet rings plus an optional Planet X2.
pub struct ForceModel {
    j2: f64,
    j4: f64,
    ring: Option<Ring>,
    /// Step-size divisor (1 = default; 2 halves every step, for
    /// convergence checks).
    pub refine: f64,
}

impl ForceModel {
    pub fn new(perturber: Option<&P9Params>) -> Self {
        let (j2, j4) = giant_planet_j2_j4();
        Self {
            j2,
            j4,
            ring: perturber.map(|p| Ring::new(p, j2)),
            refine: 1.0,
        }
    }

    /// Orbit-averaged (dh/dt, de/dt) at time `t` (days).
    pub fn derivatives(&self, s: &SecularState, t: f64) -> (Vector3<f64>, Vector3<f64>) {
        let e = s.ecc().min(0.999_999);
        let (p, q, _) = s.frame();
        let b = s.a * (1.0 - e * e).sqrt();
        let vscale = (GM_SUN / s.a).sqrt();
        let nodes = self.ring.as_ref().map(|r| r.nodes(t));
        let mut dh = Vector3::zeros();
        let mut de = Vector3::zeros();
        for k in 0..N_QUAD {
            let ea = (k as f64 + 0.5) * TWO_PI / N_QUAD as f64;
            let (sn, cs) = ea.sin_cos();
            let w = (1.0 - e * cs) / N_QUAD as f64;
            let r = s.a * (cs - e) * p + b * sn * q;
            let v = vscale / (1.0 - e * cs) * (-sn * p + (1.0 - e * e).sqrt() * cs * q);
            let mut f = j2_acceleration(&r, GM_SUN, 1.0, self.j2, Some(self.j4));
            if let (Some(ring), Some(nodes)) = (&self.ring, &nodes) {
                for (rp, wp) in nodes {
                    let d = r - rp;
                    let d2 = d.norm_squared() + ring.softening2;
                    f -= (ring.gm * wp / (d2 * d2.sqrt())) * d;
                }
            }
            let h = r.cross(&v);
            let torque = r.cross(&f);
            dh += w * torque;
            de += w * (f.cross(&h) + v.cross(&torque)) / GM_SUN;
        }
        (dh, de)
    }

    /// Apsidal precession period (days) of a particle under the giant-planet
    /// J2 alone, used to set the step size.
    fn j2_precession_period(&self, s: &SecularState) -> f64 {
        let e = s.ecc().min(0.99);
        let n = (GM_SUN / s.a.powi(3)).sqrt();
        let rate = 1.5 * n * self.j2 / (s.a * s.a * (1.0 - e * e).powi(2));
        TWO_PI / rate
    }

    /// Rough secular timescale (days) set by Planet X2 on a particle, used
    /// only to bound the step: (M_sun / m_p) × P_particle × max(1, (q_p/a)³)
    /// / 20. Individual strongly perturbed trajectories are chaotic and do
    /// not converge with step size; the population statistics do (checked
    /// at 200 particles with half the step while building this crate).
    fn px2_timescale(&self, s: &SecularState) -> f64 {
        match &self.ring {
            None => f64::INFINITY,
            Some(r) => {
                let period = TWO_PI * (s.a.powi(3) / GM_SUN).sqrt();
                let ratio = (r.a * (1.0 - r.e) / s.a).powi(3).max(1.0);
                period * (GM_SUN / r.gm) * ratio / 20.0
            }
        }
    }

    /// Integrate one particle with fixed-step RK4 to `t_end` (days). Returns
    /// the final state, or `None` if Neptune removed it.
    pub fn evolve(&self, s0: SecularState, t_end: f64) -> Option<SecularState> {
        let step_cap = 2.0e6 * YEAR_DAYS;
        let dt0 = (self.j2_precession_period(&s0) / 100.0)
            .min(self.px2_timescale(&s0) / 50.0)
            .min(step_cap)
            / self.refine;
        let n_steps = (t_end / dt0).ceil().max(1.0) as usize;
        let dt = t_end / n_steps as f64;
        let mut s = s0;
        let mut t = 0.0;
        for _ in 0..n_steps {
            let (h1, e1) = self.derivatives(&s, t);
            let (h2, e2) = self.derivatives(&s.add(&h1, &e1, 0.5 * dt), t + 0.5 * dt);
            let (h3, e3) = self.derivatives(&s.add(&h2, &e2, 0.5 * dt), t + 0.5 * dt);
            let (h4, e4) = self.derivatives(&s.add(&h3, &e3, dt), t + dt);
            let dh = (h1 + 2.0 * h2 + 2.0 * h3 + h4) / 6.0;
            let de = (e1 + 2.0 * e2 + 2.0 * e3 + e4) / 6.0;
            s = s.add(&dh, &de, dt);
            t += dt;
            if s.ecc() >= 1.0 || s.perihelion() < Q_NEPTUNE_SINK_AU {
                return None;
            }
        }
        Some(s)
    }
}

/// Evolve the initial disk for `cfg.t_years` and return the survivors.
pub fn run(cfg: &RunConfig) -> Vec<SecularState> {
    let model = ForceModel::new(cfg.perturber.as_ref());
    let t_end = cfg.t_years * YEAR_DAYS;
    initial_disk(cfg.n_particles, cfg.seed)
        .par_iter()
        .filter_map(|el| model.evolve(SecularState::from_elements(el), t_end))
        .collect()
}

/// Table 2 statistics of a final population (a > 50 au, q > 25 au).
#[derive(Debug, Clone, Copy)]
pub struct DistantStats {
    /// Objects in the Table 2 domain.
    pub n: usize,
    /// Stable resonant objects (class 1), outside the scattered and
    /// detached counts.
    pub n_resonant: usize,
    pub n_scattered: usize,
    pub n_detached: usize,
    /// r_sca/det: scattered (25 < q < 40 au) over detached (q > 40 au).
    pub r_sca_det: f64,
    /// F_hi: fraction with i > 45°.
    pub f_hi: f64,
    /// F_ext: fraction on extreme orbits (Section 2.3, class 7).
    pub f_ext: f64,
    /// Number of Sednoids (a = 200-1500 au, q > 60 au).
    pub n_sednoids: usize,
    /// F_Si30: fraction of Sednoids with i < 30° (NaN when there are none).
    pub f_s_i30: f64,
    /// A_i25: median semimajor axis (au) of detached objects with i < 25°
    /// (NaN when there are none).
    pub a_i25: f64,
    /// Number of detached objects with i < 25° (the A_i25 sample).
    pub n_i25: usize,
    /// Approximate 95% confidence interval of A_i25 from order statistics
    /// (ranks n/2 ∓ √n of the sorted sample; NaN when n_i25 < 4).
    pub a_i25_ci: (f64, f64),
}

impl DistantStats {
    /// Binomial standard error of a fraction `p` measured on `n` objects,
    /// evaluated at the reference fraction `p` (so a zero count still has a
    /// non-zero width).
    pub fn binomial_sigma(p: f64, n: usize) -> f64 {
        (p * (1.0 - p) / n as f64).sqrt()
    }

    /// Poisson standard error of ln(r_sca/det): √(1/N_sca + 1/N_det).
    pub fn ln_r_sigma(&self) -> f64 {
        (1.0 / self.n_scattered as f64 + 1.0 / self.n_detached as f64).sqrt()
    }
}

/// Extreme-orbit test of Section 2.3 (class 7): q > 60 au, i > 60°,
/// q > 50 au with i < 20°, or i > 50° with q < 40 au.
pub fn is_extreme(q: f64, i_deg: f64) -> bool {
    q > 60.0 || i_deg > 60.0 || (q > 50.0 && i_deg < 20.0) || (i_deg > 50.0 && q < 40.0)
}

/// Classify (a, q, i°) triples with the paper's scheme over the Table 2
/// domain. Objects flagged in `resonant` (stable resonant, class 1) are
/// counted in the domain and in F_hi, F_ext and the Sednoids, but are
/// neither scattered nor detached (classes 3 and 4), so they enter neither
/// r_sca/det nor A_i25. The secular model has no resonances and passes all
/// `false`.
pub fn distant_stats(orbits: &[(f64, f64, f64)], resonant: &[bool]) -> DistantStats {
    assert_eq!(orbits.len(), resonant.len());
    let (mut n, mut sca, mut det, mut hi, mut ext, mut sed, mut sed_lo) = (0, 0, 0, 0, 0, 0, 0);
    let mut n_res = 0;
    let mut a_low_i_detached = Vec::new();
    for (&(a, q, i_deg), &res) in orbits.iter().zip(resonant) {
        if a <= 50.0 || q <= 25.0 {
            continue;
        }
        n += 1;
        if res {
            n_res += 1;
        } else if q < 40.0 {
            sca += 1;
        } else {
            det += 1;
            if i_deg < 25.0 {
                a_low_i_detached.push(a);
            }
        }
        if i_deg > 45.0 {
            hi += 1;
        }
        if is_extreme(q, i_deg) {
            ext += 1;
        }
        if (200.0..=1500.0).contains(&a) && q > 60.0 {
            sed += 1;
            if i_deg < 30.0 {
                sed_lo += 1;
            }
        }
    }
    // Sorts the sample in place, which `median_ci` below relies on.
    let a_i25 = median(&mut a_low_i_detached);
    let frac = |k: usize| {
        if n > 0 {
            k as f64 / n as f64
        } else {
            f64::NAN
        }
    };
    DistantStats {
        n,
        n_resonant: n_res,
        n_scattered: sca,
        n_detached: det,
        r_sca_det: if det > 0 {
            sca as f64 / det as f64
        } else {
            f64::INFINITY
        },
        f_hi: frac(hi),
        f_ext: frac(ext),
        n_sednoids: sed,
        f_s_i30: if sed > 0 {
            sed_lo as f64 / sed as f64
        } else {
            f64::NAN
        },
        a_i25,
        n_i25: a_low_i_detached.len(),
        a_i25_ci: median_ci(&a_low_i_detached),
    }
}

/// Distribution-free ~95% interval for the median of a sorted sample: the
/// order statistics at ranks n/2 ∓ √n (normal approximation to the
/// binomial rank distribution, 2σ = √n).
fn median_ci(sorted: &[f64]) -> (f64, f64) {
    let n = sorted.len();
    if n < 4 {
        return (f64::NAN, f64::NAN);
    }
    let half = 0.5 * n as f64;
    let w = (n as f64).sqrt();
    let lo = ((half - w).floor().max(0.0)) as usize;
    let hi = ((half + w).ceil() as usize).min(n - 1);
    (sorted[lo], sorted[hi])
}

fn median(xs: &mut [f64]) -> f64 {
    if xs.is_empty() {
        return f64::NAN;
    }
    xs.sort_by(f64::total_cmp);
    let m = xs.len() / 2;
    if xs.len() % 2 == 1 {
        xs[m]
    } else {
        0.5 * (xs[m - 1] + xs[m])
    }
}

/// Statistics of a run's survivors.
pub fn survivor_stats(states: &[SecularState]) -> DistantStats {
    let orbits: Vec<_> = states
        .iter()
        .map(|s| (s.a, s.perihelion(), s.inclination_deg()))
        .collect();
    distant_stats(&orbits, &vec![false; orbits.len()])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The averaged giant-planet field is axisymmetric, so h_z is conserved
    /// exactly. Its J2 part also conserves e and i; the J4 part adds a small
    /// ω-dependent (cos 2ω) term, so e and i oscillate slightly. With J4
    /// switched off the same integration keeps e to 2e-6 (checked while
    /// building this crate); with it, e moves by ~2e-3 (0.4 au in q), far
    /// below the 10 au width of the classification bins.
    #[test]
    fn control_conserves_hz_and_nearly_e_and_i() {
        let el = OrbitalElements {
            a: 120.0,
            e: 0.7,
            i: 20.0 * DEG2RAD,
            omega: 1.0,
            omega_big: 2.0,
            mean_anomaly: 0.0,
        };
        let s0 = SecularState::from_elements(&el);
        let s = ForceModel::new(None)
            .evolve(s0, T_END_YEARS * YEAR_DAYS)
            .unwrap();
        assert!(((s.h.z - s0.h.z) / s0.h.z).abs() < 1e-9);
        assert!((s.ecc() - 0.7).abs() < 5e-3, "e = {}", s.ecc());
        assert!(
            (s.inclination_deg() - 20.0).abs() < 1.0,
            "i = {}",
            s.inclination_deg()
        );
    }

    #[test]
    fn extreme_classes() {
        assert!(is_extreme(76.0, 12.0)); // Sedna-like
        assert!(is_extreme(35.0, 55.0));
        assert!(!is_extreme(45.0, 25.0));
        assert!(!is_extreme(35.0, 45.0));
    }
}
