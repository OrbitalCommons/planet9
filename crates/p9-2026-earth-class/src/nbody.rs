//! Direct N-body model: the giant planets, Planet X2 and a primordial
//! scattered disk of test particles integrated for 4.5 Gyr with the
//! Chambers (1999) hybrid integrator of `p9-core` (Wisdom-Holman away from
//! the planets, Bulirsch-Stoer inside 3 Hill radii), the same scheme as the
//! paper's MERCURY runs (Section 2.3).
//!
//! Neptune and Planet X2 are always massive bodies, so scattering by
//! Neptune and close encounters with Planet X2 are integrated, not averaged.
//! Jupiter, Saturn and Uranus are either massive bodies too
//! ([`Giants::Direct`], the paper's set-up, step 0.59 yr) or an
//! orbit-averaged J2/J4 ring plus monopole ([`Giants::NeptuneDirect`], step
//! 8 yr). The second is about 16 times cheaper per particle and is what the
//! 4.5 Gyr runs use (see `lib.rs` for the cost measurements and the
//! cross-check between the two).
//!
//! What this does not include, and why (see `lib.rs`): the grainy migration
//! of the giant planets through a 14.5 M⊕ disk of 15,750 massive bodies
//! (Section 2.1), which cost the paper 4-5 months per run on one core; the
//! initial population is therefore a primordial scattered disk with the
//! planets on their current orbits, the set-up of the paper's Control-L7
//! row (Lykawka & Ito 2023).

use nalgebra::Vector3;
use p9_core::constants::{DEG2RAD, GM_JUPITER, GM_SATURN, GM_SUN, GM_URANUS, TWO_PI, YEAR_DAYS};
use p9_core::forces::ExtraForce;
use p9_core::initial_conditions::planets::{giant_planets_j2000, neptune_j2000};
use p9_core::integrator::hybrid::{hybrid_step_with_forces, RemovalBoundary};
use p9_core::types::{
    cartesian_to_elements, MassiveBody, OrbitalElements, P9Params, SimConfig, StateVector,
};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rand_distr::{Distribution, Normal};
use rayon::prelude::*;

use crate::model::{distant_stats, DistantStats};
use crate::resonance::Window;

/// Paper's removal distance in models with an outer planet (Section 2.3).
pub const R_OUT_PX2_AU: f64 = 2400.0;

/// Paper's removal distance in the control models (Section 2.3).
pub const R_OUT_CONTROL_AU: f64 = 1000.0;

/// Paper's inner removal distance (Section 2.3), used with
/// [`Giants::Direct`].
pub const R_IN_DIRECT_AU: f64 = 3.0;

/// Inner removal distance with [`Giants::NeptuneDirect`]: the averaged ring
/// of Jupiter-Uranus is not a valid force model inside Uranus's orbit, so a
/// particle that reaches 20 au is removed (it is a Centaur, q < 25 au, and
/// outside the Table 2 domain at that moment).
pub const R_IN_AVERAGED_AU: f64 = 20.0;

/// How the giant planets are represented.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Giants {
    /// Jupiter, Saturn, Uranus and Neptune all massive bodies (J2000 states),
    /// step 0.59 yr (Jupiter's period / 20; the paper used 0.6 yr with
    /// Jupiter starting at 5.26 au).
    Direct,
    /// Neptune a massive body; Jupiter, Saturn and Uranus an orbit-averaged
    /// J2/J4 ring with their mass added to the Sun (`ExtraForce::J2Jsu`).
    /// Step 8 yr (Neptune's period / 20.6).
    NeptuneDirect,
}

impl Giants {
    pub fn bodies(self) -> Vec<MassiveBody> {
        match self {
            Giants::Direct => giant_planets_j2000(),
            Giants::NeptuneDirect => vec![neptune_j2000()],
        }
    }

    pub fn dt_days(self) -> f64 {
        match self {
            Giants::Direct => 0.59 * YEAR_DAYS,
            Giants::NeptuneDirect => 8.0 * YEAR_DAYS,
        }
    }

    pub fn extra_forces(self) -> Vec<ExtraForce> {
        match self {
            Giants::Direct => Vec::new(),
            Giants::NeptuneDirect => vec![ExtraForce::J2Jsu],
        }
    }

    /// GM of the central body seen by the integrated bodies (the Sun, plus
    /// the averaged planets' mass when they are averaged).
    pub fn central_gm(self) -> f64 {
        match self {
            Giants::Direct => GM_SUN,
            Giants::NeptuneDirect => GM_SUN + GM_JUPITER + GM_SATURN + GM_URANUS,
        }
    }

    pub fn r_inner_au(self) -> f64 {
        match self {
            Giants::Direct => R_IN_DIRECT_AU,
            Giants::NeptuneDirect => R_IN_AVERAGED_AU,
        }
    }
}

/// Primordial scattered disk after Lykawka & Ito (2023, Section 2), the
/// initial condition of the paper's Control-L7 row: perihelia confined
/// below ~38 au (their Figure 1: "only 1% ... with 38 < q < 40 au"),
/// inclinations from their Eq. 1, f(i) ∝ sin i exp(-(i - 7°)²/(2 σ²)) with
/// σ = 11.7°. The CFEPS-L7 orbit file itself is not reproduced in either
/// paper, so a and q are our reading of their Figure 1: q uniform in
/// 30-38 au and a log-uniform (dN/da ∝ 1/a) in 50-800 au. Angles uniform.
pub fn initial_scattered_disk(n: usize, seed: u64) -> Vec<OrbitalElements> {
    const A_MIN: f64 = 50.0;
    const A_MAX: f64 = 800.0;
    const Q_MIN: f64 = 30.0;
    const Q_MAX: f64 = 38.0;
    let mut rng = StdRng::seed_from_u64(seed);
    let gauss = Normal::new(7.0 * DEG2RAD, 11.7 * DEG2RAD).unwrap();
    (0..n)
        .map(|_| {
            let a = A_MIN * (A_MAX / A_MIN).powf(rng.gen::<f64>());
            let q = rng.gen_range(Q_MIN..Q_MAX);
            // Rejection: Gaussian proposal on [0, π], accept with sin i.
            let i = loop {
                let x: f64 = gauss.sample(&mut rng);
                if (0.0..std::f64::consts::PI).contains(&x) && rng.gen::<f64>() < x.sin() {
                    break x;
                }
            };
            OrbitalElements {
                a,
                e: 1.0 - q / a,
                i,
                omega: rng.gen_range(0.0..TWO_PI),
                omega_big: rng.gen_range(0.0..TWO_PI),
                mean_anomaly: rng.gen_range(0.0..TWO_PI),
            }
        })
        .collect()
}

/// Run configuration.
#[derive(Debug, Clone)]
pub struct NbodyConfig {
    pub giants: Giants,
    /// Planet X2, or `None` for the control model.
    pub perturber: Option<P9Params>,
    pub n_particles: usize,
    /// Integration length in years.
    pub t_years: f64,
    pub seed: u64,
}

/// Final barycentric (a, q, i°) of a particle, `None` if it was removed or
/// retired unresolved.
pub type FinalOrbit = Option<(f64, f64, f64)>;

/// How a particle's integration ended.
///
/// Following `reports/numerics/hybrid-unresolved.md`, a Bulirsch-Stoer
/// encounter that does not converge (p9-core's `HybridStepReport`) is a
/// numerical retirement, not a physical loss: it is counted separately,
/// kept with its last accepted orbit and epoch, and left out of the final
/// population (its endpoint is unknown), never assigned a destination.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Fate {
    /// Integrated to the end.
    Survived,
    /// Physically removed inside the inner boundary.
    RemovedInner,
    /// Physically removed beyond the outer boundary.
    RemovedOuter,
    /// Retired after an unresolved encounter at `t_years`, last accepted
    /// barycentric (a, q, i°).
    Unresolved {
        t_years: f64,
        last_orbit: (f64, f64, f64),
    },
}

/// Outcome of a run.
#[derive(Debug, Clone)]
pub struct NbodyResult {
    /// Initial (a, q, i°) of every particle.
    pub initial: Vec<(f64, f64, f64)>,
    /// Final orbit of each particle.
    pub final_orbits: Vec<FinalOrbit>,
    /// Neptune resonance p:q librating in all three libration windows
    /// ([`RES_WINDOW_ENDS`]), for survivors; `None` otherwise.
    pub resonances: Vec<Option<(u32, u32)>>,
    /// How each particle's integration ended.
    pub fates: Vec<Fate>,
}

impl NbodyResult {
    /// Particles retired after an unresolved encounter.
    pub fn n_unresolved(&self) -> usize {
        self.fates
            .iter()
            .filter(|f| matches!(f, Fate::Unresolved { .. }))
            .count()
    }

    /// Particles physically removed (inner plus outer boundary).
    pub fn n_removed(&self) -> usize {
        self.fates
            .iter()
            .filter(|f| matches!(f, Fate::RemovedInner | Fate::RemovedOuter))
            .count()
    }

    /// Surviving particles' (a, q, i°).
    pub fn survivors(&self) -> Vec<(f64, f64, f64)> {
        self.final_orbits.iter().flatten().copied().collect()
    }

    /// Resonance flags of the survivors, in [`Self::survivors`] order.
    pub fn survivors_resonant(&self) -> Vec<bool> {
        self.final_orbits
            .iter()
            .zip(&self.resonances)
            .filter(|(f, _)| f.is_some())
            .map(|(_, r)| r.is_some())
            .collect()
    }

    /// Table 2 statistics of the survivors, with resonant objects kept out
    /// of the scattered and detached classes as in the paper.
    pub fn stats(&self) -> DistantStats {
        distant_stats(&self.survivors(), &self.survivors_resonant())
    }
}

/// Barycentre of the Sun (GM `central_gm`) and the `giants`, relative to
/// the Sun: total GM, position and velocity. Distant orbits are Keplerian
/// about this point, not about the Sun, which wobbles by ~0.005 au and
/// ~13 m/s as Jupiter orbits.
fn barycentre(giants: &[MassiveBody], central_gm: f64) -> (f64, StateVector) {
    let gm_tot = central_gm + giants.iter().map(|b| b.gm).sum::<f64>();
    let rb = giants
        .iter()
        .map(|b| b.gm * b.state.pos)
        .sum::<Vector3<f64>>()
        / gm_tot;
    let vb = giants
        .iter()
        .map(|b| b.gm * b.state.vel)
        .sum::<Vector3<f64>>()
        / gm_tot;
    (gm_tot, StateVector::new(rb, vb))
}

/// Barycentric (a, q, i°) of a heliocentric state.
fn barycentric_orbit(s: &StateVector, giants: &[MassiveBody], central_gm: f64) -> (f64, f64, f64) {
    let (gm_tot, b) = barycentre(giants, central_gm);
    let el = cartesian_to_elements(&StateVector::new(s.pos - b.pos, s.vel - b.vel), gm_tot);
    (el.a, el.a * (1.0 - el.e), el.i / DEG2RAD)
}

/// Heliocentric state of barycentric elements.
fn from_barycentric(el: &OrbitalElements, giants: &[MassiveBody], central_gm: f64) -> StateVector {
    let (gm_tot, b) = barycentre(giants, central_gm);
    let s = el.to_state_vector(gm_tot);
    StateVector::new(s.pos + b.pos, s.vel + b.vel)
}

/// Particles integrated together with one copy of the massive bodies.
/// Small enough to balance load across threads as particles are removed,
/// large enough that the bodies' own steps (and the per-step allocations
/// of the hybrid driver) cost little next to the particles'.
pub const CHUNK: usize = 8;

/// Everything needed to integrate one model.
struct Prepared {
    bodies: Vec<MassiveBody>,
    n_giants: usize,
    central_gm: f64,
    extra: Vec<ExtraForce>,
    sim: SimConfig,
    n_steps: u64,
    initial: Vec<(f64, f64, f64)>,
    states: Vec<StateVector>,
}

fn prepare(cfg: &NbodyConfig) -> Prepared {
    let giants = cfg.giants;
    let central_gm = giants.central_gm();
    let mut bodies = giants.bodies();
    let n_giants = bodies.len();
    if let Some(p) = &cfg.perturber {
        // Planet X2's Table 1 elements are taken as barycentric.
        let mut px2 = p.to_body();
        px2.state = from_barycentric(
            &OrbitalElements {
                a: p.a,
                e: p.e,
                i: p.i,
                omega: p.omega,
                omega_big: p.omega_big,
                mean_anomaly: p.mean_anomaly,
            },
            &bodies,
            central_gm,
        );
        bodies.push(px2);
    }
    let dt = giants.dt_days();
    let n_steps = (cfg.t_years * YEAR_DAYS / dt).round() as u64;
    let sim = SimConfig {
        dt,
        t_start: 0.0,
        t_end: n_steps as f64 * dt,
        removal_inner_au: giants.r_inner_au(),
        removal_outer_au: if cfg.perturber.is_some() {
            R_OUT_PX2_AU
        } else {
            R_OUT_CONTROL_AU
        },
        snapshot_interval_days: f64::INFINITY,
        hybrid_changeover_hill: 3.0,
        bs_epsilon: 1e-11,
    };

    let init_el = initial_scattered_disk(cfg.n_particles, cfg.seed);
    let initial = init_el
        .iter()
        .map(|e| (e.a, e.a * (1.0 - e.e), e.i / DEG2RAD))
        .collect();
    // The drawn elements are barycentric; the integrator works in
    // heliocentric coordinates.
    let states = init_el
        .iter()
        .map(|e| from_barycentric(e, &bodies[..n_giants], central_gm))
        .collect();
    Prepared {
        bodies,
        n_giants,
        central_gm,
        extra: giants.extra_forces(),
        sim,
        n_steps,
        initial,
        states,
    }
}

/// Ends of the three libration windows as fractions of the run (2.5, 3.5
/// and 4.5 Gyr of a 4.5 Gyr run; see [`crate::resonance`]).
pub const RES_WINDOW_ENDS: [f64; 3] = [2.5 / 4.5, 3.5 / 4.5, 1.0];

/// Length of each libration window (years).
pub const RES_WINDOW_YEARS: f64 = 1.0e7;

/// Steps between samples of the resonant angles (1016 yr at the 8 yr step;
/// an odd count avoids sampling in step with any short period).
pub const RES_SAMPLE_STEPS: u64 = 127;

/// Barycentric elements of a heliocentric state.
fn barycentric_elements(
    s: &StateVector,
    giants: &[MassiveBody],
    central_gm: f64,
) -> OrbitalElements {
    let (gm_tot, b) = barycentre(giants, central_gm);
    cartesian_to_elements(&StateVector::new(s.pos - b.pos, s.vel - b.vel), gm_tot)
}

/// Per-chunk outcome: final orbits, resonance found in every window, fates.
type ChunkOutcome = (Vec<FinalOrbit>, Vec<Option<(u32, u32)>>, Vec<Fate>);

/// Integrate one chunk of particles of a model to the end, tracking the
/// resonant angles in the libration windows.
fn integrate_chunk(m: &Prepared, states: &[StateVector]) -> ChunkOutcome {
    let mut bodies = m.bodies.clone();
    let mut particles = states.to_vec();
    let n = particles.len();
    let mut active = vec![true; n];
    let mut fates = vec![Fate::Survived; n];
    let giants = m.n_giants;
    // Neptune is the last of the giant planets in both representations.
    let neptune = giants - 1;
    let win_len = (RES_WINDOW_YEARS * YEAR_DAYS / m.sim.dt).round() as u64;
    let windows: Vec<(u64, u64)> = RES_WINDOW_ENDS
        .iter()
        .map(|f| {
            let end = (f * m.n_steps as f64).round() as u64;
            (end.saturating_sub(win_len), end)
        })
        .collect();
    let mut open: Vec<Option<Window>> = vec![None; n];
    // Resonances librating in every window closed so far (None before the
    // first window closes).
    let mut persistent: Vec<Option<Vec<(u32, u32)>>> = vec![None; n];

    for step in 1..=m.n_steps {
        let report = hybrid_step_with_forces(
            &mut bodies,
            &mut particles,
            &mut active,
            m.sim.dt,
            &m.sim,
            &m.extra,
        );
        for u in &report.unresolved {
            fates[u.particle_index] = Fate::Unresolved {
                t_years: step as f64 * m.sim.dt / YEAR_DAYS,
                last_orbit: barycentric_orbit(&u.last_state, &bodies[..giants], m.central_gm),
            };
        }
        for r in &report.boundary_removals {
            fates[r.particle_index] = match r.boundary {
                RemovalBoundary::Inner => Fate::RemovedInner,
                RemovalBoundary::Outer => Fate::RemovedOuter,
            };
        }
        if !active.iter().any(|&a| a) {
            break;
        }
        for &(start, end) in &windows {
            if step < start || step > end {
                continue;
            }
            let nep = barycentric_elements(&bodies[neptune].state, &bodies[..giants], m.central_gm);
            if step == start {
                for k in (0..n).filter(|&k| active[k]) {
                    let el = barycentric_elements(&particles[k], &bodies[..giants], m.central_gm);
                    open[k] = Some(Window::new((el.a / nep.a).powf(1.5)));
                }
            } else if (step - start) % RES_SAMPLE_STEPS == 0 {
                let lambda_n = nep.omega_big + nep.omega + nep.mean_anomaly;
                for k in (0..n).filter(|&k| active[k]) {
                    if let Some(w) = open[k].as_mut() {
                        let el =
                            barycentric_elements(&particles[k], &bodies[..giants], m.central_gm);
                        let varpi = el.omega_big + el.omega;
                        w.add(varpi + el.mean_anomaly, varpi, lambda_n);
                    }
                }
            }
            if step == end {
                for k in 0..n {
                    let lib = open[k].take().map(|w| w.librating()).unwrap_or_default();
                    persistent[k] = Some(match persistent[k].take() {
                        None => lib,
                        Some(prev) => prev.into_iter().filter(|c| lib.contains(c)).collect(),
                    });
                }
            }
        }
    }
    let orbits = particles
        .iter()
        .zip(&active)
        .map(|(p, &on)| on.then(|| barycentric_orbit(p, &bodies[..giants], m.central_gm)))
        .collect();
    let resonances = persistent
        .into_iter()
        .zip(&active)
        .map(|(r, &on)| r.filter(|_| on).and_then(|v| v.first().copied()))
        .collect();
    (orbits, resonances, fates)
}

/// Integrate several models at once: the giant planets, the optional
/// Planet X2 and the initial scattered disk, for each config's `t_years`.
/// Every model's particles are split into chunks of [`CHUNK`] that each
/// carry their own copy of the (deterministic) massive bodies, and all
/// chunks of all models share one rayon pool, so the result does not depend
/// on the number of threads.
pub fn run_models(cfgs: &[NbodyConfig]) -> Vec<NbodyResult> {
    let prepared: Vec<Prepared> = cfgs.iter().map(prepare).collect();
    let jobs: Vec<(usize, &[StateVector])> = prepared
        .iter()
        .enumerate()
        .flat_map(|(k, m)| m.states.chunks(CHUNK).map(move |c| (k, c)))
        .collect();
    let done: Vec<(usize, ChunkOutcome)> = jobs
        .par_iter()
        .map(|&(k, c)| (k, integrate_chunk(&prepared[k], c)))
        .collect();
    let mut results: Vec<NbodyResult> = prepared
        .into_iter()
        .map(|m| NbodyResult {
            initial: m.initial,
            final_orbits: Vec::new(),
            resonances: Vec::new(),
            fates: Vec::new(),
        })
        .collect();
    // `done` keeps job order, so chunks append in particle order.
    for (k, (orbits, resonances, fates)) in done {
        results[k].final_orbits.extend(orbits);
        results[k].resonances.extend(resonances);
        results[k].fates.extend(fates);
    }
    results
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn initial_disk_follows_lykawka_ito_inclinations() {
        let el = initial_scattered_disk(4000, 1);
        let i: Vec<f64> = el.iter().map(|e| e.i / DEG2RAD).collect();
        let mean = i.iter().sum::<f64>() / i.len() as f64;
        // Mean of sin i × N(7°, 11.7°) on [0, 180°]: 17.9° (quadrature).
        assert!((mean - 17.9).abs() < 0.5, "mean i = {mean}");
        // Lykawka & Ito (2023) quote 99.70% of their disk below 45°; the
        // density gives 99.72%.
        let below45 = i.iter().filter(|&&x| x < 45.0).count() as f64 / i.len() as f64;
        assert!((below45 - 0.997).abs() < 0.003, "{below45}");
        assert!(el
            .iter()
            .all(|e| (30.0..38.0).contains(&(e.a * (1.0 - e.e)))));
    }
}
