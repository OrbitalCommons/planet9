//! The paper's §2.2 secular population: test particles started anti-aligned
//! with Planet Nine at 10° inclination and followed for 4 Gyr in the inclined
//! secular model ([`crate::inclined`]).
//!
//! Set-up (Li et al. §2.2.1): 150 < a < 550 AU, 30 < r_p < 50 AU, i = 10°,
//! ϖ = 180°, ω uniform in 0–360° (so Ω = 180° − ω), Planet Nine at
//! a₉ = 500 AU, e₉ = 0.6 in the ecliptic, the giants as the J2 term. The paper
//! draws 500 particles and reports that 105 have their inclination excited to
//! retrograde (i > 90°) within 4 Gyr. It does not say how a and r_p are drawn;
//! we draw both uniformly.

use crate::inclined::{integrate, Elements, Frame, SecularModel, N_P9, N_TNO, SOFTENING_FRAC};
use p9_core::types::P9Params;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;
use std::f64::consts::PI;

/// Initial conditions of one particle.
#[derive(Clone, Copy, Debug)]
pub struct Start {
    pub a: f64,
    pub rp: f64,
    pub omega: f64,
}

/// What one 4 Gyr secular run did.
#[derive(Clone, Copy, Debug)]
pub struct Outcome {
    pub start: Start,
    /// Largest inclination reached (deg).
    pub i_max_deg: f64,
    /// Inclination exceeded 90° at some time.
    pub retrograde: bool,
    /// Stayed below 40° and Δϖ never passed through 0°: the apse librated
    /// about anti-alignment for the whole run.
    pub apse_librates: bool,
    /// Δϖ passed through 0° (circulated) while the inclination was below 40°.
    pub apse_circulated_low_i: bool,
    /// Time (Gyr) spent with i < 40° and 30 < r_p < 80 AU after 3 Gyr, and the
    /// part of it with Δθₑ within 90° of anti-alignment.
    pub late_low_i_gyr: f64,
    pub late_low_i_anti_gyr: f64,
}

/// The paper's initial-condition box, drawn with a fixed seed.
pub fn draw_starts(n: usize, seed: u64) -> Vec<Start> {
    let mut rng = StdRng::seed_from_u64(seed);
    (0..n)
        .map(|_| Start {
            a: rng.gen_range(150.0..550.0),
            rp: rng.gen_range(30.0..50.0),
            omega: rng.gen_range(0.0..2.0 * PI),
        })
        .collect()
}

/// Inclination of the population (Li et al. §2.2.1).
pub const I0_DEG: f64 = 10.0;

/// Precession convention and quadrature of a population run.
#[derive(Clone, Copy, Debug)]
pub struct Setup {
    pub frame: Frame,
    pub n_tno: usize,
    pub n_p9: usize,
    /// Softening length as a fraction of a₉.
    pub softening_frac: f64,
}

impl Default for Setup {
    /// The paper's Eq. 7 convention with the default quadrature of
    /// [`crate::inclined`].
    fn default() -> Self {
        Self {
            frame: Frame::Paper,
            n_tno: N_TNO,
            n_p9: N_P9,
            softening_frac: SOFTENING_FRAC,
        }
    }
}

/// Integrate one particle for `t_gyr` and classify it.
pub fn run_one(p9: &P9Params, s: &Start, t_gyr: f64, setup: &Setup) -> Outcome {
    let mut model = SecularModel::with_quadrature(
        s.a,
        p9,
        true,
        setup.n_tno,
        setup.n_p9,
        setup.softening_frac * p9.a,
    );
    model.frame = setup.frame;
    let el = Elements {
        e: 1.0 - s.rp / s.a,
        i: I0_DEG.to_radians(),
        omega: s.omega,
        node: (PI - s.omega).rem_euclid(2.0 * PI),
    };
    let low_i = 40f64.to_radians();
    let mut i_max: f64 = 0.0;
    let mut crossed_zero_low_i = false;
    let mut prev_varpi = PI;
    let mut prev_t = 0.0;
    let (mut late, mut late_anti) = (0.0, 0.0);
    integrate(&model, &el, t_gyr, 1e-8, 1.0, |smp| {
        i_max = i_max.max(smp.el.i);
        let varpi = smp.el.varpi();
        if smp.el.i < low_i && (varpi - prev_varpi).abs() > PI {
            crossed_zero_low_i = true;
        }
        let dt = smp.t_gyr - prev_t;
        let rp = s.a * (1.0 - smp.el.e);
        if smp.t_gyr > 3.0 && smp.el.i < low_i && (30.0..80.0).contains(&rp) {
            late += dt;
            if (smp.theta_e - PI).abs() < 0.5 * PI {
                late_anti += dt;
            }
        }
        prev_varpi = varpi;
        prev_t = smp.t_gyr;
        true
    });
    Outcome {
        start: *s,
        i_max_deg: i_max.to_degrees(),
        retrograde: i_max > 0.5 * PI,
        apse_librates: i_max < low_i && !crossed_zero_low_i,
        apse_circulated_low_i: crossed_zero_low_i,
        late_low_i_gyr: late,
        late_low_i_anti_gyr: late_anti,
    }
}

/// Run the whole population in parallel (rayon's global pool, which honours
/// `RAYON_NUM_THREADS`).
pub fn run_population(p9: &P9Params, starts: &[Start], t_gyr: f64, setup: &Setup) -> Vec<Outcome> {
    starts
        .par_iter()
        .map(|s| run_one(p9, s, t_gyr, setup))
        .collect()
}

/// Number of particles that went retrograde.
pub fn retrograde_count(out: &[Outcome]) -> usize {
    out.iter().filter(|o| o.retrograde).count()
}

/// Fraction of particles in [a_lo, a_hi) whose apse librated for the run.
pub fn librating_fraction(out: &[Outcome], a_lo: f64, a_hi: f64) -> (usize, usize) {
    let bin: Vec<&Outcome> = out
        .iter()
        .filter(|o| (a_lo..a_hi).contains(&o.start.a))
        .collect();
    (bin.iter().filter(|o| o.apse_librates).count(), bin.len())
}
