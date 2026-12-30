//! Appendix C: a possible HD 7977 flyby (m = 1.07 M☉, v = 26.8 km/s,
//! b ≈ 3,900 AU) acting on P9 at a9 = 700 AU.
//!
//! The paper fixes the star's direction from Gaia DR3 and varies P9's mean
//! anomaly in 12 steps of 30°. The Gaia direction relative to P9's orbit is
//! not printed, so here the direction is drawn isotropically
//! ([`HdConfig::n_directions`] times) and, for each direction, the largest
//! shift over the 12 mean anomalies is kept. The test compares the median
//! of that per-direction maximum with the paper's bounds.

use crate::encounter::{integrate_flyby, Encounter};
use p9_core::constants::{DEG2RAD, GM_SUN, PC_AU, RAD2DEG};
use p9_core::types::OrbitalElements;
use rand::SeedableRng;
use rayon::prelude::*;

/// HD 7977 mass (M☉), Appendix C.
pub const HD7977_MASS_SOLAR: f64 = 1.07;
/// HD 7977 speed (km/s), Appendix C.
pub const HD7977_SPEED_KMS: f64 = 26.8;
/// Impact parameter (AU), Appendix C.
pub const HD7977_B_AU: f64 = 3_900.0;

#[derive(Debug, Clone, Copy)]
pub struct HdConfig {
    pub n_directions: usize,
    pub seed: u64,
}

/// Largest |Δa| (AU), |Δe|, |ΔI| (deg) over the 12 mean anomalies, for one
/// stellar direction.
#[derive(Debug, Clone, Copy)]
pub struct HdShift {
    pub da_au: f64,
    pub de: f64,
    pub di_deg: f64,
}

/// P9 orbit used in Appendix C: a9 = 700 AU with the Fig. 2 (700 AU set)
/// e9 = 0.6, I9 = 30°, and the Fig. 1 nodes Ω = 89°, ω = 142°.
pub fn p9_orbit(mean_anomaly: f64) -> OrbitalElements {
    OrbitalElements {
        a: 700.0,
        e: 0.6,
        i: 30.0 * DEG2RAD,
        omega_big: 89.0 * DEG2RAD,
        omega: 142.0 * DEG2RAD,
        mean_anomaly,
    }
}

/// Per-direction maximal shifts.
pub fn hd7977_shifts(cfg: &HdConfig) -> Vec<HdShift> {
    (0..cfg.n_directions)
        .into_par_iter()
        .map(|k| {
            let mut rng = rand::rngs::StdRng::seed_from_u64(cfg.seed + k as u64);
            let enc = Encounter::random_orientation(
                &mut rng,
                HD7977_MASS_SOLAR,
                HD7977_SPEED_KMS,
                HD7977_B_AU,
            );
            let mut s = HdShift {
                da_au: 0.0,
                de: 0.0,
                di_deg: 0.0,
            };
            for j in 0..12 {
                let el = p9_orbit(j as f64 * 30.0 * DEG2RAD);
                // Trajectory starts at 1 pc as in Appendix C.
                let r = integrate_flyby(&enc, el.to_state_vector(GM_SUN), PC_AU, 1e-10);
                let after = r.after.expect("HD 7977 cannot unbind P9");
                s.da_au = s.da_au.max((after.a - r.before.a).abs());
                s.de = s.de.max((after.e - r.before.e).abs());
                s.di_deg = s.di_deg.max((after.i - r.before.i).abs() * RAD2DEG);
            }
            s
        })
        .collect()
}

/// Median of a sample.
pub fn median(mut x: Vec<f64>) -> f64 {
    x.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = x.len();
    if n % 2 == 1 {
        x[n / 2]
    } else {
        0.5 * (x[n / 2 - 1] + x[n / 2])
    }
}
