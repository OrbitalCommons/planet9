//! Table 1: the six example close encounters.
//!
//! The table prints each star's mass, speed, impact parameter and angle θ to
//! the ecliptic, the closest star–P9 distance d9, and the resulting shifts.
//! It does not print the azimuth of the stellar velocity, the direction of
//! the impact vector, P9's position in its orbit, or P9's orbit just before
//! the encounter (the examples come from Gyr-long runs; the G01 R048 one
//! takes a9 from about 700 to about 2,000 AU). The encounters therefore
//! cannot be re-run as they were.
//!
//! What can be measured is whether the printed shifts follow from the
//! printed inputs: [`scan_row`] draws the unpublished angles at random with
//! P9 on its initial 700 AU orbit, keeps the geometries whose d9 lands
//! within 10% of the printed one, and reports the shifts they produce.

use crate::encounter::{integrate_flyby, Encounter};
use crate::ensemble::{pool, start_distance_au};
use crate::system::P9_SET_700;
use p9_core::constants::{GM_SUN, RAD2DEG, TWO_PI};
use rand::{Rng, SeedableRng};
use rayon::prelude::*;

/// A Table 1 row (initial a9 = 700 AU).
#[derive(Debug, Clone, Copy)]
pub struct Table1Row {
    pub run: &'static str,
    pub mass_solar: f64,
    /// Closest star–P9 distance (AU).
    pub d9_au: f64,
    pub b_au: f64,
    pub v_kms: f64,
    /// Impulse J = 2Gm/(vb) (m/s).
    pub impulse_ms: f64,
    pub theta_deg: f64,
    pub da_au: f64,
    pub de: f64,
    pub di_deg: f64,
}

/// One sampled geometry that reproduces a row's d9.
#[derive(Debug, Clone, Copy)]
pub struct Match {
    pub encounter: Encounter,
    /// P9's mean anomaly when the star is at the start distance (rad).
    pub mean_anomaly: f64,
    pub d9_au: f64,
    pub da_au: f64,
    pub de: f64,
    pub di_deg: f64,
    /// P9 unbound by the encounter.
    pub unbound: bool,
}

/// All geometries of a scan whose d9 is within 10% of the printed value.
#[derive(Debug, Clone)]
pub struct RowScan {
    pub row: Table1Row,
    pub n_samples: usize,
    pub matches: Vec<Match>,
}

impl RowScan {
    /// Distance of a match from the printed shifts, in the δ metric (AU).
    fn miss_au(&self, m: &Match) -> f64 {
        let a = P9_SET_700.a_au;
        (m.da_au - self.row.da_au).abs()
            + a * (m.de - self.row.de).abs()
            + a * (m.di_deg - self.row.di_deg).abs() / RAD2DEG
    }

    /// The bound match closest to the printed (Δa9, Δe9, ΔI9).
    pub fn closest(&self) -> Option<&Match> {
        self.matches
            .iter()
            .filter(|m| !m.unbound)
            .min_by(|x, y| self.miss_au(x).total_cmp(&self.miss_au(y)))
    }

    /// Range of Δa9 over the bound matches (AU).
    pub fn da_range_au(&self) -> (f64, f64) {
        self.matches
            .iter()
            .filter(|m| !m.unbound)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), m| {
                (lo.min(m.da_au), hi.max(m.da_au))
            })
    }

    /// Fraction of the bound matches whose Δa9 has the printed sign and is
    /// at least as large in size.
    pub fn fraction_as_strong(&self) -> f64 {
        let bound: Vec<&Match> = self.matches.iter().filter(|m| !m.unbound).collect();
        let n = bound
            .iter()
            .filter(|m| m.da_au * self.row.da_au > 0.0 && m.da_au.abs() >= self.row.da_au.abs())
            .count();
        n as f64 / bound.len().max(1) as f64
    }
}

/// Sample `n_samples` geometries for `row` with the star-only integrator.
pub fn scan_row(row: &Table1Row, n_samples: usize, seed: u64) -> RowScan {
    let matches = pool().install(|| {
        (0..n_samples)
            .into_par_iter()
            .filter_map(|k| {
                let mut rng = rand::rngs::StdRng::seed_from_u64(seed.wrapping_add(k as u64));
                let enc = Encounter::with_ecliptic_angle(
                    &mut rng,
                    row.mass_solar,
                    row.v_kms,
                    row.b_au,
                    row.theta_deg,
                );
                let mean_anomaly = rng.gen_range(0.0..TWO_PI);
                let el = P9_SET_700.elements(mean_anomaly);
                let res = integrate_flyby(
                    &enc,
                    el.to_state_vector(GM_SUN),
                    start_distance_au(&el, row.b_au),
                    1e-10,
                );
                if (res.d9_min_au / row.d9_au - 1.0).abs() > 0.1 {
                    return None;
                }
                let after = res.after;
                Some(Match {
                    encounter: enc,
                    mean_anomaly,
                    d9_au: res.d9_min_au,
                    da_au: after.map_or(f64::NAN, |x| x.a - res.before.a),
                    de: after.map_or(f64::NAN, |x| x.e - res.before.e),
                    di_deg: after.map_or(f64::NAN, |x| (x.i - res.before.i) * RAD2DEG),
                    unbound: after.is_none(),
                })
            })
            .collect()
    });
    RowScan {
        row: *row,
        n_samples,
        matches,
    }
}
