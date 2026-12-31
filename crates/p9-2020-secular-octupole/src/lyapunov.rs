//! Lyapunov time of the Table 1 orbit (Section 2.1, footnote 3).
//!
//! The paper: "the object's Lyapunov time is ~7 ka", "estimated with the
//! REBOUND software containing the Sun, the four outer planets and
//! Ka'epaoka'awela. The IAS15 integrator is used with a time step of 100
//! days." The integration span and the estimator are not stated.
//!
//! Here the maximal Lyapunov exponent is measured with the two-particle
//! (shadow orbit) method of Benettin et al. (1976) on the same hybrid
//! integrator as the rest of the crate: a shadow particle starts a relative
//! distance `D0` from the reference orbit and is pulled back to that distance
//! along the current separation every `renormalise_yr`; the exponent is the
//! mean logarithmic growth rate of the separation.

use p9_core::constants::{GM_SUN, YEAR_DAYS};
use p9_core::types::{OrbitalElements, StateVector};

use crate::sim::{planets_at_table1_epoch, System};

/// Initial and renormalised separation, in units of (a, circular speed at a).
pub const D0: f64 = 1e-8;

/// Result of a Lyapunov estimate.
#[derive(Debug, Clone)]
pub struct LyapunovEstimate {
    /// 1 / (maximal Lyapunov exponent), years.
    pub lyapunov_time_yr: f64,
    /// Span actually integrated (years); shorter than requested if the
    /// particle was removed.
    pub span_yr: f64,
    /// Running estimate of the Lyapunov time after each renormalisation.
    pub running_yr: Vec<f64>,
}

/// Lyapunov time of `orbit` with the four outer planets at the Table 1
/// epoch, over `span_yr` (forward, or backward if `backward`).
pub fn lyapunov_time(
    orbit: &OrbitalElements,
    span_yr: f64,
    renormalise_yr: f64,
    backward: bool,
    dt_days: f64,
) -> LyapunovEstimate {
    let length = orbit.a;
    let speed = (GM_SUN / orbit.a).sqrt();
    // The shadow starts displaced along x.
    let mut system = System::new(
        planets_at_table1_epoch(),
        &[*orbit, *orbit],
        backward,
        dt_days,
        0.005,
        vec![],
    );
    system.particles[1].pos.x += D0 * length;

    let separation = |a: &StateVector, b: &StateVector| -> f64 {
        (((b.pos - a.pos) / length).norm_squared() + ((b.vel - a.vel) / speed).norm_squared())
            .sqrt()
    };

    let steps = (renormalise_yr * YEAR_DAYS / dt_days).round() as usize;
    let interval_yr = steps as f64 * dt_days / YEAR_DAYS;
    let intervals = (span_yr / interval_yr).round() as usize;
    let mut log_growth = 0.0;
    let mut elapsed_yr = 0.0;
    let mut running_yr = Vec::with_capacity(intervals);
    for _ in 0..intervals {
        system.advance(steps);
        if !(system.active[0] && system.active[1]) {
            break;
        }
        let reference = system.particles[0];
        let shadow = system.particles[1];
        let d = separation(&reference, &shadow);
        log_growth += (d / D0).ln();
        elapsed_yr += interval_yr;
        running_yr.push(elapsed_yr / log_growth);
        let scale = D0 / d;
        system.particles[1] = StateVector::new(
            reference.pos + scale * (shadow.pos - reference.pos),
            reference.vel + scale * (shadow.vel - reference.vel),
        );
    }
    LyapunovEstimate {
        lyapunov_time_yr: elapsed_yr / log_growth,
        span_yr: elapsed_yr,
        running_yr,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::clones::nominal_elements;
    use crate::published::{BZ509_LYAPUNOV_TIME_YR, TIME_STEP_DAYS};

    #[test]
    fn regular_orbit_estimate_grows_with_the_span() {
        // A circular orbit at 45 AU is regular on these timescales: the
        // separation grows linearly (Keplerian shear), so the running
        // "Lyapunov time" keeps growing with the span instead of converging.
        let orbit = OrbitalElements {
            a: 45.0,
            e: 0.0,
            i: 0.0,
            omega_big: 0.0,
            omega: 0.0,
            mean_anomaly: 0.0,
        };
        let estimate = lyapunov_time(&orbit, 4.0e4, 500.0, false, TIME_STEP_DAYS);
        let n = estimate.running_yr.len();
        let ratio = estimate.running_yr[n - 1] / estimate.running_yr[n / 4 - 1];
        assert!(
            ratio > 2.0,
            "running estimate grew by {ratio:.2} over 4x the span"
        );
    }

    #[test]
    fn table1_orbit_is_chaotic_on_a_kiloyear_scale() {
        // Reduced span (40 ka) at a 10-day step; the longer estimates and the
        // 100-day comparison are in tests/headline.rs. Published: ~7 ka.
        let estimate = lyapunov_time(&nominal_elements(), 4.0e4, 500.0, false, 10.0);
        let ratio = estimate.lyapunov_time_yr / BZ509_LYAPUNOV_TIME_YR;
        let n = estimate.running_yr.len();
        println!(
            "T_L = {:.0} yr, ratio {ratio:.2}, running growth {:.2}",
            estimate.lyapunov_time_yr,
            estimate.running_yr[n - 1] / estimate.running_yr[n / 4 - 1]
        );
        assert!(
            (0.2..2.0).contains(&ratio),
            "T_L = {:.0} yr, ratio to published {ratio:.2}",
            estimate.lyapunov_time_yr
        );
    }
}
