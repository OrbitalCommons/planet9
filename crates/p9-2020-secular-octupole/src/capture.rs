//! The 1:-1 resonance with Jupiter: libration detection, the paper's S3
//! capture experiment, and how long the Table 1 orbit stays co-orbital.
//!
//! # What the paper did (Section 2.2, S3)
//!
//! The one retrograde particle that reached Jupiter in S2 (i ~ 93 deg) is
//! cloned 350 times with a fractional semi-major-axis offset
//! eps ~ U(-1, 1) * 1e-9 and integrated for 10 ka with the four outer planets
//! and the inner planets' J2 (solar radius 1.7 AU, no Planet Nine), with
//! output every year. Clones caught in the resonance are continued until the
//! resonance is interrupted. Result: 14 of 350 clones "enter into a 1:-1
//! libration for at least 500 years (median 4500 years)", a capture rate of 4%.
//!
//! # What is and is not reproducible
//!
//! The state of the S2 particle that was cloned is not published: only that
//! its semi-major axis was within three Hill radii of Jupiter's and i ~ 93 deg.
//! The capture rate of clones of one orbit depends on that orbit, so the 4%
//! cannot be recomputed. This module implements the experiment itself
//! ([`run_capture`]) and applies it to
//!
//! - the Table 1 orbit, where the answer is known (it librates today), which
//!   validates the resonant angle, the epoch handling and the detector; and
//! - a stand-in ensemble of polar Jupiter-crossers
//!   ([`draw_standin_candidates`]) drawn from the two published constraints
//!   with every unpublished element randomised.
//!
//! # Resonant angle and libration criterion
//!
//! For a retrograde orbit the 1:-1 critical angle is
//! `phi* = lambda* - lambda_J - 2 varpi*` with `lambda* = M + omega - Omega`
//! and `varpi* = omega - Omega` (Morais & Namouni 2013; Wiegert et al. 2017).
//! The prograde co-orbital angle is `lambda - lambda_J = phi* + 2 omega`. The
//! two differ only by the slow angle 2 omega, so a co-orbital particle can
//! keep either bounded; at polar inclinations neither is preferred, so both
//! are recorded. The paper monitors "the 1:-1 libration angle", taken here to
//! be `phi*`.
//!
//! The paper does not define "libration for at least 500 years". Here an
//! angle librates over a time window when its unwrapped excursion over that
//! window stays below one full turn; the libration time of a clone is its
//! longest such window. A circulating angle passes this test only for a
//! window shorter than its circulation period, which exceeds 500 years only
//! within ~0.08 AU of exact commensurability.

use std::collections::VecDeque;

use p9_core::constants::{DEG2RAD, TWO_PI, YEAR_DAYS};
use p9_core::types::{MassiveBody, OrbitalElements};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

use crate::clones::perturbed_replica;
use crate::published::{
    S2_APPROACH_HILL_RADII, S3_CLONE_EPS, S3_MIN_LIBRATION_YR, S3_OUTPUT_INTERVAL_YR, S3_SPAN_YR,
    S3_SUN_RADIUS_AU,
};
use crate::sim::{inner_planet_j2_force, parallel_map, System, DEFAULT_THREADS};

/// Hybrid steps per one-year output. The paper's initial step is 100 days
/// with interpolated yearly output; `p9_core`'s hybrid step has no output
/// interpolation, so the step is 365.25/4 = 91.3 days.
pub const STEPS_PER_YEAR: usize = 4;

/// Retrograde 1:-1 critical angle `phi* = lambda* - lambda_p - 2 varpi*`,
/// wrapped to (-pi, pi].
pub fn retrograde_coorbital_angle(particle: &OrbitalElements, planet: &OrbitalElements) -> f64 {
    let lambda_star = particle.mean_anomaly + particle.omega - particle.omega_big;
    let varpi_star = particle.omega - particle.omega_big;
    wrap_pi(lambda_star - mean_longitude(planet) - 2.0 * varpi_star)
}

/// Prograde co-orbital angle `lambda - lambda_p`, wrapped to (-pi, pi].
pub fn prograde_coorbital_angle(particle: &OrbitalElements, planet: &OrbitalElements) -> f64 {
    wrap_pi(mean_longitude(particle) - mean_longitude(planet))
}

fn mean_longitude(el: &OrbitalElements) -> f64 {
    el.omega_big + el.omega + el.mean_anomaly
}

fn wrap_pi(angle: f64) -> f64 {
    let wrapped = angle.rem_euclid(TWO_PI);
    if wrapped > std::f64::consts::PI {
        wrapped - TWO_PI
    } else {
        wrapped
    }
}

/// A window of consecutive samples, as `[start, end)` sample indices.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Window {
    pub start: usize,
    pub end: usize,
}

impl Window {
    /// Number of sampling intervals spanned.
    pub fn intervals(&self) -> usize {
        (self.end - self.start).saturating_sub(1)
    }
}

/// Unwrap a wrapped angle series (each step taken along the shorter arc).
pub fn unwrap_angles(angles: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(angles.len());
    let mut offset = 0.0;
    for (k, &angle) in angles.iter().enumerate() {
        if k > 0 {
            let step = angle - angles[k - 1];
            if step > std::f64::consts::PI {
                offset -= TWO_PI;
            } else if step < -std::f64::consts::PI {
                offset += TWO_PI;
            }
        }
        out.push(angle + offset);
    }
    out
}

/// The longest window, among those starting at sample `max_start` or earlier,
/// over which the unwrapped angle's excursion (max - min) stays below one
/// turn. Ties go to the earliest window.
pub fn longest_libration_window(angles: &[f64], max_start: usize) -> Window {
    let phi = unwrap_angles(angles);
    let mut best = Window { start: 0, end: 0 };
    let mut maxima: VecDeque<usize> = VecDeque::new();
    let mut minima: VecDeque<usize> = VecDeque::new();
    let mut start = 0;
    for end in 0..phi.len() {
        while maxima.back().is_some_and(|&k| phi[k] <= phi[end]) {
            maxima.pop_back();
        }
        maxima.push_back(end);
        while minima.back().is_some_and(|&k| phi[k] >= phi[end]) {
            minima.pop_back();
        }
        minima.push_back(end);
        while phi[maxima[0]] - phi[minima[0]] >= TWO_PI {
            start += 1;
            if maxima[0] < start {
                maxima.pop_front();
            }
            if minima[0] < start {
                minima.pop_front();
            }
        }
        // The maximal window ending at `end` starts at `start`, which only
        // grows with `end`.
        if start > max_start {
            break;
        }
        if end + 1 - start > best.end - best.start {
            best = Window {
                start,
                end: end + 1,
            };
        }
    }
    best
}

/// The window starting at the first sample over which the unwrapped angle's
/// excursion stays below one turn: how long an initially librating angle
/// keeps librating.
pub fn initial_libration_window(angles: &[f64]) -> Window {
    let phi = unwrap_angles(angles);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut end = 0;
    for &value in &phi {
        lo = lo.min(value);
        hi = hi.max(value);
        if hi - lo >= TWO_PI {
            break;
        }
        end += 1;
    }
    Window { start: 0, end }
}

/// Settings of one resonance-monitoring run.
#[derive(Debug, Clone)]
pub struct CaptureConfig {
    /// Span over which a libration must begin (years); the paper's 10 ka.
    pub span_yr: f64,
    /// Librating clones are continued up to this total span (years).
    pub max_span_yr: f64,
    /// Minimum libration time to count as captured (years).
    pub min_libration_yr: f64,
    /// Integrate backward in time.
    pub backward: bool,
    /// Hybrid steps per one-year output ([`STEPS_PER_YEAR`] for the paper's
    /// step).
    pub steps_per_year: usize,
    /// Solar removal radius (AU).
    pub sun_radius_au: f64,
    /// Add the inner planets' effective J2.
    pub inner_planet_j2: bool,
    /// Particles per independent sub-simulation.
    pub group_size: usize,
    pub threads: usize,
}

impl CaptureConfig {
    /// The paper's S3 settings.
    pub fn paper() -> Self {
        Self {
            span_yr: S3_SPAN_YR,
            max_span_yr: 20.0 * S3_SPAN_YR,
            min_libration_yr: S3_MIN_LIBRATION_YR,
            backward: false,
            steps_per_year: STEPS_PER_YEAR,
            sun_radius_au: S3_SUN_RADIUS_AU,
            inner_planet_j2: true,
            group_size: 25,
            threads: DEFAULT_THREADS,
        }
    }
}

/// What one particle did.
#[derive(Debug, Clone, Copy)]
pub struct CloneOutcome {
    /// Longest libration of the retrograde 1:-1 angle that began within
    /// `span_yr` (years).
    pub retrograde_libration_yr: f64,
    /// Same for the prograde 1:1 angle.
    pub prograde_libration_yr: f64,
    /// Libration of the retrograde angle counted from the first sample (years).
    pub initial_retrograde_libration_yr: f64,
    /// The libration was still going when the run stopped at `max_span_yr`.
    pub censored: bool,
    /// Time the particle was followed (years).
    pub followed_yr: f64,
}

/// Result of a resonance-monitoring run.
#[derive(Debug, Clone)]
pub struct CaptureResult {
    pub outcomes: Vec<CloneOutcome>,
    pub min_libration_yr: f64,
    pub bs_failures: usize,
}

fn median(mut values: Vec<f64>) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
    let n = values.len();
    Some(if n % 2 == 1 {
        values[n / 2]
    } else {
        0.5 * (values[n / 2 - 1] + values[n / 2])
    })
}

impl CaptureResult {
    /// Libration times (years) of the clones captured into the retrograde
    /// 1:-1 resonance.
    pub fn captured_retrograde(&self) -> Vec<f64> {
        self.outcomes
            .iter()
            .map(|o| o.retrograde_libration_yr)
            .filter(|&t| t >= self.min_libration_yr)
            .collect()
    }

    /// Libration times (years) of the clones captured into the prograde 1:1
    /// resonance.
    pub fn captured_prograde(&self) -> Vec<f64> {
        self.outcomes
            .iter()
            .map(|o| o.prograde_libration_yr)
            .filter(|&t| t >= self.min_libration_yr)
            .collect()
    }

    /// Fraction of clones captured into the retrograde 1:-1 resonance.
    pub fn retrograde_capture_fraction(&self) -> f64 {
        self.captured_retrograde().len() as f64 / self.outcomes.len() as f64
    }

    /// Median libration time of the captured clones (years).
    pub fn median_retrograde_libration_yr(&self) -> Option<f64> {
        median(self.captured_retrograde())
    }

    /// Median time the retrograde angle librates from the first sample (years).
    pub fn median_initial_libration_yr(&self) -> Option<f64> {
        median(
            self.outcomes
                .iter()
                .map(|o| o.initial_retrograde_libration_yr)
                .collect(),
        )
    }
}

/// Integrate `particles` with `bodies` (index 0 must be Jupiter), sampling
/// both co-orbital angles every year, and report each particle's librations.
pub fn run_capture(
    bodies: &[MassiveBody],
    particles: &[OrbitalElements],
    config: &CaptureConfig,
) -> CaptureResult {
    let groups: Vec<&[OrbitalElements]> = particles.chunks(config.group_size.max(1)).collect();
    let per_group = parallel_map(groups.len(), config.threads, |g| {
        run_group(bodies, groups[g], config)
    });
    let mut outcomes = Vec::with_capacity(particles.len());
    let mut bs_failures = 0;
    for (group_outcomes, failures) in per_group {
        outcomes.extend(group_outcomes);
        bs_failures += failures;
    }
    CaptureResult {
        outcomes,
        min_libration_yr: config.min_libration_yr,
        bs_failures,
    }
}

fn run_group(
    bodies: &[MassiveBody],
    particles: &[OrbitalElements],
    config: &CaptureConfig,
) -> (Vec<CloneOutcome>, usize) {
    let dt = S3_OUTPUT_INTERVAL_YR * YEAR_DAYS / config.steps_per_year as f64;
    let forces = if config.inner_planet_j2 {
        vec![inner_planet_j2_force()]
    } else {
        vec![]
    };
    let mut system = System::new(
        bodies.to_vec(),
        particles,
        config.backward,
        dt,
        config.sun_radius_au,
        forces,
    );
    let n = particles.len();
    let mut retro: Vec<Vec<f64>> = vec![Vec::new(); n];
    let mut pro: Vec<Vec<f64>> = vec![Vec::new(); n];
    let sample = |system: &System, retro: &mut [Vec<f64>], pro: &mut [Vec<f64>]| {
        let jupiter = system.body_elements(0);
        for k in 0..n {
            if system.active[k] {
                let el = system.elements(k);
                retro[k].push(retrograde_coorbital_angle(&el, &jupiter));
                pro[k].push(prograde_coorbital_angle(&el, &jupiter));
            }
        }
    };
    sample(&system, &mut retro, &mut pro);

    let span = (config.span_yr / S3_OUTPUT_INTERVAL_YR).round() as usize;
    let max_span = (config.max_span_yr / S3_OUTPUT_INTERVAL_YR).round() as usize;
    let block = 1000;
    let mut year = 0;
    while year < max_span {
        // Past the base span, keep going only while some libration that began
        // inside it is still running.
        if year >= span {
            let still_librating = (0..n).any(|k| {
                system.active[k] && longest_libration_window(&retro[k], span).end == retro[k].len()
            });
            if !still_librating {
                break;
            }
        }
        for _ in 0..block.min(max_span - year) {
            system.advance(config.steps_per_year);
            sample(&system, &mut retro, &mut pro);
            year += 1;
        }
    }

    let yr = S3_OUTPUT_INTERVAL_YR;
    let outcomes = (0..n)
        .map(|k| {
            let retro_window = longest_libration_window(&retro[k], span);
            let pro_window = longest_libration_window(&pro[k], span);
            CloneOutcome {
                retrograde_libration_yr: retro_window.intervals() as f64 * yr,
                prograde_libration_yr: pro_window.intervals() as f64 * yr,
                initial_retrograde_libration_yr: initial_libration_window(&retro[k]).intervals()
                    as f64
                    * yr,
                censored: system.active[k]
                    && retro_window.end == retro[k].len()
                    && retro[k].len() == max_span + 1,
                followed_yr: retro[k].len().saturating_sub(1) as f64 * yr,
            }
        })
        .collect();
    (outcomes, system.bs_failures)
}

/// The paper's clone generation for S3: `n` replicas of one orbit differing
/// in semi-major axis by eps ~ U(-1, 1) * 1e-9.
pub fn clone_candidate(seed_orbit: &OrbitalElements, n: usize, seed: u64) -> Vec<OrbitalElements> {
    let mut rng = StdRng::seed_from_u64(seed);
    (0..n)
        .map(|_| perturbed_replica(seed_orbit, S3_CLONE_EPS, &mut rng))
        .collect()
}

/// Stand-in for the unpublished S3 seed orbit: `n` polar Jupiter-crossers
/// satisfying the two published constraints (semi-major axis within three
/// Hill radii of Jupiter's, i = 93 deg) with every unpublished element
/// randomised: a uniform in that band, e uniform between 0 and the value that
/// puts perihelion at the S3 solar radius (1.7 AU), angles uniform.
pub fn draw_standin_candidates(jupiter: &MassiveBody, n: usize, seed: u64) -> Vec<OrbitalElements> {
    let mut rng = StdRng::seed_from_u64(seed);
    let a_jupiter = jupiter.state.pos.norm();
    let half_width = S2_APPROACH_HILL_RADII * jupiter.hill_radius(a_jupiter);
    (0..n)
        .map(|_| {
            let a = a_jupiter + half_width * rng.gen_range(-1.0..1.0);
            let e_max = 1.0 - S3_SUN_RADIUS_AU / a;
            OrbitalElements {
                a,
                e: rng.gen_range(0.0..e_max),
                i: 93.0 * DEG2RAD,
                omega_big: rng.gen_range(0.0..TWO_PI),
                omega: rng.gen_range(0.0..TWO_PI),
                mean_anomaly: rng.gen_range(0.0..TWO_PI),
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::clones::nominal_elements;
    use crate::sim::planets_at_table1_epoch;

    #[test]
    fn libration_window_spans_a_librating_series() {
        // Amplitude 2 rad about pi: wraps, but never circulates.
        let angles: Vec<f64> = (0..2000)
            .map(|k| wrap_pi(std::f64::consts::PI + 2.0 * (k as f64 * 0.05).sin()))
            .collect();
        let window = longest_libration_window(&angles, usize::MAX);
        assert_eq!(
            window,
            Window {
                start: 0,
                end: 2000
            }
        );
        assert_eq!(initial_libration_window(&angles), window);
    }

    #[test]
    fn circulating_series_has_a_window_of_one_period() {
        // Period 50 samples: the longest sub-turn window is one period (50
        // or 51 samples, depending on rounding at exactly one turn).
        let angles: Vec<f64> = (0..1000)
            .map(|k| wrap_pi(TWO_PI * k as f64 / 50.0))
            .collect();
        let window = longest_libration_window(&angles, usize::MAX);
        assert!(
            (50..=51).contains(&(window.end - window.start)),
            "{window:?}"
        );
        assert!((49..=50).contains(&initial_libration_window(&angles).intervals()));
    }

    #[test]
    fn capture_after_circulation_is_found() {
        // Circulate with period 40 for 300 samples, then librate for 700: the
        // window is the libration plus at most the last turn before it.
        let angles: Vec<f64> = (0..1000)
            .map(|k| {
                if k < 300 {
                    wrap_pi(TWO_PI * k as f64 / 40.0)
                } else {
                    wrap_pi(1.5 * ((k - 300) as f64 * 0.03).sin())
                }
            })
            .collect();
        let window = longest_libration_window(&angles, usize::MAX);
        assert!((259..=300).contains(&window.start), "{window:?}");
        assert_eq!(window.end, 1000);
        // Restricted to windows starting in the circulating part, only one
        // period is found.
        let early = longest_libration_window(&angles, 200);
        assert!(early.end - early.start <= 41, "{early:?}");
    }

    #[test]
    fn retrograde_angle_is_invariant_under_rotation_about_the_pole() {
        let particle = nominal_elements();
        let planet = OrbitalElements {
            a: 5.2,
            e: 0.05,
            i: 0.02,
            omega_big: 1.7,
            omega: 0.3,
            mean_anomaly: 2.0,
        };
        let phi = retrograde_coorbital_angle(&particle, &planet);
        let shift = 0.8;
        let mut rotated_particle = particle;
        rotated_particle.omega_big += shift;
        let mut rotated_planet = planet;
        rotated_planet.omega_big += shift;
        let phi_rotated = retrograde_coorbital_angle(&rotated_particle, &rotated_planet);
        assert!(wrap_pi(phi - phi_rotated).abs() < 1e-12);
    }

    #[test]
    fn table1_orbit_librates_in_the_retrograde_resonance() {
        // The paper: Ka'epaoka'awela "currently occupies a 1:-1 mean motion
        // resonance with Jupiter". 2 ka forward from the Table 1 epoch.
        let config = CaptureConfig {
            span_yr: 2000.0,
            max_span_yr: 2000.0,
            inner_planet_j2: false,
            sun_radius_au: 0.005,
            ..CaptureConfig::paper()
        };
        let result = run_capture(&planets_at_table1_epoch(), &[nominal_elements()], &config);
        let outcome = result.outcomes[0];
        assert_eq!(result.bs_failures, 0);
        assert_eq!(outcome.initial_retrograde_libration_yr, 2000.0);
        assert_eq!(outcome.retrograde_libration_yr, 2000.0);
    }
}
