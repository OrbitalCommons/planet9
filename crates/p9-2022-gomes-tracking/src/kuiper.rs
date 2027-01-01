//! The "KBO floor": tidal fields of the Kuiper belt that no observation
//! interior to Neptune can tell from a Planet X (Sections 3.3, 3.4, 5.4).
//!
//! Two contributions are added, as a 5 x 5 covariance of the canonical
//! Planet X masses, to the covariance of the measurement:
//!
//! * **Stochastic quadrupole of the small bodies (Section 3.3).** The
//!   CFEPS L7 synthetic model (`data/cfeps_l7_v09.txt`) is moved along its
//!   orbits for 2e4 years, the five components of its interior quadrupole
//!   field are sampled every 50 years, and their covariance is taken. The
//!   total mass is the paper's `M_CFEPS = 1.5e-2 M_earth`.
//! * **Mass uncertainties of the fourteen largest objects other than Pluto
//!   (Section 3.4, Table 2)**, each at its position at the epoch.
//!
//! Three things about the first are not spelled out in the paper. They are
//! read here as follows ([`Reading::ADOPTED`]), on the text alone; the
//! other readings stay available and the binary reports what each gives,
//! because the choice moves the nominal median of Table 4 by a factor of
//! three.
//!
//! * **The frame.** The paper recreates "the evolution of TNO distribution
//!   features in the Neptune co-rotating frame". The resonant populations
//!   make a pattern that turns with Neptune; its quadrupole swings by
//!   about 3e-2 `M_CFEPS / (40 AU)^3` in fixed axes but is steady in axes
//!   turning with Neptune. The covariance is taken in the co-rotating axes,
//!   placed where Neptune is at the epoch ([`Frame::CoRotating`]).
//! * **The resonant objects** are given the mean motion of their resonance
//!   ([`ResonantMotion::Locked`]), so that they keep their place in that
//!   pattern for the whole span as real librators do, rather than drifting
//!   at the Keplerian rate of their own semi-major axis.
//! * **The masses.** `M_CFEPS` is shared as `10^(-0.6 H)`, one albedo and
//!   one density for all ([`MassLaw::FixedAlbedo`]). Section 3.4 treats the
//!   model as complete to its brightest object, `H = 3.4`, and handles
//!   brighter ones one by one, which only matters if mass follows `H`.
//!
//! The paper gives one number to check against: "Variations are of the
//! order of 1e-3 M_CFEPS / (40 AU)^3". The adopted reading gives 1.0e-2 for
//! the in-plane components of the tensor and 1.2e-2 for the out-of-plane
//! ones, ten times that. Equal masses ([`MassLaw::Equal`]) give 3.8e-3 and
//! 1.1e-2.

use crate::bodies::{SolarSystem, TNO_MASS_SIGMA_EARTH};
use crate::fisher::{canonical_masses, tidal_components};
use crate::nbody::D_X_AU;
use nalgebra::{Rotation3, SMatrix, SVector, Vector3};
use p9_core::constants::{DEG2RAD, GM_SUN, NEPTUNE_PERIOD_DAYS, TWO_PI, YEAR_DAYS};
use p9_core::types::{elements_to_cartesian, OrbitalElements};

const L7_TXT: &str = include_str!("../data/cfeps_l7_v09.txt");

/// Section 3.3: total mass of the CFEPS population, Earth masses.
pub const CFEPS_MASS_EARTH: f64 = 1.5e-2;
/// Section 3.3: the quadrupole is sampled "in 50 year intervals" over "a
/// time range of 2e4 years".
pub const SAMPLE_INTERVAL_YEARS: f64 = 50.0;
pub const SPAN_YEARS: f64 = 2.0e4;

/// One object of the L7 model.
#[derive(Debug, Clone, Copy)]
pub struct L7Object {
    pub orbit: OrbitalElements,
    pub h: f64,
    /// `(j, k)` for an object in the j:k mean-motion resonance with Neptune
    /// (period `j/k` times Neptune's).
    pub resonance: Option<(u32, u32)>,
}

/// The archived L7 model.
pub fn l7_model() -> Vec<L7Object> {
    L7_TXT
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|line| {
            let f: Vec<f64> = line
                .split_whitespace()
                .map(|x| x.parse().expect("number in L7 file"))
                .collect();
            L7Object {
                orbit: OrbitalElements {
                    a: f[0],
                    e: f[1],
                    i: f[2] * DEG2RAD,
                    omega_big: f[3] * DEG2RAD,
                    omega: f[4] * DEG2RAD,
                    mean_anomaly: f[5] * DEG2RAD,
                },
                h: f[6],
                resonance: (f[7] > 0.0).then_some((f[7] as u32, f[8] as u32)),
            }
        })
        .collect()
}

/// How the resonant objects of the model are advanced in time.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ResonantMotion {
    /// At the mean motion of the object's own semi-major axis.
    Keplerian,
    /// At the mean motion of the resonance, `k/j` of Neptune's.
    Locked,
}

/// How `M_CFEPS` is shared among the objects of the model.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MassLaw {
    /// Equally.
    Equal,
    /// As `10^(-0.6 H)`: one albedo and one density.
    FixedAlbedo,
}

/// The axes in which the quadrupole's variations are measured.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Frame {
    /// Axes turning with Neptune, placed where Neptune is at the epoch.
    CoRotating,
    /// Fixed axes.
    Inertial,
}

/// One reading of Section 3.3.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Reading {
    pub masses: MassLaw,
    pub motion: ResonantMotion,
    pub frame: Frame,
}

impl Reading {
    /// The reading adopted (see the module documentation).
    pub const ADOPTED: Self = Self {
        masses: MassLaw::FixedAlbedo,
        motion: ResonantMotion::Locked,
        frame: Frame::CoRotating,
    };
}

/// Header of the L7 file: "Longitude of Neptune: lambdaN = 5.489" (rad) at
/// the epoch of the elements.
pub const L7_NEPTUNE_LONGITUDE: f64 = 5.489;

/// Ecliptic longitude of Neptune at the epoch of the archived system, rad.
pub fn neptune_longitude(system: &SolarSystem) -> f64 {
    let r = system.massive[8].pos - system.massive[0].pos;
    r.y.atan2(r.x)
}

/// Mass of each object, Earth masses.
pub fn l7_masses(model: &[L7Object], law: MassLaw) -> Vec<f64> {
    let weight: Vec<f64> = model
        .iter()
        .map(|o| match law {
            MassLaw::Equal => 1.0,
            MassLaw::FixedAlbedo => 10.0_f64.powf(-0.6 * o.h),
        })
        .collect();
    let total: f64 = weight.iter().sum();
    weight
        .iter()
        .map(|w| CFEPS_MASS_EARTH * w / total)
        .collect()
}

/// The five independent components of the model's interior quadrupole
/// tensor `sum m (3 r r^T - r^2) / r^5` (xx, yy, xy, xz, yz) `t_days` after
/// its epoch, in Earth masses per (400 AU)^3. With [`Frame::CoRotating`]
/// the axes turn with Neptune and have it at longitude `neptune_longitude`.
pub fn l7_quadrupole(
    model: &[L7Object],
    masses: &[f64],
    reading: Reading,
    neptune_longitude: f64,
    t_days: f64,
) -> SVector<f64, 5> {
    let n_neptune = TWO_PI / NEPTUNE_PERIOD_DAYS;
    let turn = match reading.frame {
        Frame::CoRotating => neptune_longitude - (L7_NEPTUNE_LONGITUDE + n_neptune * t_days),
        Frame::Inertial => 0.0,
    };
    let rotation = Rotation3::from_axis_angle(&Vector3::z_axis(), turn);
    let mut tensor = SVector::<f64, 5>::zeros();
    for (object, mass) in model.iter().zip(masses) {
        let n = match (reading.motion, object.resonance) {
            (ResonantMotion::Locked, Some((j, k))) => n_neptune * k as f64 / j as f64,
            _ => object.orbit.mean_motion(GM_SUN),
        };
        let r = rotation
            * elements_to_cartesian(
                &OrbitalElements {
                    mean_anomaly: object.orbit.mean_anomaly + n * t_days,
                    ..object.orbit
                },
                GM_SUN,
            )
            .pos;
        let d = r.norm();
        tensor += tidal_components(&(r / d)) * (mass * (D_X_AU / d).powi(3));
    }
    tensor
}

/// Section 3.3: covariance of the model's quadrupole over `n_samples`
/// samples [`SAMPLE_INTERVAL_YEARS`] apart, as (covariance of the tensor
/// components, covariance of the equivalent canonical Planet X masses), the
/// first in (Earth masses / (400 AU)^3)^2 and the second in (Earth masses
/// at 400 AU)^2.
pub fn stochastic_covariance(
    model: &[L7Object],
    reading: Reading,
    neptune_longitude: f64,
    n_samples: usize,
) -> (SMatrix<f64, 5, 5>, SMatrix<f64, 5, 5>) {
    let masses = l7_masses(model, reading.masses);
    let samples: Vec<SVector<f64, 5>> = (0..n_samples)
        .map(|k| {
            let t = k as f64 * SAMPLE_INTERVAL_YEARS * YEAR_DAYS;
            l7_quadrupole(model, &masses, reading, neptune_longitude, t)
        })
        .collect();
    let mean = samples.iter().sum::<SVector<f64, 5>>() / n_samples as f64;
    let covariance = |of: &dyn Fn(&SVector<f64, 5>) -> SVector<f64, 5>| {
        samples
            .iter()
            .map(|s| {
                let x = of(&(s - mean));
                x * x.transpose()
            })
            .sum::<SMatrix<f64, 5, 5>>()
            / (n_samples as f64 - 1.0)
    };
    (covariance(&|x| *x), covariance(&canonical_masses))
}

/// Root-mean-square variation of the tensor components, in the paper's
/// unit `M_CFEPS / (40 AU)^3`: (the three in-plane ones xx, yy, xy; the two
/// out-of-plane ones xz, yz).
pub fn variation_in_paper_units(tensor_covariance: &SMatrix<f64, 5, 5>) -> (f64, f64) {
    let unit = CFEPS_MASS_EARTH * (D_X_AU / 40.0).powi(3);
    let rms = |range: std::ops::Range<usize>| {
        let n = range.len() as f64;
        (range.map(|i| tensor_covariance[(i, i)]).sum::<f64>() / n).sqrt() / unit
    };
    (rms(0..3), rms(3..5))
}

/// Number of samples of the paper's span.
pub fn paper_samples() -> usize {
    (SPAN_YEARS / SAMPLE_INTERVAL_YEARS) as usize + 1
}

/// Section 3.4: covariance from the mass uncertainties of the large
/// trans-Neptunian objects of Table 2, in (Earth masses at 400 AU)^2.
pub fn large_tno_covariance(system: &SolarSystem) -> SMatrix<f64, 5, 5> {
    let mut covariance = SMatrix::<f64, 5, 5>::zeros();
    for (key, sigma) in TNO_MASS_SIGMA_EARTH {
        let tno = system
            .tnos
            .iter()
            .find(|t| t.name.contains(key))
            .unwrap_or_else(|| panic!("{key} is not in the archive"));
        let d = tno.pos.norm();
        let x =
            canonical_masses(&tidal_components(&(tno.pos / d))) * (sigma * (D_X_AU / d).powi(3));
        covariance += x * x.transpose();
    }
    covariance
}

/// The covariance behind the "KBO floor": the stochastic quadrupole of the
/// L7 model under `reading` plus the large objects' mass uncertainties, in
/// (Earth masses at 400 AU)^2.
pub fn kuiper_covariance(
    system: &SolarSystem,
    model: &[L7Object],
    reading: Reading,
    n_samples: usize,
) -> SMatrix<f64, 5, 5> {
    stochastic_covariance(model, reading, neptune_longitude(system), n_samples).1
        + large_tno_covariance(system)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fisher::TidalFisher;
    use approx::assert_relative_eq;

    #[test]
    fn l7_archive_is_complete() {
        let model = l7_model();
        assert_eq!(model.len(), 66_038);
        let plutinos = model.iter().filter(|o| o.resonance == Some((3, 2))).count();
        assert_eq!(plutinos, 3340);
        for law in [MassLaw::Equal, MassLaw::FixedAlbedo] {
            let total: f64 = l7_masses(&model, law).iter().sum();
            assert_relative_eq!(total, CFEPS_MASS_EARTH, max_relative = 1e-9);
        }
    }

    /// In axes turning with Neptune the Plutinos' pattern stands still: the
    /// quadrupole of the model changes far less from one Neptune half-turn
    /// to the next than it does in fixed axes.
    #[test]
    fn resonant_pattern_is_steady_in_the_corotating_frame() {
        let model: Vec<L7Object> = l7_model()
            .into_iter()
            .filter(|o| o.resonance == Some((3, 2)))
            .collect();
        let masses = l7_masses(&model, MassLaw::Equal);
        let quarter_turn = 0.25 * NEPTUNE_PERIOD_DAYS;
        let change = |frame: Frame| {
            let reading = Reading {
                frame,
                ..Reading::ADOPTED
            };
            let q0 = l7_quadrupole(&model, &masses, reading, 0.0, 0.0);
            let q1 = l7_quadrupole(&model, &masses, reading, 0.0, quarter_turn);
            (q1 - q0).norm()
        };
        assert!(
            change(Frame::CoRotating) < 0.2 * change(Frame::Inertial),
            "{} vs {}",
            change(Frame::CoRotating),
            change(Frame::Inertial)
        );
    }

    /// A single mass uncertainty `s` at distance `d` toward `n` leaves
    /// `sigma_M = s (400/d)^3` for a Planet X in that same direction.
    #[test]
    fn one_uncertain_mass_sets_the_floor_in_its_direction() {
        let n = Vector3::new(0.6, -0.3, 0.2).normalize();
        let (s, d) = (2.0e-5, 45.0);
        let x = canonical_masses(&tidal_components(&n)) * (s * (D_X_AU / d).powi(3));
        // A little isotropic noise keeps the covariance invertible.
        let covariance = x * x.transpose() + SMatrix::<f64, 5, 5>::identity() * 1e-12;
        let sigma = TidalFisher::from_covariance(&covariance).sigma_m(&n);
        assert_relative_eq!(sigma, s * (D_X_AU / d).powi(3), max_relative = 1e-3);
    }
}
