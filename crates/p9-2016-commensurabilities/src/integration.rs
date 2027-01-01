//! Reduced Neptune+J2 diagnostic extracted unchanged from the film export.
//! Zero ETNO phases and a J2000 Neptune state are not the paper's epoch-matched
//! DE405 initial states. The 5% excursion is our diagnostic, not its ejection
//! or retrograde criterion. Audit variants change only named inputs.
use crate::sample::INTEGRATED_SIX;
use p9_core::constants::{DEG2RAD, GM_SUN, RAD2DEG, YEAR_DAYS};
use p9_core::forces::ExtraForce;
use p9_core::initial_conditions::planets::neptune_j2000;
use p9_core::integrator::hybrid::hybrid_step_with_forces;
use p9_core::types::{cartesian_to_elements, true_to_mean_anomaly, P9Params, SimConfig};

#[derive(Clone, Debug)]
pub struct RunOptions {
    pub t_myr: f64,
    pub dt_days: f64,
    pub planet: P9Params,
}
impl Default for RunOptions {
    fn default() -> Self {
        Self {
            t_myr: T_MYR,
            dt_days: DT_DAYS,
            planet: nominal_planet(),
        }
    }
}
/// Paper §3 f=117.8 degrees, converted to mean anomaly; all other elements
/// equal the legacy aphelion experiment. No fitted phase.
pub fn paper_nominal_planet() -> P9Params {
    let mut p = nominal_planet();
    p.mean_anomaly = true_to_mean_anomaly(p.e, 117.8 * DEG2RAD);
    p
}
/// Paper §4.1 and §4.2 alternatives, both at true anomaly 180 degrees.
pub fn paper_alternative(orbit_a: bool) -> P9Params {
    let mut p = nominal_planet();
    if orbit_a {
        p.a = 701.;
        p.i = 33. * DEG2RAD;
        p.omega_big = 89. * DEG2RAD;
        p.omega = 142. * DEG2RAD;
    } else {
        p.omega_big = 102. * DEG2RAD;
        p.omega = 134. * DEG2RAD;
    }
    p
}
/// The six objects of Batygin & Brown (2016) that the paper integrates.
pub const SIX: [&str; 6] = [
    "Sedna",
    "2012 VP113",
    "2010 GB174",
    "2004 VN112",
    "2013 RF98",
    "2007 TG422",
];

/// Reduced-scale run length and sampling.
pub const T_MYR: f64 = 30.0;
pub const DT_DAYS: f64 = 3000.0;
pub const SNAPSHOT_MYR: f64 = 0.2;

/// An orbit counts as unstable once its semi-major axis has wandered by more
/// than this fraction of its starting value (or it has been removed).
pub const UNSTABLE_EXCURSION: f64 = 0.05;

/// The nominal Planet Nine of Batygin & Brown (2016), placed at aphelion.
pub fn nominal_planet() -> P9Params {
    P9Params {
        mass_earth: 10.0,
        a: 700.0,
        e: 0.6,
        i: 30.0 * DEG2RAD,
        omega: 150.0 * DEG2RAD,
        omega_big: 113.0 * DEG2RAD,
        mean_anomaly: 180.0 * DEG2RAD,
    }
}

#[derive(Debug, serde::Serialize)]
pub struct Track {
    pub name: &'static str,
    pub t_myr: Vec<f64>,
    pub a_au: Vec<f64>,
    pub q_au: Vec<f64>,
    pub i_deg: Vec<f64>,
    pub omega_rad: Vec<f64>,
    /// Time the object was removed from the run or became unbound, if it did.
    pub lost_myr: Option<f64>,
    /// Longitude of perihelion and eccentricity at the start (for the top view).
    pub varpi0_deg: f64,
    pub e0: f64,
    pub unresolved: usize,
}

impl Track {
    /// Largest fractional departure of the semi-major axis from its start.
    pub fn excursion(&self) -> f64 {
        let a0 = self.a_au[0];
        self.a_au
            .iter()
            .map(|a| (a - a0).abs() / a0)
            .fold(0.0, f64::max)
    }

    /// First time the semi-major axis excursion passed the threshold.
    pub fn unstable_myr(&self) -> Option<f64> {
        let a0 = self.a_au[0];
        self.a_au
            .iter()
            .position(|a| (a - a0).abs() / a0 > UNSTABLE_EXCURSION)
            .map(|k| self.t_myr[k])
            .or(self.lost_myr)
    }
}

pub fn integrate(name: &'static str, options: &RunOptions) -> Track {
    let etno = INTEGRATED_SIX
        .iter()
        .find(|e| e.name == name)
        .unwrap_or_else(|| panic!("{name} missing from INTEGRATED_SIX"));
    let mut particles = vec![etno.elements().to_state_vector(GM_SUN)];
    let mut active = vec![true];
    let mut bodies = vec![neptune_j2000(), options.planet.to_body()];
    let config = SimConfig {
        dt: options.dt_days,
        t_start: 0.0,
        t_end: options.t_myr * 1e6 * YEAR_DAYS,
        removal_inner_au: 5.0,
        removal_outer_au: 10_000.0,
        snapshot_interval_days: SNAPSHOT_MYR * 1e6 * YEAR_DAYS,
        hybrid_changeover_hill: 3.0,
        bs_epsilon: 1e-11,
    };
    let extra = [ExtraForce::J2Jsu];
    let n_steps = (config.t_end / options.dt_days).ceil() as usize;
    let snap_every = (config.snapshot_interval_days / options.dt_days).ceil() as usize;

    let mut track = Track {
        name,
        t_myr: Vec::new(),
        a_au: Vec::new(),
        q_au: Vec::new(),
        i_deg: Vec::new(),
        omega_rad: Vec::new(),
        lost_myr: None,
        varpi0_deg: etno.longitude_of_perihelion() * RAD2DEG,
        e0: etno.e,
        unresolved: 0,
    };
    for step in 0..=n_steps {
        if step > 0 {
            let report = hybrid_step_with_forces(
                &mut bodies,
                &mut particles,
                &mut active,
                options.dt_days,
                &config,
                &extra,
            );
            track.unresolved += report.unresolved.len();
        }
        if step % snap_every != 0 {
            continue;
        }
        let t = step as f64 * options.dt_days / YEAR_DAYS / 1e6;
        if !active[0] {
            track.lost_myr.get_or_insert(t);
            break;
        }
        let el = cartesian_to_elements(&particles[0], GM_SUN);
        if el.e >= 1.0 || el.a <= 0.0 {
            track.lost_myr.get_or_insert(t);
            break;
        }
        track.t_myr.push(t);
        track.a_au.push(el.a);
        track.q_au.push(el.a * (1.0 - el.e));
        track.i_deg.push(el.i * RAD2DEG);
        track.omega_rad.push(el.omega);
    }
    track
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn extracted_default_preserves_vn112_borderline_diagnostic() {
        let t = integrate("2004 VN112", &RunOptions::default());
        // Own-output regression, NOT the paper's instability criterion.
        assert!((t.excursion() - 0.04911992983258548).abs() < 1e-10);
        assert!(t.unstable_myr().is_none());
        assert_eq!(t.unresolved, 0);
    }
}
