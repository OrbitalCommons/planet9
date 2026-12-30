//! The flyby experiment of Sect. 2.2, as a restricted problem.
//!
//! The Sun–star relative motion is the exact two-body hyperbola, advanced
//! with [`kepler_drift`] under μ = GM☉(1 + M⋆). Planet 9 and the known
//! planets are massless tracers in the heliocentric frame, integrated with a
//! drift–kick–drift splitting: an exact Kepler drift about the Sun, and a
//! kick from the star's direct pull plus the indirect term (the star's pull
//! on the Sun), [`perturbation_acceleration`]. The step is adaptive, a
//! fraction [`STEP_ETA`] of the shortest of the tracer–star and Sun–star
//! crossing and free-fall times and of the tracer's orbital period.
//!
//! The known planets only decide whether an ejection is clean or messy, so
//! they are integrated only in runs where Planet 9 is ejected.

use nalgebra::Vector3;
use p9_core::constants::{AU_KM, DAY_S, GM_SUN, TWO_PI, YEAR_DAYS};
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::integrator::kepler_step::kepler_drift;
use p9_core::integrator::kick::perturbation_acceleration;
use p9_core::types::{cartesian_to_elements, elements_to_cartesian, OrbitalElements, StateVector};
use rand::rngs::StdRng;
use rand::SeedableRng;
use rayon::prelude::*;

use crate::sampling::{sample_flyby, sample_p9, FlybyDraw, P9Draw};
use crate::{
    DE_MESSY, FLYBY_DURATION_YR, P9_SETTLE_YR, PLUTO_J2000, ROOT_TWO_MINUS_ONE, SUN_KICK_MS,
};

/// Step-size fraction of the local crossing / free-fall times and of the
/// tracer's orbital period. The ensemble statistics are unchanged between
/// 0.03 and 0.003 (identical classifications of 20,000 runs), so 0.02
/// leaves margin.
pub const STEP_ETA: f64 = 0.02;

/// What one tracer did during the flyby.
#[derive(Debug, Clone, Copy)]
pub struct TracerTrack {
    /// Heliocentric state at the end of the run.
    pub final_state: StateVector,
    /// Closest tracer–star distance seen (AU).
    pub min_star_distance_au: f64,
}

/// Integrate one massless tracer from heliocentric `init` through the
/// flyby (star starting at `flyby.initial` relative to the Sun) for
/// `t_end` days, with step fraction `eta`.
pub fn integrate_tracer(init: StateVector, flyby: &FlybyDraw, t_end: f64, eta: f64) -> TracerTrack {
    let gm_star = GM_SUN * flyby.mass_solar;
    let mu_rel = GM_SUN * (1.0 + flyby.mass_solar);
    let star_at = |t: f64| kepler_drift(&flyby.initial, t, mu_rel);

    let mut x = init;
    let mut star = flyby.initial;
    let mut t = 0.0;
    let mut min_d = (x.pos - star.pos).norm();
    while t < t_end {
        let d_vec = x.pos - star.pos;
        let d = d_vec.norm();
        let v_rel = (x.vel - star.vel).norm().max(1e-12);
        let rs = star.pos.norm();
        let vs = star.vel.norm().max(1e-12);
        let mut dt = (d / v_rel)
            .min((d.powi(3) / gm_star).sqrt())
            .min(rs / vs)
            .min((rs.powi(3) / mu_rel).sqrt())
            * eta;
        let r = x.pos.norm();
        let energy = 0.5 * x.vel.norm_squared() - GM_SUN / r;
        if energy < 0.0 {
            let a = -GM_SUN / (2.0 * energy);
            let period = TWO_PI * (a.powi(3) / GM_SUN).sqrt();
            dt = dt.min(period * eta);
        }
        dt = dt.min(t_end - t);

        x = kepler_drift(&x, 0.5 * dt, GM_SUN);
        let star_mid = star_at(t + 0.5 * dt);
        let acc: Vector3<f64> = perturbation_acceleration(&x.pos, &star_mid.pos, gm_star);
        x.vel += acc * dt;
        x = kepler_drift(&x, 0.5 * dt, GM_SUN);
        t += dt;
        star = star_at(t);

        min_d = min_d.min((x.pos - star.pos).norm());
    }
    TracerTrack {
        final_state: x,
        min_star_distance_au: min_d,
    }
}

/// Classification of one run (Table 3).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Outcome {
    /// Planet 9 still bound to the Sun.
    NoEjection,
    /// Clean, flyby passed through the Eq. 6 danger cross section.
    P9Ejection,
    /// Clean, missed the cross section, Sun's final velocity > 200 m/s.
    SolarEjection,
    /// Clean, missed the cross section, Sun's final velocity < 200 m/s.
    HybridEjection,
    /// Some known planet changed eccentricity by ≥ 0.05.
    Messy,
}

/// Everything recorded about one run.
#[derive(Debug, Clone, Copy)]
pub struct RunRecord {
    pub p9: P9Draw,
    pub flyby: FlybyDraw,
    pub outcome: Outcome,
    /// Whether the flyby passed inside the Eq. 6 impact parameter of P9.
    pub in_cross_section: bool,
    /// Closest approach of the star to Planet 9 (AU).
    pub min_dist_p9_au: f64,
    /// Closest approach of the star to the Sun (AU).
    pub min_dist_sun_au: f64,
    /// The Sun's speed at the end, in the frame where it started at rest (m/s).
    pub sun_final_speed_ms: f64,
    /// Largest |Δe| among Jupiter … Pluto (only computed when P9 is ejected).
    pub max_planet_de: f64,
}

/// Closest approach of the Sun–star hyperbola within [0, t_end] (AU).
fn sun_closest_approach(flyby: &FlybyDraw, t_end: f64) -> f64 {
    let mu = GM_SUN * (1.0 + flyby.mass_solar);
    let s = &flyby.initial;
    let h = s.pos.cross(&s.vel);
    let e_vec = s.vel.cross(&h) / mu - s.pos / s.pos.norm();
    let e = e_vec.norm();
    let p = h.norm_squared() / mu;
    let q = p / (1.0 + e);
    // If the pericentre passage is reached within the window, it is q;
    // otherwise it is the end-point distance (the star is still inbound).
    let end = kepler_drift(s, t_end, mu);
    if end.pos.dot(&end.vel) > 0.0 {
        q
    } else {
        end.pos.norm()
    }
}

/// The Eq. 6 impact parameter for ejection, b = 2GM⋆ / ((√2 − 1) v_orb v∞),
/// with v_orb the circular speed at Planet 9's semi-major axis (AU).
pub fn ejection_impact_parameter_au(mass_solar: f64, a_au: f64, v_inf_au_day: f64) -> f64 {
    let v_orb = (GM_SUN / a_au).sqrt();
    2.0 * GM_SUN * mass_solar / (ROOT_TWO_MINUS_ONE * v_orb * v_inf_au_day)
}

/// The known bodies checked for a messy outcome: Jupiter, Saturn, Uranus,
/// Neptune (DE440 J2000 states) and Pluto (J2000 mean elements).
pub fn known_bodies() -> Vec<StateVector> {
    let mut v: Vec<StateVector> = giant_planets_j2000().iter().map(|b| b.state).collect();
    let pluto = OrbitalElements {
        a: PLUTO_J2000[0],
        e: PLUTO_J2000[1],
        i: PLUTO_J2000[2].to_radians(),
        omega_big: PLUTO_J2000[3].to_radians(),
        omega: PLUTO_J2000[4].to_radians(),
        mean_anomaly: PLUTO_J2000[5].to_radians(),
    };
    v.push(elements_to_cartesian(&pluto, GM_SUN));
    v
}

/// Simulate one random flyby (steps 1–5 of Sect. 2.2).
pub fn run_one(seed: u64, index: u64) -> RunRecord {
    let mut rng = StdRng::seed_from_u64(seed ^ index.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let p9 = sample_p9(&mut rng);
    let flyby = sample_flyby(&mut rng);
    let t_end = FLYBY_DURATION_YR * YEAR_DAYS;

    // Planet 9 coasts for the 15 kyr before the star is generated.
    let p9_start = kepler_drift(
        &elements_to_cartesian(&p9.elements, GM_SUN),
        P9_SETTLE_YR * YEAR_DAYS,
        GM_SUN,
    );
    let track = integrate_tracer(p9_start, &flyby, t_end, STEP_ETA);
    let e_final = cartesian_to_elements(&track.final_state, GM_SUN).e;
    let ejected = e_final > 1.0;

    let b_crit =
        ejection_impact_parameter_au(flyby.mass_solar, p9.elements.a, flyby.initial.vel.norm());
    let in_cross_section = track.min_star_distance_au < b_crit;

    let mu_rel = GM_SUN * (1.0 + flyby.mass_solar);
    let star_end = kepler_drift(&flyby.initial, t_end, mu_rel);
    let frac = flyby.mass_solar / (1.0 + flyby.mass_solar);
    let sun_final_speed_ms =
        frac * (star_end.vel - flyby.initial.vel).norm() * AU_KM * 1000.0 / DAY_S;

    let mut max_planet_de = 0.0_f64;
    let outcome = if !ejected {
        Outcome::NoEjection
    } else {
        for body in known_bodies() {
            let e0 = cartesian_to_elements(&body, GM_SUN).e;
            let end = integrate_tracer(body, &flyby, t_end, STEP_ETA);
            let e1 = cartesian_to_elements(&end.final_state, GM_SUN).e;
            max_planet_de = max_planet_de.max((e1 - e0).abs());
        }
        if max_planet_de >= DE_MESSY {
            Outcome::Messy
        } else if in_cross_section {
            Outcome::P9Ejection
        } else if sun_final_speed_ms > SUN_KICK_MS {
            Outcome::SolarEjection
        } else {
            Outcome::HybridEjection
        }
    };

    RunRecord {
        p9,
        flyby,
        outcome,
        in_cross_section,
        min_dist_p9_au: track.min_star_distance_au,
        min_dist_sun_au: sun_closest_approach(&flyby, t_end),
        sun_final_speed_ms,
        max_planet_de,
    }
}

/// Counts over an ensemble of runs (Sect. 3, Tables 2 and 3).
#[derive(Debug, Clone, Copy, Default)]
pub struct EnsembleSummary {
    pub n_runs: usize,
    pub n_clean: usize,
    pub n_messy: usize,
    pub n_p9: usize,
    pub n_solar: usize,
    pub n_hybrid: usize,
    /// Non-messy runs inside the cross section that did not eject P9.
    pub n_cross_no_impact: usize,
    /// Messy runs where the star came closer to the Sun than to Planet 9.
    pub n_messy_closer_to_sun: usize,
    /// Messy runs where the star never came within 200 AU of Planet 9.
    pub n_messy_beyond_200: usize,
    /// Clean runs with both of the above.
    pub n_clean_sunward_and_beyond_200: usize,
}

impl EnsembleSummary {
    pub fn n_ejected(&self) -> usize {
        self.n_clean + self.n_messy
    }
    /// Fraction of flybys within 1 kAU that eject Planet 9 (paper: 0.262%).
    pub fn ejection_rate(&self) -> f64 {
        self.n_ejected() as f64 / self.n_runs as f64
    }
    /// Fraction that eject it cleanly (paper: 0.176%).
    pub fn clean_rate(&self) -> f64 {
        self.n_clean as f64 / self.n_runs as f64
    }
    /// Messy share of all ejections (paper: 32.9%).
    pub fn messy_fraction(&self) -> f64 {
        self.n_messy as f64 / self.n_ejected() as f64
    }
    /// Shares of the clean ejections: (P9, Solar, Hybrid) (paper: 59.4,
    /// 32.3, 8.4%).
    pub fn subtype_fractions(&self) -> (f64, f64, f64) {
        let c = self.n_clean as f64;
        (
            self.n_p9 as f64 / c,
            self.n_solar as f64 / c,
            self.n_hybrid as f64 / c,
        )
    }
    /// Fraction of (non-messy) flybys through the cross section that end
    /// in a clean ejection (paper: 22.3%, Table 2).
    pub fn cross_section_success(&self) -> f64 {
        self.n_p9 as f64 / (self.n_p9 + self.n_cross_no_impact) as f64
    }
}

/// Run `n` flybys in parallel and tally them.
pub fn run_ensemble(n: usize, seed: u64) -> EnsembleSummary {
    (0..n as u64)
        .into_par_iter()
        .map(|i| run_one(seed, i))
        .fold(EnsembleSummary::default, |mut s, r| {
            tally(&mut s, &r);
            s
        })
        .reduce(EnsembleSummary::default, |a, b| EnsembleSummary {
            n_runs: a.n_runs + b.n_runs,
            n_clean: a.n_clean + b.n_clean,
            n_messy: a.n_messy + b.n_messy,
            n_p9: a.n_p9 + b.n_p9,
            n_solar: a.n_solar + b.n_solar,
            n_hybrid: a.n_hybrid + b.n_hybrid,
            n_cross_no_impact: a.n_cross_no_impact + b.n_cross_no_impact,
            n_messy_closer_to_sun: a.n_messy_closer_to_sun + b.n_messy_closer_to_sun,
            n_messy_beyond_200: a.n_messy_beyond_200 + b.n_messy_beyond_200,
            n_clean_sunward_and_beyond_200: a.n_clean_sunward_and_beyond_200
                + b.n_clean_sunward_and_beyond_200,
        })
}

fn tally(s: &mut EnsembleSummary, r: &RunRecord) {
    s.n_runs += 1;
    let sunward = r.min_dist_sun_au < r.min_dist_p9_au;
    let beyond = r.min_dist_p9_au > 200.0;
    match r.outcome {
        Outcome::NoEjection => {
            if r.in_cross_section {
                s.n_cross_no_impact += 1;
            }
        }
        Outcome::Messy => {
            s.n_messy += 1;
            s.n_messy_closer_to_sun += sunward as usize;
            s.n_messy_beyond_200 += beyond as usize;
        }
        clean => {
            s.n_clean += 1;
            s.n_clean_sunward_and_beyond_200 += (sunward && beyond) as usize;
            match clean {
                Outcome::P9Ejection => s.n_p9 += 1,
                Outcome::SolarEjection => s.n_solar += 1,
                _ => s.n_hybrid += 1,
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use p9_core::constants::KMS_TO_AUDAY;

    fn flyby(mass_solar: f64, speed_kms: f64, b_au: f64) -> FlybyDraw {
        let along = (5000.0_f64.powi(2) - b_au * b_au).sqrt();
        FlybyDraw {
            mass_solar,
            speed_kms,
            impact_parameter_au: b_au,
            initial: StateVector::new(
                Vector3::new(-along, b_au, 0.0),
                Vector3::new(speed_kms * KMS_TO_AUDAY, 0.0, 0.0),
            ),
        }
    }

    fn p9_state() -> StateVector {
        let el = OrbitalElements {
            a: 500.0,
            e: 0.25,
            i: 0.3,
            omega_big: 0.0,
            omega: 2.0,
            mean_anomaly: 3.0,
        };
        elements_to_cartesian(&el, GM_SUN)
    }

    #[test]
    fn negligible_star_leaves_the_orbit_alone() {
        let f = flyby(1e-9, 20.0, 300.0);
        let t_end = 45_000.0 * YEAR_DAYS;
        let end = integrate_tracer(p9_state(), &f, t_end, STEP_ETA);
        let e0 = cartesian_to_elements(&p9_state(), GM_SUN);
        let e1 = cartesian_to_elements(&end.final_state, GM_SUN);
        assert!((e1.a - e0.a).abs() < 1e-6 * e0.a);
        assert!((e1.e - e0.e).abs() < 1e-8);
    }

    #[test]
    fn strong_encounter_is_step_converged() {
        // A 1 M☉ star at 8 km/s aimed 150 AU from the Sun, through the
        // region Planet 9 occupies: the outcome must not depend on the step.
        let f = flyby(1.0, 8.0, 150.0);
        let t_end = 45_000.0 * YEAR_DAYS;
        let a = integrate_tracer(p9_state(), &f, t_end, STEP_ETA);
        let b = integrate_tracer(p9_state(), &f, t_end, STEP_ETA / 4.0);
        let ea = cartesian_to_elements(&a.final_state, GM_SUN);
        let eb = cartesian_to_elements(&b.final_state, GM_SUN);
        assert!((ea.e - eb.e).abs() < 1e-3 * eb.e, "e {} vs {}", ea.e, eb.e);
        assert!(
            (ea.a - eb.a).abs() < 1e-3 * eb.a.abs(),
            "a {} vs {}",
            ea.a,
            eb.a
        );
    }

    #[test]
    fn sun_closest_approach_matches_impact_parameter_for_fast_light_star() {
        // Focusing is negligible for 0.1 M☉ at 40 km/s: q ≈ b.
        let f = flyby(0.1, 40.0, 600.0);
        let q = sun_closest_approach(&f, 45_000.0 * YEAR_DAYS);
        assert!((q - 600.0).abs() < 1.0, "q = {q}");
    }
}
