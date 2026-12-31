//! The known planets as the paper integrates them: Jupiter, Saturn, Uranus,
//! Neptune and Pluto as massive bodies with their mutual gravity (rebound
//! runs, Sect. 2.2), perturbed by the flyby star, and compared at 60 kyr
//! with a run that has neither Planet 9 nor the flyby (step 4).
//!
//! The planets are advanced with the p9-core democratic-heliocentric
//! Wisdom–Holman map ([`WhmIntegrator`]); the star's pull (direct plus the
//! indirect term from its pull on the Sun) is applied as a half-kick on
//! each side of every map step. The step is [`PLANET_DT_DAYS`] (Jupiter's
//! period / 43) and shrinks to a fraction [`PLANET_ETA`] of the star's
//! crossing and free-fall times about the Sun and each planet while the
//! star is close.
//!
//! The Pluto–Neptune 3:2 resonance test of steps 4–5 uses the resonant
//! argument φ = 3λ_Pluto − 2λ_Neptune − ϖ_Pluto, which librates about 180°
//! in the unperturbed run; it is called broken when |φ| comes within
//! [`CIRCULATION_DEG`] of 0° during the last [`RESONANCE_WINDOW_YR`].

use std::sync::OnceLock;

use nalgebra::Vector3;
use p9_core::constants::{GM_PLUTO, GM_SUN, TWO_PI, YEAR_DAYS};
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::integrator::kepler_step::kepler_drift;
use p9_core::integrator::kick::perturbation_acceleration;
use p9_core::integrator::whm::WhmIntegrator;
use p9_core::types::{cartesian_to_elements, MassiveBody, OrbitalElements, SimConfig, StateVector};

use crate::sampling::FlybyDraw;
use crate::{FLYBY_DURATION_YR, P9_SETTLE_YR, PLUTO_J2000};

/// Base step of the planetary map (days): Jupiter's period / 43.
pub const PLANET_DT_DAYS: f64 = 100.0;
/// Step fraction of the star's crossing / free-fall times while it is close.
pub const PLANET_ETA: f64 = 0.02;
/// |φ| below this (degrees) means the 3:2 resonant argument circulates.
pub const CIRCULATION_DEG: f64 = 10.0;
/// The resonance is judged over the last this-many years of the run (one
/// ~20 kyr libration period), after the star has gone: during a close
/// passage the osculating φ can swing through 0° transiently.
pub const RESONANCE_WINDOW_YR: f64 = 20_000.0;
/// Number of known bodies (Jupiter, Saturn, Uranus, Neptune, Pluto).
pub const N_KNOWN: usize = 5;
const NEPTUNE: usize = 3;
const PLUTO: usize = 4;

/// Jupiter–Neptune (DE440 J2000 heliocentric states) and the Pluto system
/// barycentre (Horizons J2000 state, [`PLUTO_J2000`]) as massive bodies.
pub fn known_planets_j2000() -> Vec<MassiveBody> {
    let mut bodies = giant_planets_j2000();
    let p = PLUTO_J2000;
    bodies.push(MassiveBody {
        name: "Pluto".to_string(),
        gm: GM_PLUTO,
        mass: GM_PLUTO / GM_SUN,
        state: StateVector::new(
            Vector3::new(p[0], p[1], p[2]),
            Vector3::new(p[3], p[4], p[5]),
        ),
        radius_au: 1188.3 / 1.495_978_707e8,
    });
    bodies
}

/// Heliocentric osculating elements of a body.
fn elements(b: &MassiveBody) -> OrbitalElements {
    cartesian_to_elements(&b.state, GM_SUN + b.gm)
}

/// The Pluto–Neptune 3:2 resonant argument φ (degrees, in (−180, 180]).
pub fn resonant_argument_deg(bodies: &[MassiveBody]) -> f64 {
    let lam = |el: &OrbitalElements| el.omega_big + el.omega + el.mean_anomaly;
    let n = elements(&bodies[NEPTUNE]);
    let p = elements(&bodies[PLUTO]);
    let phi = 3.0 * lam(&p) - 2.0 * lam(&n) - (p.omega_big + p.omega);
    let wrapped = (phi + std::f64::consts::PI).rem_euclid(TWO_PI) - std::f64::consts::PI;
    wrapped.to_degrees()
}

/// The flyby star and the time (days) at which it is at `initial`.
#[derive(Clone, Copy)]
struct Star<'a> {
    flyby: &'a FlybyDraw,
    t0: f64,
}

impl Star<'_> {
    fn gm(&self) -> f64 {
        GM_SUN * self.flyby.mass_solar
    }
    fn at(&self, t: f64) -> StateVector {
        let mu = GM_SUN * (1.0 + self.flyby.mass_solar);
        kepler_drift(&self.flyby.initial, t - self.t0, mu)
    }
}

/// Advance `bodies` from `t` to `t_end` (days) with base step `dt_base`
/// and close-star step fraction `eta`. Returns the smallest |φ| (degrees)
/// seen at or after `phi_from`.
fn advance(
    bodies: &mut [MassiveBody],
    mut t: f64,
    t_end: f64,
    star: Option<Star>,
    phi_from: f64,
    dt_base: f64,
    eta: f64,
) -> f64 {
    let whm = WhmIntegrator {
        parallel: false,
        extra_forces: Vec::new(),
    };
    let config = SimConfig::standard_4gyr();
    let mut min_phi = f64::INFINITY;
    let kick = |bodies: &mut [MassiveBody], s: &StateVector, gm: f64, h: f64| {
        for b in bodies.iter_mut() {
            b.state.vel += perturbation_acceleration(&b.state.pos, &s.pos, gm) * h;
        }
    };
    let mut star_now = star.map(|s| s.at(t));
    while t < t_end {
        let mut dt = dt_base;
        if let (Some(s), Some(x)) = (star, star_now) {
            let mu = GM_SUN * (1.0 + s.flyby.mass_solar);
            let rs = x.pos.norm();
            let mut lim = (rs / x.vel.norm()).min((rs.powi(3) / mu).sqrt());
            for b in bodies.iter() {
                let d = (b.state.pos - x.pos).norm();
                let v = (b.state.vel - x.vel).norm().max(1e-12);
                lim = lim.min(d / v).min((d.powi(3) / s.gm()).sqrt());
            }
            dt = dt.min(eta * lim);
        }
        dt = dt.min(t_end - t);
        if let (Some(s), Some(x)) = (star, star_now) {
            kick(bodies, &x, s.gm(), 0.5 * dt);
        }
        whm.step(bodies, &mut [], &mut [], dt, &config);
        t += dt;
        if let Some(s) = star {
            let x = s.at(t);
            kick(bodies, &x, s.gm(), 0.5 * dt);
            star_now = Some(x);
        }
        if t >= phi_from {
            min_phi = min_phi.min(resonant_argument_deg(bodies).abs());
        }
    }
    min_phi
}

/// The unperturbed run of step 1: the known planets alone for 60 kyr.
pub struct Reference {
    /// Planet states when the star is generated (15 kyr).
    pub at_star_start: Vec<MassiveBody>,
    /// Eccentricities at the end of the run (60 kyr).
    pub e_final: [f64; N_KNOWN],
    /// Smallest |φ| over the whole run (degrees); librating if well above 0.
    pub min_abs_phi_deg: f64,
}

/// The unperturbed reference run, computed once.
pub fn reference() -> &'static Reference {
    static R: OnceLock<Reference> = OnceLock::new();
    R.get_or_init(|| {
        let t_star = P9_SETTLE_YR * YEAR_DAYS;
        let t_end = t_star + FLYBY_DURATION_YR * YEAR_DAYS;
        let mut bodies = known_planets_j2000();
        let (dt, eta) = (PLANET_DT_DAYS, PLANET_ETA);
        let phi1 = advance(&mut bodies, 0.0, t_star, None, 0.0, dt, eta);
        let at_star_start = bodies.clone();
        let phi2 = advance(&mut bodies, t_star, t_end, None, 0.0, dt, eta);
        let mut e_final = [0.0; N_KNOWN];
        for (e, b) in e_final.iter_mut().zip(&bodies) {
            *e = elements(b).e;
        }
        Reference {
            at_star_start,
            e_final,
            min_abs_phi_deg: phi1.min(phi2),
        }
    })
}

/// What the flyby did to the known planets.
#[derive(Debug, Clone, Copy)]
pub struct PlanetOutcome {
    /// Largest |e − e_reference| at 60 kyr over Jupiter … Pluto.
    pub max_de: f64,
    /// Smallest |φ| over the last [`RESONANCE_WINDOW_YR`] (degrees).
    pub min_abs_phi_deg: f64,
}

impl PlanetOutcome {
    /// Whether the 3:2 resonant argument circulated after the flyby.
    pub fn resonance_broken(&self) -> bool {
        self.min_abs_phi_deg < CIRCULATION_DEG
    }
}

/// Integrate the known planets with their mutual gravity through `flyby`
/// (generated at 15 kyr, followed to 60 kyr) and compare with the
/// unperturbed run.
pub fn planets_through_flyby(flyby: &FlybyDraw) -> PlanetOutcome {
    through_flyby(flyby, PLANET_DT_DAYS, PLANET_ETA)
}

fn through_flyby(flyby: &FlybyDraw, dt_base: f64, eta: f64) -> PlanetOutcome {
    let r = reference();
    let t_star = P9_SETTLE_YR * YEAR_DAYS;
    let t_end = t_star + FLYBY_DURATION_YR * YEAR_DAYS;
    let mut bodies = r.at_star_start.clone();
    let star = Star { flyby, t0: t_star };
    let phi_from = t_end - RESONANCE_WINDOW_YR * YEAR_DAYS;
    let min_phi = advance(
        &mut bodies,
        t_star,
        t_end,
        Some(star),
        phi_from,
        dt_base,
        eta,
    );
    let max_de = bodies
        .iter()
        .zip(r.e_final)
        .map(|(b, e0)| (elements(b).e - e0).abs())
        .fold(0.0, f64::max);
    PlanetOutcome {
        max_de,
        min_abs_phi_deg: min_phi,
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
                Vector3::new(-along, b_au, 0.3 * b_au),
                Vector3::new(speed_kms * KMS_TO_AUDAY, 0.0, 0.0),
            ),
        }
    }

    #[test]
    fn unperturbed_pluto_librates_and_planets_keep_their_orbits() {
        let r = reference();
        // Pluto's libration amplitude is ~80° about 180°, so |φ| stays
        // far from 0 in the unperturbed run.
        assert!(r.min_abs_phi_deg > 90.0, "min |φ| {}", r.min_abs_phi_deg);
        let e0: Vec<f64> = known_planets_j2000()
            .iter()
            .map(|b| elements(b).e)
            .collect();
        for (k, (e1, e0)) in r.e_final.iter().zip(&e0).enumerate() {
            assert!((e1 - e0).abs() < 0.05, "body {k}: e {e0} -> {e1}");
        }
    }

    #[test]
    fn distant_light_star_changes_nothing() {
        let out = planets_through_flyby(&flyby(0.2, 40.0, 900.0));
        assert!(out.max_de < 1e-3, "Δe {}", out.max_de);
        assert!(!out.resonance_broken());
    }

    #[test]
    fn moderate_passage_is_step_converged() {
        // A 1 M☉ star at 15 km/s aimed 120 AU from the Sun: Δe of the
        // known planets must not depend on the step choice.
        let f = flyby(1.0, 15.0, 120.0);
        let a = through_flyby(&f, PLANET_DT_DAYS, PLANET_ETA);
        let b = through_flyby(&f, 0.5 * PLANET_DT_DAYS, 0.5 * PLANET_ETA);
        assert!(a.max_de > 1e-3, "Δe {}", a.max_de);
        assert!((a.max_de - b.max_de).abs() < 2e-3, "{a:?} vs {b:?}");
    }

    #[test]
    fn deep_solar_passage_is_messy() {
        let out = planets_through_flyby(&flyby(1.0, 10.0, 60.0));
        assert!(out.max_de >= 0.05 || out.resonance_broken(), "{out:?}");
    }
}
