//! Random draws for one simulated flyby (Sect. 2.2 of the paper): the
//! flyby star's mass (Salpeter IMF) and speed (Eq. 3), its trajectory
//! (isotropic, aimed within 1 kAU of the Sun), and Planet 9's orbit (the
//! Brown & Batygin 2016 mass–a–e relations of step 2).
//!
//! The stellar population is a [`Population`]: a speed law from the chi
//! family (Rayleigh = 2 degrees of freedom, Maxwell = 3, and each extra
//! degree of freedom is one more power of v, i.e. flux weighting) and the
//! Salpeter mass limits. The paper states only "Rayleigh, σ = 21" and
//! "Salpeter"; [`Population::STATED`] (the headline), and the inferred
//! [`Population::CAPPED_1MSUN`] and [`Population::TABLE1_SPEED`] are the
//! readings compared in the crate docs.

use nalgebra::Vector3;
use p9_core::constants::{DEG2RAD, KMS_TO_AUDAY, TWO_PI};
use p9_core::types::{true_to_mean_anomaly, OrbitalElements, StateVector};
use rand::Rng;

use crate::{
    B_MAX_AU, IMF_M_MAX_CAPPED, IMF_M_MAX_WIDE, IMF_M_MIN, RAYLEIGH_SIGMA_KMS, SALPETER_SLOPE,
    START_DISTANCE_AU, TABLE1_RAYLEIGH_SIGMA_KMS,
};

/// The flyby stars' mass and speed distributions.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Population {
    /// Scale σ of the speed law (km/s).
    pub sigma_kms: f64,
    /// Degrees of freedom ν of the chi speed law, f(v) ∝ v^(ν−1) e^(−v²/2σ²):
    /// 2 is the paper's Rayleigh (Eq. 3), 3 a Maxwellian, ν + 1 the
    /// flux-weighted (v f(v)) version of ν.
    pub speed_dof: u32,
    /// Salpeter lower mass limit (M☉).
    pub m_min: f64,
    /// Salpeter upper mass limit (M☉).
    pub m_max: f64,
}

impl Population {
    /// The paper's stated population, used for the headline numbers:
    /// Rayleigh σ = 21 km/s (Eq. 3) and a Salpeter IMF. The paper gives no
    /// mass limits; 0.1–10 M☉ is our assumption. Its ejection rate is
    /// 2.75× the published one.
    pub const STATED: Population = Population {
        sigma_kms: RAYLEIGH_SIGMA_KMS,
        speed_dof: 2,
        m_min: IMF_M_MIN,
        m_max: IMF_M_MAX_WIDE,
    };

    /// INFERRED, not stated by the paper, and chosen after seeing the
    /// statistics: the stated population with the Salpeter IMF cut at
    /// 1 M☉ ([`IMF_M_MAX_CAPPED`]) instead of the assumed 10 M☉. It would
    /// come close to the published rates (1.2×) and reproduces several
    /// published ratios, so a cap near 1 M☉ is what the paper's numbers
    /// imply; nothing in the text supports it.
    pub const CAPPED_1MSUN: Population = Population {
        sigma_kms: RAYLEIGH_SIGMA_KMS,
        speed_dof: 2,
        m_min: IMF_M_MIN,
        m_max: IMF_M_MAX_CAPPED,
    };

    /// The stated Salpeter 0.1–10 M☉ with a Rayleigh rescaled to the mean
    /// speed that Table 1 implies (50.6 km/s, σ = 40.37 km/s) instead of
    /// the stated σ = 21 km/s: the alternative reading.
    pub const TABLE1_SPEED: Population = Population {
        sigma_kms: TABLE1_RAYLEIGH_SIGMA_KMS,
        speed_dof: 2,
        m_min: IMF_M_MIN,
        m_max: IMF_M_MAX_WIDE,
    };

    /// One draw from the Salpeter IMF dN/dM ∝ M^-2.35 on [m_min, m_max]
    /// (solar masses), by inverting the CDF.
    pub fn sample_mass<R: Rng>(&self, rng: &mut R) -> f64 {
        let k = 1.0 - SALPETER_SLOPE;
        let lo = self.m_min.powf(k);
        let hi = self.m_max.powf(k);
        let u: f64 = rng.gen();
        (lo + u * (hi - lo)).powf(1.0 / k)
    }

    /// `<M^p>` of the truncated Salpeter IMF, in closed form.
    pub fn mass_moment(&self, p: f64) -> f64 {
        let pow_int = |k: f64| {
            if k.abs() < 1e-12 {
                (self.m_max / self.m_min).ln()
            } else {
                (self.m_max.powf(k) - self.m_min.powf(k)) / k
            }
        };
        pow_int(p + 1.0 - SALPETER_SLOPE) / pow_int(1.0 - SALPETER_SLOPE)
    }

    /// One speed draw (km/s): σ times the norm of ν unit normal deviates.
    pub fn sample_speed<R: Rng>(&self, rng: &mut R) -> f64 {
        let mut s2 = 0.0;
        let mut k = 0;
        while k < self.speed_dof {
            let (u1, u2): (f64, f64) = (rng.gen(), rng.gen());
            let r2 = -2.0 * (1.0 - u1).ln();
            let (s, c) = (TWO_PI * u2).sin_cos();
            s2 += r2 * c * c;
            if k + 1 < self.speed_dof {
                s2 += r2 * s * s;
            }
            k += 2;
        }
        self.sigma_kms * s2.sqrt()
    }

    /// `<v^p>` of the chi speed law (km/s)^p:
    /// σ^p 2^(p/2) Γ((ν+p)/2) / Γ(ν/2), for integer p > −ν.
    pub fn speed_moment(&self, p: i32) -> f64 {
        let nu = self.speed_dof as i32;
        self.sigma_kms.powi(p) * 2f64.powf(0.5 * p as f64) * gamma_half(nu + p) / gamma_half(nu)
    }
}

/// Γ(n/2) for a positive integer n, by recursion from Γ(1/2) = √π and Γ(1) = 1.
fn gamma_half(n: i32) -> f64 {
    assert!(n > 0, "Γ(n/2) needs n > 0");
    let mut g = if n % 2 == 0 {
        1.0
    } else {
        std::f64::consts::PI.sqrt()
    };
    let mut m = 2 - n % 2;
    while m < n {
        g *= 0.5 * m as f64;
        m += 2;
    }
    g
}

/// Planet 9 as drawn in step 2 of Sect. 2.2.
#[derive(Debug, Clone, Copy)]
pub struct P9Draw {
    /// Mass (Earth masses), uniform on [5, 20].
    pub mass_earth: f64,
    /// Heliocentric elements at the start of the run (t = 0).
    pub elements: OrbitalElements,
}

/// Draw Planet 9: M9 ~ U[5, 20] M⊕; a9 ~ U[200 + 30 M9, 600 + 20 M9] AU;
/// e9 = 0.75 − ((250 + 20 M9)/a9)^8, redrawing (M9, a9) when e9 < 0;
/// i ~ N(30°, 1°); ω ~ U[120°, 160°]; true longitude ~ U[0°, 360°].
/// The node is not given; it is drawn uniformly (the flyby directions are
/// isotropic, so only the orbit's shape and phase matter).
pub fn sample_p9<R: Rng>(rng: &mut R) -> P9Draw {
    let (mass_earth, a, e) = loop {
        let m: f64 = rng.gen_range(5.0..20.0);
        let a: f64 = rng.gen_range((200.0 + 30.0 * m)..(600.0 + 20.0 * m));
        let e = 0.75 - ((250.0 + 20.0 * m) / a).powi(8);
        if e >= 0.0 {
            break (m, a, e);
        }
    };
    // Box–Muller for the inclination.
    let (u1, u2): (f64, f64) = (rng.gen(), rng.gen());
    let gauss = (-2.0 * (1.0 - u1).ln()).sqrt() * (TWO_PI * u2).cos();
    let i = (30.0 + gauss) * DEG2RAD;
    let omega = rng.gen_range(120.0..160.0) * DEG2RAD;
    let node = rng.gen_range(0.0..TWO_PI);
    let true_longitude = rng.gen_range(0.0..TWO_PI);
    let nu = (true_longitude - node - omega).rem_euclid(TWO_PI);
    let elements = OrbitalElements {
        a,
        e,
        i,
        omega_big: node,
        omega,
        mean_anomaly: true_to_mean_anomaly(e, nu),
    };
    P9Draw {
        mass_earth,
        elements,
    }
}

/// The flyby star as generated in step 3 of Sect. 2.2.
#[derive(Debug, Clone, Copy)]
pub struct FlybyDraw {
    /// Mass (solar masses).
    pub mass_solar: f64,
    /// Speed at the start distance (km/s).
    pub speed_kms: f64,
    /// Straight-line impact parameter relative to the Sun (AU).
    pub impact_parameter_au: f64,
    /// Star position and velocity relative to the Sun at the start
    /// (AU, AU/day).
    pub initial: StateVector,
}

/// Draw the flyby: mass and speed from `pop`, a random direction of motion
/// (isotropic), an aim point uniform in area over the disc of radius
/// [`B_MAX_AU`] about the Sun perpendicular to it, and a start point
/// [`START_DISTANCE_AU`] from the Sun on the inbound straight line through
/// that aim point.
pub fn sample_flyby<R: Rng>(rng: &mut R, pop: &Population) -> FlybyDraw {
    let mass_solar = pop.sample_mass(rng);
    let speed_kms = pop.sample_speed(rng);
    let cos_t: f64 = rng.gen_range(-1.0..1.0);
    let phi = rng.gen_range(0.0..TWO_PI);
    let sin_t = (1.0 - cos_t * cos_t).sqrt();
    let dir = Vector3::new(sin_t * phi.cos(), sin_t * phi.sin(), cos_t);
    // Orthonormal basis perpendicular to the direction of motion.
    let helper = if dir.x.abs() < 0.9 {
        Vector3::x()
    } else {
        Vector3::y()
    };
    let e1 = dir.cross(&helper).normalize();
    let e2 = dir.cross(&e1);
    let b = B_MAX_AU * rng.gen::<f64>().sqrt();
    let psi = rng.gen_range(0.0..TWO_PI);
    let aim = b * (psi.cos() * e1 + psi.sin() * e2);
    let along = (START_DISTANCE_AU * START_DISTANCE_AU - b * b).sqrt();
    let pos = aim - along * dir;
    let vel = speed_kms * KMS_TO_AUDAY * dir;
    FlybyDraw {
        mass_solar,
        speed_kms,
        impact_parameter_au: b,
        initial: StateVector::new(pos, vel),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    #[test]
    fn samplers_match_their_moments() {
        let mut rng = StdRng::seed_from_u64(1);
        let n = 200_000;
        for dof in [2, 3, 4] {
            let pop = Population {
                speed_dof: dof,
                ..Population::STATED
            };
            let (mut m, mut v, mut v2) = (0.0, 0.0, 0.0);
            for _ in 0..n {
                m += pop.sample_mass(&mut rng);
                let s = pop.sample_speed(&mut rng);
                v += s;
                v2 += s * s;
            }
            let (m, v, v2) = (m / n as f64, v / n as f64, v2 / n as f64);
            assert!((m / pop.mass_moment(1.0) - 1.0).abs() < 0.01, "<M> {m}");
            assert!(
                (v / pop.speed_moment(1) - 1.0).abs() < 0.01,
                "ν={dof} <v> {v}"
            );
            assert!(
                (v2 / pop.speed_moment(2) - 1.0).abs() < 0.01,
                "ν={dof} <v²>"
            );
        }
    }

    #[test]
    fn chi_moments_have_their_closed_forms() {
        let s = RAYLEIGH_SIGMA_KMS;
        let pi = std::f64::consts::PI;
        let ray = Population::STATED;
        assert!((ray.speed_moment(1) - s * (pi / 2.0).sqrt()).abs() < 1e-9);
        assert!((ray.speed_moment(-1) - (pi / 2.0).sqrt() / s).abs() < 1e-12);
        let max = Population {
            speed_dof: 3,
            ..ray
        };
        assert!((max.speed_moment(1) - 2.0 * s * (2.0 / pi).sqrt()).abs() < 1e-9);
        assert!((max.speed_moment(2) - 3.0 * s * s).abs() < 1e-9);
    }

    #[test]
    fn p9_draws_follow_section_2_2() {
        let mut rng = StdRng::seed_from_u64(2);
        for _ in 0..10_000 {
            let p = sample_p9(&mut rng);
            let m = p.mass_earth;
            assert!((5.0..20.0).contains(&m));
            let a = p.elements.a;
            assert!(a >= 200.0 + 30.0 * m && a < 600.0 + 20.0 * m);
            assert!((0.0..0.75).contains(&p.elements.e));
            let w = p.elements.omega.to_degrees();
            assert!((120.0..160.0).contains(&w));
        }
    }

    #[test]
    fn flybys_start_at_5000_au_aimed_inside_1000_au() {
        let mut rng = StdRng::seed_from_u64(3);
        for _ in 0..1000 {
            let f = sample_flyby(&mut rng, &Population::STATED);
            let r = f.initial.pos;
            assert!((r.norm() - START_DISTANCE_AU).abs() < 1e-6);
            let u = f.initial.vel.normalize();
            let b = (r - r.dot(&u) * u).norm();
            assert!((b - f.impact_parameter_au).abs() < 1e-6 && b <= B_MAX_AU);
            assert!(r.dot(&u) < 0.0, "star must be inbound");
        }
    }
}
