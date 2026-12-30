//! Random draws for one simulated flyby (Sect. 2.2 of the paper): the
//! flyby star's mass (Salpeter IMF) and speed (Rayleigh, Eq. 3), its
//! trajectory (isotropic, aimed within 1 kAU of the Sun), and Planet 9's
//! orbit (the Brown & Batygin 2016 mass–a–e relations of step 2).

use nalgebra::Vector3;
use p9_core::constants::{DEG2RAD, KMS_TO_AUDAY, TWO_PI};
use p9_core::types::{true_to_mean_anomaly, OrbitalElements, StateVector};
use rand::Rng;

use crate::{
    B_MAX_AU, IMF_M_MAX, IMF_M_MIN, RAYLEIGH_SIGMA_KMS, SALPETER_SLOPE, START_DISTANCE_AU,
};

/// One draw from the Salpeter IMF dN/dM ∝ M^-2.35 on
/// [`IMF_M_MIN`, `IMF_M_MAX`] (solar masses), by inverting the CDF.
pub fn sample_salpeter_mass<R: Rng>(rng: &mut R) -> f64 {
    let k = 1.0 - SALPETER_SLOPE; // -1.35
    let lo = IMF_M_MIN.powf(k);
    let hi = IMF_M_MAX.powf(k);
    let u: f64 = rng.gen();
    (lo + u * (hi - lo)).powf(1.0 / k)
}

/// `<M^p>` of the truncated Salpeter IMF, in closed form.
pub fn salpeter_moment(p: f64) -> f64 {
    let pow_int = |k: f64| {
        if k.abs() < 1e-12 {
            (IMF_M_MAX / IMF_M_MIN).ln()
        } else {
            (IMF_M_MAX.powf(k) - IMF_M_MIN.powf(k)) / k
        }
    };
    pow_int(p + 1.0 - SALPETER_SLOPE) / pow_int(1.0 - SALPETER_SLOPE)
}

/// One draw from the Rayleigh distribution f(v) = v/σ² exp(-v²/2σ²)
/// (Eq. 3) with σ = [`RAYLEIGH_SIGMA_KMS`], in km/s.
pub fn sample_rayleigh_speed<R: Rng>(rng: &mut R) -> f64 {
    let u: f64 = rng.gen();
    RAYLEIGH_SIGMA_KMS * (-2.0 * (1.0 - u).ln()).sqrt()
}

/// Mean speed of the Rayleigh distribution, σ√(π/2) (km/s).
pub fn rayleigh_mean_speed() -> f64 {
    RAYLEIGH_SIGMA_KMS * (std::f64::consts::PI / 2.0).sqrt()
}

/// Mean inverse speed of the Rayleigh distribution, √(π/2)/σ (s/km).
pub fn rayleigh_mean_inverse_speed() -> f64 {
    (std::f64::consts::PI / 2.0).sqrt() / RAYLEIGH_SIGMA_KMS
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

/// Draw the flyby: a random direction of motion (isotropic), an aim point
/// uniform in area over the disc of radius [`B_MAX_AU`] about the Sun
/// perpendicular to it, and a start point [`START_DISTANCE_AU`] from the Sun
/// on the inbound straight line through that aim point.
pub fn sample_flyby<R: Rng>(rng: &mut R) -> FlybyDraw {
    let mass_solar = sample_salpeter_mass(rng);
    let speed_kms = sample_rayleigh_speed(rng);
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
        let (mut m, mut v) = (0.0, 0.0);
        for _ in 0..n {
            m += sample_salpeter_mass(&mut rng);
            v += sample_rayleigh_speed(&mut rng);
        }
        let (m, v) = (m / n as f64, v / n as f64);
        assert!((m / salpeter_moment(1.0) - 1.0).abs() < 0.01, "<M> {m}");
        assert!((v / rayleigh_mean_speed() - 1.0).abs() < 0.01, "<v> {v}");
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
            let f = sample_flyby(&mut rng);
            let r = f.initial.pos;
            assert!((r.norm() - START_DISTANCE_AU).abs() < 1e-6);
            let u = f.initial.vel.normalize();
            let b = (r - r.dot(&u) * u).norm();
            assert!((b - f.impact_parameter_au).abs() < 1e-6 && b <= B_MAX_AU);
            assert!(r.dot(&u) < 0.0, "star must be inbound");
        }
    }
}
