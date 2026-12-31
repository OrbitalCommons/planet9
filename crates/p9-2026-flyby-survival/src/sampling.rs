//! Random draws for one simulated flyby (Sect. 2.2 of the paper): the
//! flyby star's mass (Salpeter IMF) and speed (Eq. 3), its trajectory
//! (aimed within 1 kAU of the Sun), and Planet 9's orbit (the Brown &
//! Batygin 2016 mass–a–e relations of step 2).
//!
//! The stellar population is a [`Population`]: a speed law from the chi
//! family (Rayleigh = 2 degrees of freedom, Maxwell = 3, and each extra
//! degree of freedom is one more power of v, i.e. flux weighting),
//! optionally truncated, and the Salpeter mass limits. The paper states
//! only "Rayleigh, σ = 21" and "Salpeter". [`Population::AUTHOR_CODE`]
//! (the headline) takes the limits from the first author's repository;
//! [`Population::STATED`] is our earlier assumption of 0.1–10 M☉, and
//! [`Population::CAPPED_1MSUN`] and [`Population::TABLE1_SPEED`] are
//! inferences. All are compared in the crate docs.
//!
//! The draws themselves come in two forms ([`Draws`]): our reading of the
//! paper's text ([`sample_p9`], [`sample_flyby`]) and the repository's
//! ([`sample_p9_author_code`], [`sample_flyby_cone`]).

use nalgebra::Vector3;
use p9_core::constants::{DEG2RAD, KMS_TO_AUDAY, TWO_PI};
use p9_core::types::{true_to_mean_anomaly, OrbitalElements, StateVector};
use rand::Rng;

use crate::{
    B_MAX_AU, IMF_M_MAX_AUTHOR_CODE, IMF_M_MAX_CAPPED, IMF_M_MAX_WIDE, IMF_M_MIN,
    RAYLEIGH_SIGMA_KMS, SALPETER_SLOPE, SPEED_RANGE_AUTHOR_CODE_KMS, START_DISTANCE_AU,
    TABLE1_RAYLEIGH_SIGMA_KMS,
};

/// Which recipe draws Planet 9 and the star's trajectory.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Draws {
    /// Our reading of the paper's text: [`sample_p9`] and [`sample_flyby`].
    PaperText,
    /// The first author's repository: [`sample_p9_author_code`] and
    /// [`sample_flyby_cone`].
    AuthorCode,
}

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
    /// Speeds below this (km/s) are not drawn; 0 for no lower truncation.
    pub v_min_kms: f64,
    /// Speeds above this (km/s) are not drawn; infinite for none.
    pub v_max_kms: f64,
}

impl Population {
    /// The paper's stated speed law with an ASSUMED mass range: Rayleigh
    /// σ = 21 km/s (Eq. 3) and a Salpeter IMF. The paper gives no mass
    /// limits; 0.1–10 M☉ was our assumption before the first author's
    /// repository was found. Its ejection rate is 2.75× the published one.
    /// No longer the headline (see [`Population::AUTHOR_CODE`]); kept as a
    /// labelled alternative with unchanged values.
    pub const STATED: Population = Population {
        sigma_kms: RAYLEIGH_SIGMA_KMS,
        speed_dof: 2,
        m_min: IMF_M_MIN,
        m_max: IMF_M_MAX_WIDE,
        v_min_kms: 0.0,
        v_max_kms: f64::INFINITY,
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
        v_min_kms: 0.0,
        v_max_kms: f64::INFINITY,
    };

    /// The stated Salpeter 0.1–10 M☉ with a Rayleigh rescaled to the mean
    /// speed that Table 1 implies (50.6 km/s, σ = 40.37 km/s) instead of
    /// the stated σ = 21 km/s: the alternative reading.
    pub const TABLE1_SPEED: Population = Population {
        sigma_kms: TABLE1_RAYLEIGH_SIGMA_KMS,
        speed_dof: 2,
        m_min: IMF_M_MIN,
        m_max: IMF_M_MAX_WIDE,
        v_min_kms: 0.0,
        v_max_kms: f64::INFINITY,
    };

    /// Parameters READ from the first author's public repository
    /// (`generateStars`, `p9Functions.py` lines 169–190; snapshot and
    /// provenance in the crate docs), which predates the paper: Salpeter
    /// masses on 0.1–3 M☉ and Rayleigh σ = 21 km/s speeds truncated to
    /// 10–140 km/s. The headline population, chosen for its provenance:
    /// it is the only documented source of the limits the paper omits.
    /// The repository tabulates both laws on 10,000-point grids; we draw
    /// from the continuous laws (grid spacings 0.0003 M☉ and 0.013 km/s).
    pub const AUTHOR_CODE: Population = Population {
        sigma_kms: RAYLEIGH_SIGMA_KMS,
        speed_dof: 2,
        m_min: IMF_M_MIN,
        m_max: IMF_M_MAX_AUTHOR_CODE,
        v_min_kms: SPEED_RANGE_AUTHOR_CODE_KMS.0,
        v_max_kms: SPEED_RANGE_AUTHOR_CODE_KMS.1,
    };

    /// Whether the speed law is truncated.
    fn speed_truncated(&self) -> bool {
        self.v_min_kms > 0.0 || self.v_max_kms.is_finite()
    }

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

    /// One speed draw (km/s): σ times the norm of ν unit normal deviates,
    /// redrawn until it falls inside [v_min, v_max].
    pub fn sample_speed<R: Rng>(&self, rng: &mut R) -> f64 {
        loop {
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
            let v = self.sigma_kms * s2.sqrt();
            if v >= self.v_min_kms && v <= self.v_max_kms {
                return v;
            }
        }
    }

    /// `<v^p>` of the speed law (km/s)^p, for integer p > −ν. Untruncated:
    /// σ^p 2^(p/2) Γ((ν+p)/2) / Γ(ν/2). Truncated: the ratio of the
    /// integrals of v^(ν−1+p) e^(−v²/2σ²) and v^(ν−1) e^(−v²/2σ²) over
    /// [v_min, v_max], by Simpson's rule.
    pub fn speed_moment(&self, p: i32) -> f64 {
        let nu = self.speed_dof as i32;
        if !self.speed_truncated() {
            return self.sigma_kms.powi(p) * 2f64.powf(0.5 * p as f64) * gamma_half(nu + p)
                / gamma_half(nu);
        }
        let lo = self.v_min_kms;
        let hi = self.v_max_kms.min(lo + 40.0 * self.sigma_kms);
        let weight =
            |v: f64, q: i32| v.powi(nu - 1 + q) * (-0.5 * (v / self.sigma_kms).powi(2)).exp();
        let simpson = |q: i32| {
            const N: usize = 20_000;
            let h = (hi - lo) / N as f64;
            let mut sum = weight(lo, q) + weight(hi, q);
            for k in 1..N {
                let w = if k % 2 == 1 { 4.0 } else { 2.0 };
                sum += w * weight(lo + h * k as f64, q);
            }
            sum * h / 3.0
        };
        simpson(p) / simpson(0)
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

/// Draw Planet 9 as the repository does (`addPlanet9Random`,
/// `p9Functions.py` lines 51–84). Same laws as [`sample_p9`] with two
/// choices the paper leaves open: when e9 < 0 only a9 is redrawn, the
/// mass is kept (lines 58–63); and the node is not set, so it is 0
/// (line 79). The angle drawn uniformly is the true longitude (line 75).
pub fn sample_p9_author_code<R: Rng>(rng: &mut R) -> P9Draw {
    let mass_earth: f64 = rng.gen_range(5.0..20.0);
    let (a, e) = loop {
        let a: f64 = rng.gen_range((200.0 + 30.0 * mass_earth)..(600.0 + 20.0 * mass_earth));
        let e = 0.75 - ((250.0 + 20.0 * mass_earth) / a).powi(8);
        if e >= 0.0 {
            break (a, e);
        }
    };
    let (u1, u2): (f64, f64) = (rng.gen(), rng.gen());
    let gauss = (-2.0 * (1.0 - u1).ln()).sqrt() * (TWO_PI * u2).cos();
    let i = (30.0 + gauss) * DEG2RAD;
    let omega = rng.gen_range(120.0..160.0) * DEG2RAD;
    let true_longitude = rng.gen_range(0.0..TWO_PI);
    let nu = (true_longitude - omega).rem_euclid(TWO_PI);
    let elements = OrbitalElements {
        a,
        e,
        i,
        omega_big: 0.0,
        omega,
        mean_anomaly: true_to_mean_anomaly(e, nu),
    };
    P9Draw {
        mass_earth,
        elements,
    }
}

/// Cosine of the half-angle of the repository's aiming cone,
/// atan([`B_MAX_AU`] / [`START_DISTANCE_AU`]) = 11.31° (`p9Functions.py`
/// line 255). The largest straight-line impact parameter is therefore
/// 5,000 sin 11.31° = 980.6 AU, not 1,000 AU.
pub fn cone_cos_half_angle() -> f64 {
    (B_MAX_AU / START_DISTANCE_AU).atan().cos()
}

/// Draw the flyby as the repository does (`addFlybyStarUpgraded` and
/// `tiltVector`, `p9Functions.py` lines 212–283): mass and speed from
/// `pop`; a start point uniform on the sphere of radius
/// [`START_DISTANCE_AU`] about the Sun (line 250); and a velocity
/// direction uniform in solid angle inside the cone of
/// [`cone_cos_half_angle`] about the direction to the Sun (cos θ uniform,
/// line 213). The sampled speed is the speed at the start point.
///
/// The repository offsets the start point by under 1 AU through a units
/// slip (lines 249–251 add the last output time in seconds and the Sun's
/// position in AU to coordinates in metres); that is not reproduced.
pub fn sample_flyby_cone<R: Rng>(rng: &mut R, pop: &Population) -> FlybyDraw {
    let mass_solar = pop.sample_mass(rng);
    let speed_kms = pop.sample_speed(rng);
    let cos_t: f64 = rng.gen_range(-1.0..1.0);
    let phi = rng.gen_range(0.0..TWO_PI);
    let sin_t = (1.0 - cos_t * cos_t).sqrt();
    let outward = Vector3::new(sin_t * phi.cos(), sin_t * phi.sin(), cos_t);
    let inward = -outward;
    let helper = if inward.x.abs() < 0.9 {
        Vector3::x()
    } else {
        Vector3::y()
    };
    let e1 = inward.cross(&helper).normalize();
    let e2 = inward.cross(&e1);
    let cos_tilt: f64 = rng.gen_range(cone_cos_half_angle()..1.0);
    let sin_tilt = (1.0 - cos_tilt * cos_tilt).sqrt();
    let psi = rng.gen_range(0.0..TWO_PI);
    let dir = cos_tilt * inward + sin_tilt * (psi.cos() * e1 + psi.sin() * e2);
    FlybyDraw {
        mass_solar,
        speed_kms,
        impact_parameter_au: START_DISTANCE_AU * sin_tilt,
        initial: StateVector::new(START_DISTANCE_AU * outward, speed_kms * KMS_TO_AUDAY * dir),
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

    #[test]
    fn author_code_population_is_truncated_as_read() {
        let pop = Population::AUTHOR_CODE;
        let mut rng = StdRng::seed_from_u64(4);
        let n = 200_000;
        let (mut m, mut m2, mut v, mut inv_v) = (0.0, 0.0, 0.0, 0.0);
        for _ in 0..n {
            let mass = pop.sample_mass(&mut rng);
            let speed = pop.sample_speed(&mut rng);
            assert!((0.1..=3.0).contains(&mass), "mass {mass}");
            assert!((10.0..=140.0).contains(&speed), "speed {speed}");
            m += mass;
            m2 += mass * mass;
            v += speed;
            inv_v += 1.0 / speed;
        }
        let n = n as f64;
        assert!((m / n / pop.mass_moment(1.0) - 1.0).abs() < 0.01);
        assert!((m2 / n / pop.mass_moment(2.0) - 1.0).abs() < 0.03);
        assert!((v / n / pop.speed_moment(1) - 1.0).abs() < 0.005);
        assert!((inv_v / n / pop.speed_moment(-1) - 1.0).abs() < 0.005);
        // Closed forms for the Rayleigh truncated below at v₀ (the upper
        // cut at 140 km/s = 6.7σ removes 2e-10 of the draws):
        // ⟨1/v⟩ = √(π/2)/σ · erfc(v₀/σ√2) / e^(−v₀²/2σ²).
        let s = RAYLEIGH_SIGMA_KMS;
        let x = 10.0 / s;
        // erf by its Maclaurin series, (2/√π) Σ (−1)^k y^(2k+1) / (k! (2k+1)).
        let y = x / 2f64.sqrt();
        let (mut erf, mut term) = (0.0, y);
        for k in 0..30 {
            erf += term / (2 * k + 1) as f64;
            term *= -y * y / (k + 1) as f64;
        }
        let erfc = 1.0 - erf * 2.0 / std::f64::consts::PI.sqrt();
        let inv = (std::f64::consts::PI / 2.0).sqrt() / s * erfc / (-0.5 * x * x).exp();
        assert!((pop.speed_moment(-1) / inv - 1.0).abs() < 1e-4);
        // The truncation removes the slowest 10.7% of the stated Rayleigh.
        let removed = 1.0 - (-0.5 * x * x).exp();
        assert!((removed - 0.107).abs() < 0.001, "{removed}");
    }

    #[test]
    fn author_code_p9_keeps_its_mass_and_has_no_node() {
        let mut rng = StdRng::seed_from_u64(5);
        let mut low_mass = 0;
        let n = 20_000;
        for _ in 0..n {
            let p = sample_p9_author_code(&mut rng);
            let m = p.mass_earth;
            assert!((5.0..20.0).contains(&m));
            let a = p.elements.a;
            assert!(a >= 200.0 + 30.0 * m && a < 600.0 + 20.0 * m);
            assert!((0.0..0.75).contains(&p.elements.e));
            assert_eq!(p.elements.omega_big, 0.0);
            low_mass += (m < 6.0) as usize;
        }
        // The mass stays uniform: 1/15 of the draws lie below 6 M⊕, where
        // redrawing the mass as well would thin them out.
        let f = low_mass as f64 / n as f64;
        assert!((f - 1.0 / 15.0).abs() < 0.006, "{f}");
    }

    #[test]
    fn cone_flybys_start_on_the_sphere_and_aim_inside_the_cone() {
        let mut rng = StdRng::seed_from_u64(6);
        let n = 50_000;
        let b_max = START_DISTANCE_AU * (1.0 - cone_cos_half_angle().powi(2)).sqrt();
        assert!((b_max - 980.58).abs() < 0.01, "{b_max}");
        let (mut z, mut inner) = (0.0, 0);
        for _ in 0..n {
            let f = sample_flyby_cone(&mut rng, &Population::AUTHOR_CODE);
            let r = f.initial.pos;
            assert!((r.norm() - START_DISTANCE_AU).abs() < 1e-6);
            let u = f.initial.vel.normalize();
            let b = (r - r.dot(&u) * u).norm();
            assert!((b - f.impact_parameter_au).abs() < 1e-6 && b <= b_max);
            assert!(r.dot(&u) < 0.0, "star must be inbound");
            z += r.z / START_DISTANCE_AU;
            inner += (b < b_max / 2f64.sqrt()) as usize;
        }
        // Start points are isotropic, and uniform solid angle in so narrow
        // a cone is uniform in b² to 1%: half the flybys aim inside
        // b_max/√2.
        assert!((z / n as f64).abs() < 0.01);
        let f = inner as f64 / n as f64;
        assert!((f - 0.5).abs() < 0.012, "{f}");
    }
}
