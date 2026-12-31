//! A statistical stand-in for the birth cluster of Sect. 2.2.
//!
//! The paper evolves a 2000-star Plummer cluster with NBODY6++GPU and hands
//! each Solar System analogue the five nearest stars at every time step
//! (LonelyPlanets). Those encounter histories are not published. What the
//! paper does state is the cluster: "a Plummer sphere density distribution",
//! "The initial mass function (IMF) for the stars ranged from 0.08 to
//! 20 M_⊙ (Kroupa 2001), comprising 2,000 stars within a virial radius of
//! 1 pc", evolved for 100 Myr. This module turns those four statements into
//! random encounter histories:
//!
//! - **Density and velocity dispersion** are those of the *initial* Plummer
//!   model, held fixed for 100 Myr: `n(r) = 3N/(4π a³) (1 + r²/a²)^(−5/2)`,
//!   `σ_1D²(r) = GM/(6a) (1 + r²/a²)^(−1/2)`, with `a = 3π r_vir/16` and
//!   `M = N ⟨m⟩`. A real cluster of this size expands, loses mass and
//!   mass-segregates over 100 Myr; none of that is modelled.
//! - **Where the Sun is**: each system gets a radius drawn from the Plummer
//!   mass profile and keeps it (the paper: "the SSA was initialized at
//!   different positions within the cluster").
//! - **Encounters** are a Poisson process with rate
//!   `n ⟨σ v⟩` for pericentres inside [`Q_MAX_AU`], gravitational focusing
//!   included, relative speeds from the Maxwellian of dispersion `√2 σ_1D`,
//!   masses from the IMF, isotropic directions, times uniform in the run.
//!
//! Every statistic that depends on these histories is a statement about this
//! stand-in, not about the paper's N-body cluster.

use std::f64::consts::PI;

use nalgebra::Vector3;
use rand::Rng;

use p9_core::constants::{GM_SUN, KMS_TO_AUDAY, PC_AU, YEAR_DAYS};
use p9_core::integrator::kepler_step::kepler_drift;
use p9_core::types::StateVector;

/// Number of cluster stars (Sect. 2.2).
pub const N_STARS: f64 = 2000.0;
/// Virial radius of the cluster [pc] (Sect. 2.2).
pub const VIRIAL_RADIUS_PC: f64 = 1.0;
/// IMF mass range [M_⊙] (Sect. 2.2).
pub const IMF_RANGE_MSUN: (f64, f64) = (0.08, 20.0);
/// Kroupa (2001) break mass and the two slopes that apply above 0.08 M_⊙.
pub const KROUPA_BREAK_MSUN: f64 = 0.5;
pub const KROUPA_ALPHA_LOW: f64 = 1.3;
pub const KROUPA_ALPHA_HIGH: f64 = 2.3;
/// Length of the cluster runs [Myr] (Table 1).
pub const DURATION_MYR: f64 = 100.0;

/// Largest pericentre distance drawn [au]: ten times the outer edge of the
/// Extended disk. (An encounter at 10⁴ au changes the speed of a particle at
/// 1000 au by well under a per cent.)
pub const Q_MAX_AU: f64 = 1.0e4;
/// A star acts on the system while it is closer than this to the Sun [au].
pub const ACTIVE_RADIUS_AU: f64 = 2.0e4;

/// `G` in pc (km/s)² / M_⊙.
const G_PC_KMS2_MSUN: f64 = 4.300_917e-3;

/// `∫ m^(−α) dm` and `∫ m^(1−α) dm` of the two-segment IMF over `[lo, hi]`
/// (unnormalised, continuous at the break).
fn imf_moments(lo: f64, hi: f64) -> (f64, f64) {
    let seg = |lo: f64, hi: f64, alpha: f64, k: f64| {
        if hi <= lo {
            return (0.0, 0.0);
        }
        let p0 = 1.0 - alpha;
        let p1 = 2.0 - alpha;
        (
            k * (hi.powf(p0) - lo.powf(p0)) / p0,
            k * (hi.powf(p1) - lo.powf(p1)) / p1,
        )
    };
    let k_high = KROUPA_BREAK_MSUN.powf(KROUPA_ALPHA_HIGH - KROUPA_ALPHA_LOW);
    let a = seg(
        lo.min(KROUPA_BREAK_MSUN),
        hi.min(KROUPA_BREAK_MSUN),
        KROUPA_ALPHA_LOW,
        1.0,
    );
    let b = seg(
        lo.max(KROUPA_BREAK_MSUN),
        hi.max(KROUPA_BREAK_MSUN),
        KROUPA_ALPHA_HIGH,
        k_high,
    );
    (a.0 + b.0, a.1 + b.1)
}

/// Mean stellar mass of the IMF [M_⊙].
pub fn imf_mean_mass() -> f64 {
    let (n, m) = imf_moments(IMF_RANGE_MSUN.0, IMF_RANGE_MSUN.1);
    m / n
}

/// Fraction of stars more massive than `m_msun`.
pub fn imf_fraction_above(m_msun: f64) -> f64 {
    let (n, _) = imf_moments(IMF_RANGE_MSUN.0, IMF_RANGE_MSUN.1);
    imf_moments(m_msun.max(IMF_RANGE_MSUN.0), IMF_RANGE_MSUN.1).0 / n
}

/// One stellar mass from the IMF [M_⊙] (inverse CDF).
pub fn sample_imf_mass<R: Rng>(rng: &mut R) -> f64 {
    let (lo, hi) = IMF_RANGE_MSUN;
    let total = imf_moments(lo, hi).0;
    let below = imf_moments(lo, KROUPA_BREAK_MSUN).0;
    let target = rng.gen::<f64>() * total;
    let invert = |start: f64, alpha: f64, k: f64, n: f64| {
        let p = 1.0 - alpha;
        (start.powf(p) + n * p / k).powf(1.0 / p)
    };
    if target < below {
        invert(lo, KROUPA_ALPHA_LOW, 1.0, target)
    } else {
        let k_high = KROUPA_BREAK_MSUN.powf(KROUPA_ALPHA_HIGH - KROUPA_ALPHA_LOW);
        invert(KROUPA_BREAK_MSUN, KROUPA_ALPHA_HIGH, k_high, target - below).min(hi)
    }
}

/// Plummer scale radius `a = 3π r_vir / 16` [pc].
pub fn plummer_radius_pc() -> f64 {
    3.0 * PI * VIRIAL_RADIUS_PC / 16.0
}

/// Stellar number density at radius `r_pc` [pc⁻³].
pub fn number_density_pc3(r_pc: f64) -> f64 {
    let a = plummer_radius_pc();
    3.0 * N_STARS / (4.0 * PI * a.powi(3)) * (1.0 + (r_pc / a).powi(2)).powf(-2.5)
}

/// One-dimensional velocity dispersion at radius `r_pc` [km/s].
pub fn sigma_1d_kms(r_pc: f64) -> f64 {
    let a = plummer_radius_pc();
    let m = N_STARS * imf_mean_mass();
    (G_PC_KMS2_MSUN * m / (6.0 * a) / (1.0 + (r_pc / a).powi(2)).sqrt()).sqrt()
}

/// A radius drawn from the Plummer mass profile [pc].
pub fn sample_radius_pc<R: Rng>(rng: &mut R) -> f64 {
    let u: f64 = rng.gen_range(1.0e-6..0.999);
    plummer_radius_pc() / (u.powf(-2.0 / 3.0) - 1.0).sqrt()
}

/// Expected number of encounters per Myr with pericentre inside `q_au` for a
/// Sun at radius `r_pc`: `n [π q² ⟨v⟩ + 2π G (M_⊙ + ⟨m⟩) q ⟨1/v⟩]`.
pub fn encounter_rate_per_myr(r_pc: f64, q_au: f64) -> f64 {
    let s = 2.0_f64.sqrt() * sigma_1d_kms(r_pc);
    let (geometric, focused) = rate_terms(s, q_au, imf_mean_mass());
    let kms_to_pc_myr = KMS_TO_AUDAY * YEAR_DAYS * 1.0e6 / PC_AU;
    number_density_pc3(r_pc) * (geometric + focused) * kms_to_pc_myr / (PC_AU * PC_AU)
}

/// Geometric and focused parts of `⟨σ v⟩` [au² km/s] for a Maxwellian of
/// scale `s` [km/s] and perturber mass `m_msun`.
fn rate_terms(s: f64, q_au: f64, m_msun: f64) -> (f64, f64) {
    let gm = GM_SUN / (KMS_TO_AUDAY * KMS_TO_AUDAY); // au (km/s)²
    let mean_v = 2.0 * s * (2.0 / PI).sqrt();
    let mean_inv_v = (2.0 / PI).sqrt() / s;
    (
        PI * q_au * q_au * mean_v,
        2.0 * PI * gm * (1.0 + m_msun) * q_au * mean_inv_v,
    )
}

/// One passing star on its hyperbola about the Sun.
#[derive(Debug, Clone, Copy)]
pub struct Passage {
    /// Mass [M_⊙].
    pub mass_msun: f64,
    /// Pericentre distance [au].
    pub q_au: f64,
    /// Speed at infinity [km/s].
    pub v_inf_kms: f64,
    /// Time of pericentre [days].
    pub t_peri_days: f64,
    /// Inclination of the stellar orbit to the disk plane [deg].
    pub inc_deg: f64,
    /// Heliocentric state at pericentre.
    peri: StateVector,
    /// Half-length of the interval the star spends inside
    /// [`ACTIVE_RADIUS_AU`] [days].
    half_window_days: f64,
}

impl Passage {
    /// A passage with pericentre direction `p_hat` and pericentre velocity
    /// direction `v_hat` (unit, perpendicular).
    pub fn new(
        mass_msun: f64,
        q_au: f64,
        v_inf_kms: f64,
        t_peri_days: f64,
        p_hat: Vector3<f64>,
        v_hat: Vector3<f64>,
    ) -> Self {
        let mu = GM_SUN * (1.0 + mass_msun);
        let v_inf = v_inf_kms * KMS_TO_AUDAY;
        let v_peri = (v_inf * v_inf + 2.0 * mu / q_au).sqrt();
        // Hyperbola: r = a (e cosh F − 1), t = √(a³/μ) (e sinh F − F).
        let a = mu / (v_inf * v_inf);
        let e = 1.0 + q_au / a;
        let cosh_f = ((ACTIVE_RADIUS_AU / a + 1.0) / e).max(1.0);
        let f = cosh_f.acosh();
        let half_window_days = (a.powi(3) / mu).sqrt() * (e * f.sinh() - f);
        let normal = p_hat.cross(&v_hat);
        Self {
            mass_msun,
            q_au,
            v_inf_kms,
            t_peri_days,
            inc_deg: normal.z.clamp(-1.0, 1.0).acos().to_degrees(),
            peri: StateVector::new(p_hat * q_au, v_hat * v_peri),
            half_window_days,
        }
    }

    /// `GM` of the star [au³ day⁻²].
    pub fn gm(&self) -> f64 {
        self.mass_msun * GM_SUN
    }

    /// Whether the star is inside [`ACTIVE_RADIUS_AU`] at `t_days`.
    pub fn present(&self, t_days: f64) -> bool {
        (t_days - self.t_peri_days).abs() < self.half_window_days
    }

    /// First and last time the star is inside [`ACTIVE_RADIUS_AU`] [days].
    pub fn window_days(&self) -> (f64, f64) {
        (
            self.t_peri_days - self.half_window_days,
            self.t_peri_days + self.half_window_days,
        )
    }

    /// Heliocentric position and velocity at `t_days` (au, au/day).
    pub fn state(&self, t_days: f64) -> StateVector {
        let mu = GM_SUN * (1.0 + self.mass_msun);
        kepler_drift(&self.peri, t_days - self.t_peri_days, mu)
    }

    /// Heliocentric position at `t_days` [au].
    pub fn position(&self, t_days: f64) -> Vector3<f64> {
        self.state(t_days).pos
    }
}

fn random_unit<R: Rng>(rng: &mut R) -> Vector3<f64> {
    let z: f64 = rng.gen_range(-1.0..1.0);
    let phi: f64 = rng.gen_range(0.0..2.0 * PI);
    let s = (1.0 - z * z).sqrt();
    Vector3::new(s * phi.cos(), s * phi.sin(), z)
}

fn poisson<R: Rng>(rng: &mut R, mean: f64) -> usize {
    if mean > 50.0 {
        let u1: f64 = rng.gen_range(f64::MIN_POSITIVE..1.0);
        let u2: f64 = rng.gen();
        let z = (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos();
        return (mean + mean.sqrt() * z).round().max(0.0) as usize;
    }
    let limit = (-mean).exp();
    let mut k = 0;
    let mut p = 1.0;
    loop {
        p *= rng.gen::<f64>();
        if p <= limit {
            return k;
        }
        k += 1;
    }
}

/// One encounter with pericentre inside [`Q_MAX_AU`] for relative-speed
/// scale `s_kms` (the Maxwellian scale of the relative velocity), at a
/// uniformly distributed time in `[0, t_max_days]`.
fn sample_passage<R: Rng>(rng: &mut R, s_kms: f64, t_max_days: f64) -> Passage {
    let (geometric, focused) = rate_terms(s_kms, Q_MAX_AU, imf_mean_mass());
    let (mass, v) = if rng.gen::<f64>() * (geometric + focused) < geometric {
        // Flux-weighted Maxwellian: pdf ∝ v³ exp(−v²/2s²), IMF masses.
        let u: f64 = rng.gen_range(f64::MIN_POSITIVE..1.0);
        let w: f64 = rng.gen_range(f64::MIN_POSITIVE..1.0);
        (sample_imf_mass(rng), s_kms * (-2.0 * (u * w).ln()).sqrt())
    } else {
        // Focused part: pdf ∝ v exp(−v²/2s²), masses weighted by (1 + m).
        let m = loop {
            let m = sample_imf_mass(rng);
            if rng.gen::<f64>() * (1.0 + IMF_RANGE_MSUN.1) < 1.0 + m {
                break m;
            }
        };
        let u: f64 = rng.gen_range(f64::MIN_POSITIVE..1.0);
        (m, s_kms * (-2.0 * u.ln()).sqrt())
    };
    // Impact parameter uniform in b² up to the value whose pericentre is
    // Q_MAX_AU; pericentre from b by energy and angular momentum.
    let k = GM_SUN / (KMS_TO_AUDAY * KMS_TO_AUDAY) * (1.0 + mass) / (v * v);
    let b2 = rng.gen::<f64>() * Q_MAX_AU * (Q_MAX_AU + 2.0 * k);
    let q = (-k + (k * k + b2).sqrt()).max(1.0);
    let t_peri = rng.gen::<f64>() * t_max_days;
    Passage::isotropic(rng, mass, q, v, t_peri)
}

impl Passage {
    /// A passage with the given mass, pericentre, speed and time, on an
    /// orbit whose plane and pericentre direction are drawn isotropically.
    pub fn isotropic<R: Rng>(
        rng: &mut R,
        mass_msun: f64,
        q_au: f64,
        v_inf_kms: f64,
        t_peri_days: f64,
    ) -> Self {
        let p_hat = random_unit(rng);
        let v_hat = loop {
            let c = random_unit(rng);
            let perp = c - p_hat * c.dot(&p_hat);
            if perp.norm() > 1.0e-3 {
                break perp.normalize();
            }
        };
        Self::new(mass_msun, q_au, v_inf_kms, t_peri_days, p_hat, v_hat)
    }
}

/// The encounter history of one system: its cluster radius [pc] and every
/// passage inside [`Q_MAX_AU`] during `duration_myr`, sorted by time.
pub fn sample_history<R: Rng>(rng: &mut R, duration_myr: f64) -> (f64, Vec<Passage>) {
    let r_pc = sample_radius_pc(rng);
    let n = poisson(rng, encounter_rate_per_myr(r_pc, Q_MAX_AU) * duration_myr);
    let s = 2.0_f64.sqrt() * sigma_1d_kms(r_pc);
    let t_max = duration_myr * 1.0e6 * YEAR_DAYS;
    let mut passages: Vec<Passage> = (0..n).map(|_| sample_passage(rng, s, t_max)).collect();
    passages.sort_by(|a, b| a.t_peri_days.total_cmp(&b.t_peri_days));
    (r_pc, passages)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    #[test]
    fn sampled_masses_follow_the_imf() {
        let mut rng = StdRng::seed_from_u64(1);
        let n = 200_000;
        let masses: Vec<f64> = (0..n).map(|_| sample_imf_mass(&mut rng)).collect();
        let mean = masses.iter().sum::<f64>() / n as f64;
        assert!((mean / imf_mean_mass() - 1.0).abs() < 0.02, "mean {mean}");
        let above = masses.iter().filter(|m| **m > 2.0).count() as f64 / n as f64;
        assert!((above / imf_fraction_above(2.0) - 1.0).abs() < 0.05);
        assert!(masses.iter().all(|m| (0.08..=20.0).contains(m)));
    }

    #[test]
    fn sampled_histories_match_the_analytic_rate() {
        // Mean number of passages inside 1000 au over many systems against
        // the mass-weighted mean of the analytic rate.
        let mut rng = StdRng::seed_from_u64(2);
        let n_sys = 300;
        let (mut sampled, mut expected) = (0.0, 0.0);
        for _ in 0..n_sys {
            let (r_pc, passages) = sample_history(&mut rng, DURATION_MYR);
            sampled += passages.iter().filter(|p| p.q_au < 1000.0).count() as f64;
            expected += encounter_rate_per_myr(r_pc, 1000.0) * DURATION_MYR;
        }
        assert!(
            (sampled / expected - 1.0).abs() < 0.1,
            "{sampled} vs {expected}"
        );
    }

    #[test]
    fn passage_is_at_pericentre_at_its_time() {
        let p = Passage::new(
            0.5,
            300.0,
            2.0,
            1.0e6,
            Vector3::x(),
            Vector3::new(0.0, 0.6, 0.8),
        );
        assert!((p.position(1.0e6).norm() - 300.0).abs() < 1e-6);
        assert!(p.present(1.0e6) && !p.present(1.0e6 + 2.0 * p.half_window_days));
        let edge = p.position(1.0e6 + p.half_window_days).norm();
        assert!((edge / ACTIVE_RADIUS_AU - 1.0).abs() < 1e-6, "{edge}");
        assert!((p.inc_deg - 53.130).abs() < 1e-2);
    }
}
