//! Cluster-star encounters generated with the paper's Sect. 2 recipe, and the
//! hyperbolic trajectory of each star about the Sun.
//!
//! Stars are "released and removed at the heliocentric distance of 0.1 pc"
//! (Sect. 2). Speeds come from a Maxwell–Boltzmann distribution with scale
//! `sqrt(2) <v>`, `<v> ~ 1 km/s`. The paper takes its mass list from Heisler
//! et al. (1987) without white dwarfs "to approximate the Initial Mass
//! Function (IMF, Kroupa 2001)"; that table is not reprinted, so masses here
//! are drawn from the Kroupa (2001) three-segment IMF directly, over
//! 0.01–50 M_sun (mean 0.361 M_sun against the paper's `<M*> = 0.38 M_sun`).
//!
//! The number of stars entering a sphere of radius `R` in time `T` is Poisson
//! with mean `chi * <sigma v>(R)` ([`expected_encounters`]). Each encounter is
//! drawn from the joint density `f(v) v (1 + 2 G (M_sun + M*) / (R v^2))`:
//! the geometric part has flux-weighted speeds (`v^3 exp`), the focused part
//! `v exp` speeds and masses weighted by `1 + M*`. The impact parameter is
//! uniform in `b^2` and the direction isotropic.

use nalgebra::Vector3;
use p9_core::constants::{GM_SUN, KMS_TO_AUDAY, PC_AU, YEAR_DAYS};
use p9_core::integrator::kepler_step::kepler_drift;
use p9_core::types::StateVector;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use std::f64::consts::PI;

use crate::encounter::{
    expected_encounters, maxwell_scale_kms, CLOSE_ENCOUNTER_AU, CLUSTER2_STAR_MASS_MSUN,
    CLUSTER2_STAR_T_MYR, MEAN_STELLAR_MASS_MSUN, NOMINAL_CHI_MYR_PC3,
};

/// Heliocentric distance at which stars are released and removed, pc
/// (Sect. 2).
pub const RELEASE_RADIUS_PC: f64 = 0.1;

/// Kroupa (2001) IMF segment boundaries, M_sun, and slopes `alpha`
/// (`dN/dm ∝ m^-alpha`).
pub const KROUPA_BREAKS_MSUN: [f64; 2] = [0.08, 0.5];
pub const KROUPA_ALPHAS: [f64; 3] = [0.3, 1.3, 2.3];
/// Lower mass limit of the IMF, M_sun.
pub const KROUPA_M_MIN: f64 = 0.01;
/// Upper mass limit, M_sun. Over 0.01–50 M_sun the three-segment IMF has a
/// mean of 0.361 M_sun; the paper quotes 0.38 M_sun.
pub const KROUPA_M_MAX: f64 = 50.0;

/// One stellar passage: a hyperbola about the Sun.
#[derive(Debug, Clone)]
pub struct Star {
    pub mass_msun: f64,
    /// Periapsis distance from the Sun, au.
    pub d_au: f64,
    /// Speed at infinity relative to the Sun, km/s.
    pub v_inf_kms: f64,
    /// Time of periapsis, days from t = 0.
    pub t_peri_days: f64,
    /// Heliocentric state at periapsis (au, au/day).
    pub peri: StateVector,
    /// Time from the release radius to periapsis, days.
    pub half_window_days: f64,
}

impl Star {
    /// A star of mass `mass_msun` passing at periapsis distance `d_au` with
    /// speed at infinity `v_inf_kms`. `peri_dir` points from the Sun to the
    /// periapsis and `vel_dir` along the star's velocity there; they must be
    /// orthogonal unit vectors.
    pub fn new(
        mass_msun: f64,
        d_au: f64,
        v_inf_kms: f64,
        t_peri_days: f64,
        peri_dir: Vector3<f64>,
        vel_dir: Vector3<f64>,
    ) -> Self {
        let mu = GM_SUN * (1.0 + mass_msun);
        let v_inf = v_inf_kms * KMS_TO_AUDAY;
        let v_peri = (v_inf * v_inf + 2.0 * mu / d_au).sqrt();
        // Hyperbolic elements: a = mu / v_inf^2, e = 1 + d / a.
        let a = mu / (v_inf * v_inf);
        let e = 1.0 + d_au / a;
        let r_release = RELEASE_RADIUS_PC * PC_AU;
        let half_window_days = if r_release > d_au {
            let f = ((r_release / a + 1.0) / e).acosh();
            (a.powi(3) / mu).sqrt() * (e * f.sinh() - f)
        } else {
            0.0
        };
        Self {
            mass_msun,
            d_au,
            v_inf_kms,
            t_peri_days,
            peri: StateVector::new(peri_dir * d_au, vel_dir * v_peri),
            half_window_days,
        }
    }

    pub fn gm(&self) -> f64 {
        GM_SUN * self.mass_msun
    }

    /// Whether the star is inside the release radius at time `t_days`.
    pub fn present(&self, t_days: f64) -> bool {
        (t_days - self.t_peri_days).abs() <= self.half_window_days
    }

    /// Heliocentric position at `t_days`, au.
    pub fn position(&self, t_days: f64) -> Vector3<f64> {
        let mu = GM_SUN * (1.0 + self.mass_msun);
        kepler_drift(&self.peri, t_days - self.t_peri_days, mu).pos
    }
}

/// The paper's Cluster2 closest encounter: 0.17 M_sun at d ≃ 175 au,
/// t ≃ 5.17 Myr (Sect. 3, Fig. 3). Its speed and orientation are not
/// published; `v_inf_kms`, the inclination of the star's orbital plane to the
/// ecliptic, its node and its argument of periapsis are inputs here.
pub fn cluster2_star(
    d_au: f64,
    v_inf_kms: f64,
    incl_deg: f64,
    node_deg: f64,
    argp_deg: f64,
) -> Star {
    let (si, ci) = incl_deg.to_radians().sin_cos();
    let (so, co) = node_deg.to_radians().sin_cos();
    let (sw, cw) = argp_deg.to_radians().sin_cos();
    // Perifocal basis vectors P (to periapsis) and Q (along motion there).
    let p = Vector3::new(co * cw - so * sw * ci, so * cw + co * sw * ci, sw * si);
    let q = Vector3::new(-co * sw - so * cw * ci, -so * sw + co * cw * ci, cw * si);
    Star::new(
        CLUSTER2_STAR_MASS_MSUN,
        d_au,
        v_inf_kms,
        CLUSTER2_STAR_T_MYR * 1.0e6 * YEAR_DAYS,
        p,
        q,
    )
}

/// Unnormalised `(number, mass)` integrals of the continuous three-segment
/// Kroupa IMF between `lo` and `hi`.
fn kroupa_moments(lo: f64, hi: f64) -> (f64, f64) {
    let edges = [
        KROUPA_M_MIN,
        KROUPA_BREAKS_MSUN[0],
        KROUPA_BREAKS_MSUN[1],
        KROUPA_M_MAX,
    ];
    let mut coeff = 1.0;
    let (mut number, mut mass) = (0.0, 0.0);
    for s in 0..3 {
        let alpha = KROUPA_ALPHAS[s];
        if s > 0 {
            // Continuity at the break.
            coeff *= edges[s].powf(alpha - KROUPA_ALPHAS[s - 1]);
        }
        let (x0, x1) = (edges[s].max(lo), edges[s + 1].min(hi));
        if x1 <= x0 {
            continue;
        }
        let p0 = 1.0 - alpha;
        let p1 = 2.0 - alpha;
        number += coeff * (x1.powf(p0) - x0.powf(p0)) / p0;
        mass += coeff * (x1.powf(p1) - x0.powf(p1)) / p1;
    }
    (number, mass)
}

/// Mean mass of the Kroupa (2001) IMF over its full range, M_sun.
pub fn kroupa_mean_mass() -> f64 {
    let (n, m) = kroupa_moments(KROUPA_M_MIN, KROUPA_M_MAX);
    m / n
}

/// Draw a mass from the Kroupa (2001) IMF by inverting the piecewise CDF.
pub fn sample_kroupa_mass<R: Rng>(rng: &mut R) -> f64 {
    let (total, _) = kroupa_moments(KROUPA_M_MIN, KROUPA_M_MAX);
    let target = rng.gen::<f64>() * total;
    let edges = [
        KROUPA_M_MIN,
        KROUPA_BREAKS_MSUN[0],
        KROUPA_BREAKS_MSUN[1],
        KROUPA_M_MAX,
    ];
    let mut coeff = 1.0;
    let mut acc = 0.0;
    for s in 0..3 {
        let alpha = KROUPA_ALPHAS[s];
        if s > 0 {
            coeff *= edges[s].powf(alpha - KROUPA_ALPHAS[s - 1]);
        }
        let p0 = 1.0 - alpha;
        let seg = coeff * (edges[s + 1].powf(p0) - edges[s].powf(p0)) / p0;
        if target <= acc + seg || s == 2 {
            let x = (edges[s].powf(p0) + (target - acc) * p0 / coeff).powf(1.0 / p0);
            return x.clamp(edges[s], edges[s + 1]);
        }
        acc += seg;
    }
    KROUPA_M_MAX
}

fn random_unit<R: Rng>(rng: &mut R) -> Vector3<f64> {
    let z: f64 = rng.gen_range(-1.0..1.0);
    let phi: f64 = rng.gen_range(0.0..2.0 * PI);
    let s = (1.0 - z * z).sqrt();
    Vector3::new(s * phi.cos(), s * phi.sin(), z)
}

fn poisson<R: Rng>(rng: &mut R, mean: f64) -> usize {
    if mean > 50.0 {
        // Normal approximation, adequate for the several hundred distant
        // passages of a 10 Myr history.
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

/// One encounter drawn from the Sect. 2 recipe with periapsis inside
/// `r_max_au`, at a uniformly distributed time in `[0, t_max_days]`.
pub fn sample_encounter<R: Rng>(rng: &mut R, r_max_au: f64, t_max_days: f64) -> Star {
    let s = maxwell_scale_kms();
    let gm_kms2_au = GM_SUN / (KMS_TO_AUDAY * KMS_TO_AUDAY);
    // Weights of the geometric and focused parts of <sigma v> (mean mass).
    let mean_v = 2.0 * s * (2.0 / PI).sqrt();
    let mean_inv_v = (2.0 / PI).sqrt() / s;
    let focus_mean = 2.0 * gm_kms2_au * (1.0 + MEAN_STELLAR_MASS_MSUN) / r_max_au * mean_inv_v;
    let (mass, v) = if rng.gen::<f64>() * (mean_v + focus_mean) < mean_v {
        // Geometric part: speed pdf ∝ v^3 exp(-v^2 / 2 s^2), IMF masses.
        let u: f64 = rng.gen_range(f64::MIN_POSITIVE..1.0);
        let w: f64 = rng.gen_range(f64::MIN_POSITIVE..1.0);
        (sample_kroupa_mass(rng), s * (-2.0 * (u * w).ln()).sqrt())
    } else {
        // Focused part: speed pdf ∝ v exp(-v^2 / 2 s^2), masses ∝ (1 + m).
        let m = loop {
            let m = sample_kroupa_mass(rng);
            if rng.gen::<f64>() * (1.0 + KROUPA_M_MAX) < 1.0 + m {
                break m;
            }
        };
        let u: f64 = rng.gen_range(f64::MIN_POSITIVE..1.0);
        (m, s * (-2.0 * u.ln()).sqrt())
    };
    // Impact parameter uniform in b^2 up to the value that gives periapsis
    // r_max; periapsis from b by angular-momentum and energy conservation.
    let k = gm_kms2_au * (1.0 + mass) / (v * v); // au
    let b2 = rng.gen::<f64>() * r_max_au * (r_max_au + 2.0 * k);
    let d = -k + (k * k + b2).sqrt();
    let p = random_unit(rng);
    let q = loop {
        let c = random_unit(rng);
        let perp = c - p * c.dot(&p);
        if perp.norm() > 1.0e-3 {
            break perp.normalize();
        }
    };
    Star::new(mass, d, v, rng.gen::<f64>() * t_max_days, p, q)
}

/// A full encounter history: every star whose periapsis lies inside the
/// release radius during `t_myr`, for local stellar density `eta_pc3`.
pub fn sample_history<R: Rng>(rng: &mut R, eta_pc3: f64, t_myr: f64) -> Vec<Star> {
    let r_max_au = RELEASE_RADIUS_PC * PC_AU;
    let n = poisson(rng, expected_encounters(r_max_au, eta_pc3 * t_myr));
    let t_max_days = t_myr * 1.0e6 * YEAR_DAYS;
    let mut stars: Vec<Star> = (0..n)
        .map(|_| sample_encounter(rng, r_max_au, t_max_days))
        .collect();
    stars.sort_by(|a, b| a.t_peri_days.total_cmp(&b.t_peri_days));
    stars
}

/// Monte Carlo of the paper's Sect. 5 experiment: the fraction of random
/// encounter histories with at least one periapsis closer than `d_au`.
/// Only encounters inside `r_draw_au` are drawn (the rest cannot qualify).
pub fn mc_close_encounter_probability<R: Rng>(
    rng: &mut R,
    d_au: f64,
    chi_myr_pc3: f64,
    trials: usize,
) -> f64 {
    let r_draw_au = 10.0 * d_au;
    let mean = expected_encounters(r_draw_au, chi_myr_pc3);
    let mut hits = 0;
    for _ in 0..trials {
        let n = poisson(rng, mean);
        if (0..n).any(|_| sample_encounter(rng, r_draw_au, 1.0).d_au < d_au) {
            hits += 1;
        }
    }
    hits as f64 / trials as f64
}

/// Seed of the nominal Sect. 5 Monte Carlo.
pub const NOMINAL_MC_SEED: u64 = 2023;

/// Trials of the nominal Sect. 5 Monte Carlo: binomial standard error
/// `sqrt(p (1 - p) / n)` ≈ 0.2 percentage points at p ≈ 0.24.
pub const NOMINAL_MC_TRIALS: usize = 40_000;

/// The paper's Sect. 5 experiment at its nominal cluster: P(d < 200 au) in
/// 10 Myr at `chi = 10^4 Myr pc^-3`, drawn from the Sect. 2 recipe with
/// Kroupa (2001) masses ([`NOMINAL_MC_TRIALS`] histories, seed
/// [`NOMINAL_MC_SEED`]).
pub fn nominal_close_encounter_probability() -> f64 {
    let mut rng = StdRng::seed_from_u64(NOMINAL_MC_SEED);
    mc_close_encounter_probability(
        &mut rng,
        CLOSE_ENCOUNTER_AU,
        NOMINAL_CHI_MYR_PC3,
        NOMINAL_MC_TRIALS,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::encounter::CLUSTER2_STAR_D_AU;

    #[test]
    fn star_hyperbola_endpoints() {
        let star = cluster2_star(CLUSTER2_STAR_D_AU, 1.77, 40.0, 0.0, 90.0);
        assert!((star.position(star.t_peri_days).norm() - CLUSTER2_STAR_D_AU).abs() < 1.0e-9);
        let out = star
            .position(star.t_peri_days + star.half_window_days)
            .norm();
        assert!(
            (out / (RELEASE_RADIUS_PC * PC_AU) - 1.0).abs() < 1.0e-6,
            "{out}"
        );
        // Periapsis speed from energy conservation, km/s.
        let v = star.peri.vel.norm() / KMS_TO_AUDAY;
        assert!((v - 3.89).abs() < 0.02, "{v}");
        // Orbit plane inclined 40 degrees to the ecliptic.
        let h = star.peri.pos.cross(&star.peri.vel).normalize();
        assert!((h.z.acos().to_degrees() - 40.0).abs() < 1.0e-9);
    }
}
