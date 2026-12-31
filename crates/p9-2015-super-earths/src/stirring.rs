//! Gravitational stirring rates: viscous stirring and dynamical friction.
//!
//! Kenyon & Bromley (2015) §3.3 follow "the statistical, Fokker-Planck
//! approaches of Ohtsuki (1999) and Ohtsuki et al. (2002), which treat pairwise
//! interactions (e.g., dynamical friction and viscous stirring) between all
//! objects". The paper prints none of those formulas, so they are taken from
//! the cited literature:
//!
//! - The evolution equation is Ohtsuki, Stewart & Ida (2002, Icarus 155, 436),
//!   as reprinted for equal masses in Fortier et al. (2013, A&A 549, A44,
//!   eqs. 51–52) and for two populations in Kenyon & Bromley (2008, ApJS 179,
//!   451, eqs. 20–26):
//!
//!   ```text
//!   d⟨e_k²⟩/dt = Σ_l N_s,l a² Ω h_kl⁴ m_l/(m_k+m_l)² ×
//!                [ m_l P_VS + (m_l e_l² − m_k e_k²)/(e_k² + e_l²) P_DF ],
//!   ```
//!
//!   and the same for i² with Q_VS, Q_DF, where h_kl = ((m_k+m_l)/3M⊙)^(1/3),
//!   N_s is the surface number density and ẽ, ĩ are the pair's r.m.s. relative
//!   eccentricity and inclination in units of h_kl.
//! - P_VS and Q_VS: Fortier et al. (2013) eqs. 44–45 (Ohtsuki et al. 2002 eq.
//!   26), a low-velocity term fitted to three-body integrations plus a
//!   high-velocity Fokker–Planck term ∝ ln(1 + Λ²), Λ = ĩ(ẽ² + ĩ²)/12.
//! - Low-velocity dynamical friction, P_DF = 10 C₃ ẽ², Q_DF = 10 C₃ ĩ²,
//!   C₃ = ln(1 + 10Λ²)/(10Λ²): Kenyon & Bromley (2008) eqs. 25–26.
//! - The high-velocity terms need definite integrals over the triaxial
//!   velocity ellipsoid. They are evaluated from the Stewart & Ida (2000)
//!   functions H_r, H_φ, H_z as printed in Glaschke, Amaro-Seoane & Spurzem
//!   (2014, MNRAS 445, 3620, eqs. 231–234). A kick changes e² v_K² by
//!   Δv_r² + 4 Δv_φ² and i² v_K² by Δv_z², which gives
//!
//!   I_PVS = (√π/8)(2H_r − 7H_φ + 5H_z),   I_QVS = (√π/8)(H_r + H_φ − 2H_z),
//!   P_DF,high = (18/√π) ln(1+Λ²)(H_r + 4H_φ)/(ẽ ĩ),
//!   Q_DF,high = (18/√π) ln(1+Λ²) H_z/(ẽ ĩ).
//!
//!   The overall normalisation is fixed by requiring that the same expressions
//!   reproduce the Chambers (2006) fits to I_PVS and I_QVS quoted by Fortier et
//!   al. (2013) eqs. 46–47; they do, to within 0.005 (0.25% at worst) for
//!   0.2 ≤ β ≤ 1 (unit test below), so the dynamical-friction integrals carry
//!   no free constant.

use std::sync::OnceLock;

const SQRT_PI: f64 = 1.772_453_850_905_516;
const TABLE_N: usize = 600;
const LN_BETA_MIN: f64 = -9.0;
const LN_BETA_MAX: f64 = 6.0;

/// Stewart & Ida (2000) integrals (H_r, H_φ, H_z) at β = ĩ/ẽ, from the
/// definitions in Glaschke et al. (2014) eq. 231, with a = √(4 − 3x²),
/// b = √(1 − (1 − β²)x²). The substitution x = sin θ removes the endpoint
/// singularity of 1/b at small β.
pub fn stewart_ida_h(beta: f64) -> (f64, f64, f64) {
    let n = 4000;
    let (mut hr, mut hp, mut hz) = (0.0, 0.0, 0.0);
    let dth = std::f64::consts::FRAC_PI_2 / n as f64;
    for k in 0..n {
        let th = (k as f64 + 0.5) * dth;
        let (s, c) = th.sin_cos();
        let a = (4.0 - 3.0 * s * s).sqrt();
        let b = (c * c + beta * beta * s * s).sqrt();
        hr += s * s / (a * b) * c;
        hp += c * c / (a * (beta * a + b)) * c;
        hz += beta * c * c / (b * (beta * a + b)) * c;
    }
    let f = 8.0 * SQRT_PI * dth;
    (hr * f, hp * f, hz * f)
}

fn table() -> &'static Vec<(f64, f64, f64)> {
    static TABLE: OnceLock<Vec<(f64, f64, f64)>> = OnceLock::new();
    TABLE.get_or_init(|| {
        (0..=TABLE_N)
            .map(|k| {
                let lb = LN_BETA_MIN + (LN_BETA_MAX - LN_BETA_MIN) * k as f64 / TABLE_N as f64;
                stewart_ida_h(lb.exp())
            })
            .collect()
    })
}

/// Interpolated (H_r, H_φ, H_z).
fn h_lookup(beta: f64) -> (f64, f64, f64) {
    let t = table();
    let x = ((beta.ln() - LN_BETA_MIN) / (LN_BETA_MAX - LN_BETA_MIN) * TABLE_N as f64)
        .clamp(0.0, TABLE_N as f64 - 1.0e-9);
    let k = x as usize;
    let w = x - k as f64;
    let (a, b) = (t[k], t[k + 1]);
    (
        a.0 + w * (b.0 - a.0),
        a.1 + w * (b.1 - a.1),
        a.2 + w * (b.2 - a.2),
    )
}

/// I_PVS(β) of Ohtsuki et al. (2002), from the Stewart & Ida integrals.
pub fn i_pvs(beta: f64) -> f64 {
    let (hr, hp, hz) = h_lookup(beta);
    SQRT_PI / 8.0 * (2.0 * hr - 7.0 * hp + 5.0 * hz)
}

/// I_QVS(β) of Ohtsuki et al. (2002), from the Stewart & Ida integrals.
pub fn i_qvs(beta: f64) -> f64 {
    let (hr, hp, hz) = h_lookup(beta);
    SQRT_PI / 8.0 * (hr + hp - 2.0 * hz)
}

/// ln(1 + x)/x, equal to 1 at x = 0.
fn ln1p_over(x: f64) -> f64 {
    if x < 1.0e-8 {
        1.0 - 0.5 * x
    } else {
        x.ln_1p() / x
    }
}

/// Dimensionless stirring rates of one pair of populations.
#[derive(Clone, Copy, Debug)]
pub struct StirRates {
    /// Viscous stirring of e².
    pub p_vs: f64,
    /// Viscous stirring of i².
    pub q_vs: f64,
    /// Dynamical friction on e².
    pub p_df: f64,
    /// Dynamical friction on i².
    pub q_df: f64,
    /// The high-velocity (∝ ln(1+Λ²)/(ẽ ĩ)) part of `p_vs`.
    pub p_vs_high: f64,
    /// The high-velocity part of `q_vs`.
    pub q_vs_high: f64,
}

/// ⟨P_VS⟩, ⟨Q_VS⟩, ⟨P_DF⟩, ⟨Q_DF⟩ for relative r.m.s. eccentricity² `e2` and
/// inclination² `i2`, both in units of the pair's reduced Hill radius squared.
pub fn stirring_rates(e2: f64, i2: f64) -> StirRates {
    let e2 = e2.max(1.0e-60);
    let i2 = i2.max(1.0e-60);
    let (et, it) = (e2.sqrt(), i2.sqrt());
    let lam = it * (e2 + i2) / 12.0;
    let lam2 = lam * lam;
    let (hr, hp, hz) = h_lookup(it / et);
    // High-velocity Fokker–Planck terms share ln(1 + Λ²)/(ẽ ĩ).
    let hv = lam2.ln_1p() / (et * it) * 9.0 / SQRT_PI;
    let c3 = ln1p_over(10.0 * lam2);
    let p_vs_high = hv * (2.0 * hr - 7.0 * hp + 5.0 * hz);
    let q_vs_high = hv * (hr + hp - 2.0 * hz);
    StirRates {
        p_vs: 73.0 * ln1p_over(10.0 * lam2 / e2) + p_vs_high,
        q_vs: (4.0 * i2 + 0.2 * it * e2 * et) * ln1p_over(10.0 * lam2 * et) + q_vs_high,
        p_df: 10.0 * e2 * c3 + 2.0 * hv * (hr + 4.0 * hp),
        q_df: 10.0 * i2 * c3 + 2.0 * hv * hz,
        p_vs_high,
        q_vs_high,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Chambers (2006) fits as printed in Fortier et al. (2013) eqs. 46–47.
    fn chambers(beta: f64) -> (f64, f64) {
        (
            (beta - 0.36251) / (0.061547 + 0.16112 * beta + 0.054473 * beta * beta),
            (0.71946 - beta) / (0.21239 + 0.49764 * beta + 0.14369 * beta * beta),
        )
    }

    #[test]
    fn integrals_match_chambers_fits() {
        for beta in [0.2, 0.3, 0.4, 0.5, 0.55, 0.7, 0.85, 1.0] {
            let (fp, fq) = chambers(beta);
            let (p, q) = (i_pvs(beta), i_qvs(beta));
            println!("beta {beta}: I_PVS {p:.5} fit {fp:.5}, I_QVS {q:.5} fit {fq:.5}");
            assert!((p - fp).abs() < 6.0e-3, "I_PVS({beta}) = {p} vs fit {fp}");
            assert!((q - fq).abs() < 6.0e-3, "I_QVS({beta}) = {q} vs fit {fq}");
        }
    }

    /// Low-velocity limits of Ohtsuki et al. (2002): P_VS → 73, Q_VS → 0.
    #[test]
    fn low_velocity_limits() {
        let r = stirring_rates(1.0e-6, 2.5e-7);
        assert!((r.p_vs - 73.0).abs() < 0.01);
        assert!(r.q_vs < 1.0e-5 && r.p_df < 1.0e-4);
    }
}
