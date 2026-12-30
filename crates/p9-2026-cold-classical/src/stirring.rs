//! Self-stirring (Section 2) and hot-population stirring (Section 3) with the
//! Rayleigh-averaged viscous-stirring / dynamical-friction equations of
//! Ohtsuki, Stewart & Ida (2002, "OSI02"), as written in the paper's
//! Eqs. (1)-(2) and Appendix A.
//!
//! The cold-belt size distribution is the tapered law of Kavelaars et al.
//! (2021) (Eq. 4) with the H → D conversion of Eq. (5), albedo 0.15 and bulk
//! density 1000 kg m⁻³, discretised into 14 logarithmic bins over
//! D = 5-300 km (Sec. 2). The hot population (Sec. 3) has the same shape,
//! 2.2 times the normalisation, albedo 0.08, plus five D = 2000 km dwarf
//! planets, held at fixed (e, i) = (0.15, 15°) and diluted by
//! f_overlap = σ_i,CC/σ_i,h (Eq. 7).

use std::f64::consts::PI;

use p9_core::constants::{AU_M, DEG2RAD, EARTH_MASS_SOLAR, TWO_PI};

/// Solar mass in kg (IAU nominal GM☉ / G).
const M_SUN_KG: f64 = 1.988_409_87e30;

/// Kavelaars et al. (2021) fit used in Eq. (4): α_SI, β_SI, H_o, H_B.
pub const ALPHA_SI: f64 = 0.66;
pub const BETA_SI: f64 = 0.42;
pub const H_O: f64 = -2.6;
pub const H_B: f64 = 8.1;
/// Cold-belt albedo p_r (Sec. 2).
pub const ALBEDO_COLD: f64 = 0.15;
/// Hot-population albedo (Sec. 3).
pub const ALBEDO_HOT: f64 = 0.08;
/// Bulk density (kg m⁻³).
pub const RHO: f64 = 1000.0;
/// Reference radius a0 and annulus width Δa (AU), Sec. 2.
pub const A0_AU: f64 = 44.5;
pub const DELTA_A_AU: f64 = 5.0;
/// Integration time (yr).
pub const T_STIR_YR: f64 = 4.5e9;
/// Initial e = i (rad).
pub const E0: f64 = 1e-4;

/// Cumulative number brighter than H_r, Eq. (4).
pub fn n_brighter(h: f64) -> f64 {
    let a = 0.6 * ALPHA_SI;
    let b = 0.6 * BETA_SI;
    10f64.powf(a * (h - H_O)) * (-(10f64.powf(b * (H_B - h)))).exp()
}

/// H_r of a body of diameter `d_km` and albedo `p`, Eq. (5).
pub fn h_of_d(d_km: f64, p: f64) -> f64 {
    13.94 - 2.5 * (p * (d_km / 2.0).powi(2)).log10()
}

/// Mass (kg) of a sphere of diameter `d_km` at density [`RHO`].
pub fn mass_kg(d_km: f64) -> f64 {
    PI / 6.0 * RHO * (d_km * 1e3).powi(3)
}

/// One size bin: representative mass (M☉) and number of bodies.
#[derive(Debug, Clone, Copy)]
pub struct SizeBin {
    pub d_km: f64,
    pub mass: f64,
    pub count: f64,
}

/// Logarithmic bins in D over [d_min, d_max] km, populated from Eq. (4)
/// scaled by `norm` at albedo `p`. Each bin's representative mass is its
/// mass-weighted mean (so the bins carry the integrated mass exactly).
pub fn size_bins(d_min: f64, d_max: f64, n: usize, p: f64, norm: f64) -> Vec<SizeBin> {
    let ratio = (d_max / d_min).ln() / n as f64;
    (0..n)
        .map(|k| {
            let lo = d_min * (ratio * k as f64).exp();
            let hi = d_min * (ratio * (k + 1) as f64).exp();
            // Sub-integrate for count and mass.
            let sub = 64;
            let mut count = 0.0;
            let mut mass = 0.0;
            for s in 0..sub {
                let d1 = lo * ((hi / lo).ln() * s as f64 / sub as f64).exp();
                let d2 = lo * ((hi / lo).ln() * (s + 1) as f64 / sub as f64).exp();
                let dn = norm * (n_brighter(h_of_d(d1, p)) - n_brighter(h_of_d(d2, p)));
                count += dn;
                mass += dn * mass_kg((d1 * d2).sqrt());
            }
            let m_mean = if count > 0.0 { mass / count } else { 0.0 };
            SizeBin {
                d_km: (m_mean / mass_kg(1.0)).cbrt(),
                mass: m_mean / M_SUN_KG,
                count,
            }
        })
        .collect()
}

/// Total mass (M⊕) of a bin list.
pub fn total_mass_earth(bins: &[SizeBin]) -> f64 {
    bins.iter().map(|b| b.mass * b.count).sum::<f64>() / EARTH_MASS_SOLAR
}

/// Surface density (g cm⁻²) of `m_earth` spread over 2π a0 Δa (Eq. 6).
pub fn surface_density_cgs(m_earth: f64) -> f64 {
    let area_cm2 = TWO_PI * A0_AU * DELTA_A_AU * (AU_M * 100.0).powi(2);
    m_earth * EARTH_MASS_SOLAR * M_SUN_KG * 1e3 / area_cm2
}

// ---------------------------------------------------------------------------
// OSI02 rate coefficients (Appendix A)
// ---------------------------------------------------------------------------

/// Complete elliptic integrals K(k), E(k) of modulus k, by the AGM.
pub fn ellip_ke(k: f64) -> (f64, f64) {
    let mut a = 1.0;
    let mut b = (1.0 - k * k).sqrt();
    let mut c = k;
    let mut sum = 0.5 * c * c;
    let mut pow = 0.5;
    for _ in 0..40 {
        let an = 0.5 * (a + b);
        let bn = (a * b).sqrt();
        c = 0.5 * (a - b);
        pow *= 2.0;
        sum += pow * c * c;
        a = an;
        b = bn;
        if c.abs() < 1e-16 {
            break;
        }
    }
    let kk = PI / (2.0 * a);
    (kk, kk * (1.0 - sum))
}

/// The four functions I_PVS, I_QVS, I_PDF, I_QDF of Eqs. (A20)-(A23).
pub fn i_functions(beta: f64) -> [f64; 4] {
    let n = 400;
    let mut out = [0.0; 4];
    for s in 0..n {
        let l = (s as f64 + 0.5) / n as f64;
        let l2 = l * l;
        let (kl, el) = ellip_ke((3.0 * (1.0 - l2)).sqrt() / 2.0);
        let den = beta + (1.0 / beta - beta) * l2;
        let f = 1.0 + 3.0 * l2;
        out[0] += (5.0 * kl - 12.0 * (1.0 - l2) / f * el) / den;
        out[1] += (kl - 12.0 * l2 / f * el) / den;
        out[2] += (1.0 - l2) / f * el / den;
        out[3] += l2 / f * el / den;
    }
    out.map(|x| x / n as f64)
}

/// Tabulated I-functions on a log grid in β.
pub struct ITable {
    ln_b0: f64,
    d_ln_b: f64,
    vals: Vec<[f64; 4]>,
}

impl Default for ITable {
    fn default() -> Self {
        Self::new()
    }
}

impl ITable {
    pub fn new() -> Self {
        let (b0, b1, n) = (1e-3f64, 1e3f64, 481);
        let ln_b0 = b0.ln();
        let d_ln_b = (b1.ln() - ln_b0) / (n - 1) as f64;
        let vals = (0..n)
            .map(|k| i_functions((ln_b0 + d_ln_b * k as f64).exp()))
            .collect();
        Self {
            ln_b0,
            d_ln_b,
            vals,
        }
    }

    pub fn eval(&self, beta: f64) -> [f64; 4] {
        let x = ((beta.ln() - self.ln_b0) / self.d_ln_b).clamp(0.0, (self.vals.len() - 2) as f64);
        let k = x.floor() as usize;
        let w = x - k as f64;
        let (a, b) = (self.vals[k], self.vals[k + 1]);
        [0, 1, 2, 3].map(|j| a[j] * (1.0 - w) + b[j] * w)
    }
}

/// Bridged Rayleigh-averaged coefficients ⟨P_VS⟩, ⟨Q_VS⟩, ⟨P_DF⟩, ⟨Q_DF⟩
/// for Hill-scaled ⟨ẽ²⟩, ⟨ı̃²⟩ (Eqs. A1-A19).
pub fn rate_coefficients(table: &ITable, e2: f64, i2: f64) -> [f64; 4] {
    let (es, is) = (e2.sqrt(), i2.sqrt());
    let beta = is / es;
    let [ipvs, iqvs, ipdf, iqdf] = table.eval(beta);
    let lam = (e2 + i2) * is / 12.0;
    let lam2 = lam * lam;
    let coul = (lam2 + 1.0).ln();
    let pvs_h = 72.0 * ipvs / (PI * es * is) * coul;
    let qvs_h = 72.0 * iqvs / (PI * es * is) * coul;
    let pdf_h = 576.0 * ipdf / (PI * es * is) * coul;
    let qdf_h = 576.0 * iqdf / (PI * es * is) * coul;
    let pvs_l = 73.0;
    let qvs_l = 4.0 * i2 + 0.2 * e2.powf(1.5) * is;
    let pdf_l = 10.0 * e2;
    let qdf_l = 10.0 * i2;
    let bridge = |x: f64| if x < 1e-8 { 1.0 } else { (1.0 + x).ln() / x };
    let c1 = bridge(10.0 * lam2 / e2);
    let c2 = bridge(10.0 * lam2 * es);
    let c3 = bridge(10.0 * lam2);
    [
        c1 * pvs_l + pvs_h,
        c2 * qvs_l + qvs_h,
        c3 * pdf_l + pdf_h,
        c3 * qdf_l + qdf_h,
    ]
}

/// A population in the stirring calculation.
#[derive(Debug, Clone, Copy)]
pub struct Species {
    /// Body mass (M☉).
    pub mass: f64,
    /// Surface number density at a0 (per AU²), already diluted if external.
    pub n_s: f64,
    /// ⟨e²⟩ and ⟨i²⟩ (rad²).
    pub e2: f64,
    pub i2: f64,
    /// Held fixed (an external stirring population).
    pub fixed: bool,
}

/// Annulus area 2π a0 Δa (AU²).
pub fn annulus_area() -> f64 {
    TWO_PI * A0_AU * DELTA_A_AU
}

fn derivatives(table: &ITable, sp: &[Species], omega: f64) -> Vec<(f64, f64)> {
    sp.iter()
        .map(|s1| {
            if s1.fixed {
                return (0.0, 0.0);
            }
            let mut de = 0.0;
            let mut di = 0.0;
            for s2 in sp {
                let h = ((s1.mass + s2.mass) / 3.0).cbrt();
                let h2 = h * h;
                let [pvs, qvs, pdf, qdf] =
                    rate_coefficients(table, (s1.e2 + s2.e2) / h2, (s1.i2 + s2.i2) / h2);
                let pre = A0_AU * A0_AU * omega * s2.n_s * h2 * h2 * s2.mass
                    / (s1.mass + s2.mass).powi(2);
                let df_e = (s2.mass * s2.e2 - s1.mass * s1.e2) / (s1.e2 + s2.e2);
                let df_i = (s2.mass * s2.i2 - s1.mass * s1.i2) / (s1.i2 + s2.i2);
                de += pre * (s2.mass * pvs + df_e * pdf);
                di += pre * (s2.mass * qvs + df_i * qdf);
            }
            (de, di)
        })
        .collect()
}

/// Integrate Eqs. (1)-(2) for `t_yr` with an adaptive Heun-Euler scheme in
/// ln⟨e²⟩, ln⟨i²⟩. Returns the final species.
pub fn evolve(mut sp: Vec<Species>, t_yr: f64) -> Vec<Species> {
    let table = ITable::new();
    let omega = TWO_PI / A0_AU.powf(1.5);
    let mut t = 0.0;
    let mut dt: f64 = 1.0;
    let tol = 1e-4;
    while t < t_yr {
        dt = dt.min(t_yr - t);
        let d1 = derivatives(&table, &sp, omega);
        let mut trial = sp.clone();
        for (s, d) in trial.iter_mut().zip(&d1) {
            if !s.fixed {
                s.e2 *= (dt * d.0 / s.e2).exp();
                s.i2 *= (dt * d.1 / s.i2).exp();
            }
        }
        let d2 = derivatives(&table, &trial, omega);
        let mut err: f64 = 0.0;
        let mut next = sp.clone();
        for k in 0..sp.len() {
            if sp[k].fixed {
                continue;
            }
            let ye1 = d1[k].0 / sp[k].e2;
            let ye2 = d2[k].0 / trial[k].e2;
            let yi1 = d1[k].1 / sp[k].i2;
            let yi2 = d2[k].1 / trial[k].i2;
            err = err
                .max((0.5 * dt * (ye2 - ye1)).abs())
                .max((0.5 * dt * (yi2 - yi1)).abs());
            next[k].e2 = sp[k].e2 * (0.5 * dt * (ye1 + ye2)).exp();
            next[k].i2 = sp[k].i2 * (0.5 * dt * (yi1 + yi2)).exp();
        }
        if err <= tol {
            t += dt;
            sp = next;
        }
        let fac = 0.9 * (tol / err.max(1e-30)).sqrt();
        dt *= fac.clamp(0.2, 4.0);
    }
    sp
}

/// Cold-belt bins of Sec. 2 (14 log bins, D = 5-300 km), as field species.
pub fn cold_species(bins: &[SizeBin]) -> Vec<Species> {
    let area = annulus_area();
    bins.iter()
        .map(|b| Species {
            mass: b.mass,
            n_s: b.count / area,
            e2: E0 * E0,
            i2: E0 * E0,
            fixed: false,
        })
        .collect()
}

/// Final rms inclination (degrees) of the largest cold bin after
/// self-stirring for 4.5 Gyr, Sec. 2.
pub fn self_stirring_irms_deg(bins: &[SizeBin]) -> f64 {
    let out = evolve(cold_species(bins), T_STIR_YR);
    out.last().map_or(0.0, |s| s.i2.sqrt() / DEG2RAD)
}

/// Same, with the whole belt mass concentrated in the largest bin.
pub fn single_bin_irms_deg(bins: &[SizeBin]) -> f64 {
    let m_tot: f64 = bins.iter().map(|b| b.mass * b.count).sum();
    let top = bins.last().copied().expect("bins");
    let single = [SizeBin {
        count: m_tot / top.mass,
        ..top
    }];
    self_stirring_irms_deg(&single)
}

/// Hot-population parameters of Sec. 3.
pub const HOT_NORM: f64 = 2.2;
pub const HOT_E: f64 = 0.15;
pub const HOT_I_DEG: f64 = 15.0;
pub const SIGMA_I_CC_DEG: f64 = 1.7;
pub const N_DWARFS: f64 = 5.0;
pub const D_DWARF_KM: f64 = 2000.0;

/// f_overlap = σ_i,CC / σ_i,h (Eq. 7).
pub fn f_overlap() -> f64 {
    SIGMA_I_CC_DEG / HOT_I_DEG
}

/// rms inclination (degrees) of a cold test body (D = 100 km) after 4.5 Gyr
/// of stirring by the fixed hot population (Eq. 9). `with_dwarfs` toggles
/// the five D = 2000 km bodies.
pub fn hot_stirring_irms_deg(with_dwarfs: bool) -> f64 {
    let area = annulus_area();
    let f = f_overlap();
    let e2 = HOT_E * HOT_E;
    let i2 = (HOT_I_DEG * DEG2RAD).powi(2);
    let mut sp: Vec<Species> = size_bins(5.0, 300.0, 14, ALBEDO_HOT, HOT_NORM)
        .iter()
        .map(|b| Species {
            mass: b.mass,
            n_s: f * b.count / area,
            e2,
            i2,
            fixed: true,
        })
        .collect();
    if with_dwarfs {
        sp.push(Species {
            mass: mass_kg(D_DWARF_KM) / M_SUN_KG,
            n_s: f * N_DWARFS / area,
            e2,
            i2,
            fixed: true,
        });
    }
    sp.push(Species {
        mass: mass_kg(100.0) / M_SUN_KG,
        n_s: 0.0,
        e2: E0 * E0,
        i2: E0 * E0,
        fixed: false,
    });
    let out = evolve(sp, T_STIR_YR);
    out.last().map_or(0.0, |s| s.i2.sqrt() / DEG2RAD)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn elliptic_integrals_known_values() {
        // K(0) = E(0) = π/2; K(1/√2) = 1.854075, E(1/√2) = 1.350644.
        let (k0, e0) = ellip_ke(0.0);
        assert!((k0 - PI / 2.0).abs() < 1e-12 && (e0 - PI / 2.0).abs() < 1e-12);
        let (k, e) = ellip_ke(0.5f64.sqrt());
        assert!((k - 1.854_075).abs() < 1e-5, "{k}");
        assert!((e - 1.350_644).abs() < 1e-5, "{e}");
    }

    #[test]
    fn h_of_d_matches_eq5() {
        // 13.94 − 2.5 log10(0.15 · 150²) = 5.119.
        let h = h_of_d(300.0, ALBEDO_COLD);
        assert!((h - 5.119).abs() < 1e-3, "{h}");
    }
}
