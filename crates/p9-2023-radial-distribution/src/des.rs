//! The Dark Energy Survey sample the paper compares with, a DES-like
//! detection bias, and the Kolmogorov–Smirnov test.
//!
//! # The observed sample
//!
//! The DES six-year TNO catalogue (Bernardinelli et al. 2022) is public:
//! `data/des_y6_tnos_a50.csv` holds its 213 objects with a > 50 au, extracted
//! from `y6_des_tnos_color.fits` of `github.com/bernardinelli/des_tno_catalog`
//! (CC BY 4.0). Cutting it as the paper does (60 < a < 200 au,
//! 35 < q < 50 au) gives 92 objects, the number in the caption of Fig. 8.
//! For 60 < a < 500 au it gives 100 against the 99 of Fig. 9, and
//! 34 scattering SDOs (25 < q < 35 au) against the 31 of Fig. 10; the file is
//! the 2023 re-release with refitted orbits.
//!
//! # The bias
//!
//! The paper biases its model with DESTNOSIM, which replays the survey's
//! exposure-by-exposure pointing history. That history is not in this
//! workspace (the simulator's repository holds it as git-lfs objects), so the
//! bias here is a reduced one built from what `p9-core` carries: the DES
//! footprint and its r-band 50% depth, with the paper's own size
//! distribution (Sect. 2). For each model orbit the detection weight is the
//! average, over mean anomaly and node, of
//! `[inside footprint] × N(H_r < H_lim(r)) / N(D > D_min)`.

use nalgebra::Vector3;
use p9_core::analysis::surveys::{des_footprint_contains, limiting_magnitude};
use p9_core::constants::GM_SUN;
use p9_core::coords::sky::ecliptic_vec_to_equatorial_deg;
use p9_core::types::{elements_to_cartesian, OrbitalElements};
use std::f64::consts::PI;

use crate::census::{Body, DETACHED_Q_MAX_AU, DETACHED_Q_MIN_AU, SDO_A_MIN_AU};

/// One DES object.
#[derive(Debug, Clone)]
pub struct DesObject {
    pub name: String,
    pub a: f64,
    pub e: f64,
    pub i_deg: f64,
    pub q: f64,
    /// Heliocentric distance at discovery, au.
    pub d: f64,
    /// Absolute r magnitude (NaN where the catalogue has none).
    pub h_r: f64,
    pub class: String,
}

const DES_CSV: &str = include_str!("../data/des_y6_tnos_a50.csv");

/// The DES six-year TNOs with a > 50 au.
pub fn des_objects() -> Vec<DesObject> {
    DES_CSV
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            let num = |k: usize| f[k].parse::<f64>().expect("DES csv number");
            DesObject {
                name: f[0].to_string(),
                a: num(1),
                e: num(2),
                i_deg: num(3),
                q: num(4),
                d: num(5),
                h_r: num(6),
                class: f[7].to_string(),
            }
        })
        .collect()
}

/// Semimajor axes of the DES detached SDOs in the paper's box:
/// 60 < a < `a_max` au, 35 < q < 50 au. Sorted.
pub fn des_detached_a(a_max: f64) -> Vec<f64> {
    des_a_in_box(SDO_A_MIN_AU, a_max, DETACHED_Q_MIN_AU, DETACHED_Q_MAX_AU)
}

/// Semimajor axes of DES objects with `a_min < a < a_max`, `q_min < q <
/// q_max`. Sorted.
pub fn des_a_in_box(a_min: f64, a_max: f64, q_min: f64, q_max: f64) -> Vec<f64> {
    let mut a: Vec<f64> = des_objects()
        .iter()
        .filter(|o| o.a > a_min && o.a < a_max && o.q > q_min && o.q < q_max)
        .map(|o| o.a)
        .collect();
    a.sort_by(f64::total_cmp);
    a
}

/// Size distribution of Sect. 2: knee, ankle and minimum diameter (km), and
/// the cumulative slopes below the knee, between knee and ankle, above the
/// ankle.
pub const D_KNEE_KM: f64 = 100.0;
pub const D_ANKLE_KM: f64 = 300.0;
pub const D_MIN_KM: f64 = 70.0;
pub const Q_SMALL: f64 = 2.1;
pub const Q_INTER: f64 = 4.5;
pub const Q_LARGE: f64 = 2.0;
/// Visual albedo and the V − r offset used to get `H_r` (Sect. 2).
pub const ALBEDO: f64 = 0.05;
pub const V_MINUS_R: f64 = 0.6;

/// Cumulative number `N(> d_km)` of the broken power law, normalised to 1
/// at `D_MIN_KM`.
pub fn cumulative_size_fraction(d_km: f64) -> f64 {
    let n = |d: f64| {
        if d <= D_KNEE_KM {
            (d / D_KNEE_KM).powf(-Q_SMALL)
        } else if d <= D_ANKLE_KM {
            (d / D_KNEE_KM).powf(-Q_INTER)
        } else {
            (D_ANKLE_KM / D_KNEE_KM).powf(-Q_INTER) * (d / D_ANKLE_KM).powf(-Q_LARGE)
        }
    };
    (n(d_km.max(D_MIN_KM)) / n(D_MIN_KM)).min(1.0)
}

/// Diameter (km) of a body of absolute r magnitude `h_r`:
/// `D = 1329 km / sqrt(p_V) × 10^(-H_V / 5)` with `H_V = H_r + 0.6`.
pub fn diameter_km(h_r: f64) -> f64 {
    1329.0 / ALBEDO.sqrt() * 10f64.powf(-(h_r + V_MINUS_R) / 5.0)
}

/// Phase points per angle in the bias average.
const BIAS_GRID: usize = 24;

/// DES-like detection weight of an orbit (see the module doc). Not
/// normalised: only ratios between orbits matter.
pub fn detection_weight(body: &Body) -> f64 {
    let depth = limiting_magnitude("DES").expect("DES depth in p9-core");
    let mut sum = 0.0;
    for jm in 0..BIAS_GRID {
        // Mean anomalies at cell centres: uniform in time along the orbit.
        let mean_anomaly = 2.0 * PI * (jm as f64 + 0.5) / BIAS_GRID as f64;
        let state = elements_to_cartesian(
            &OrbitalElements {
                a: body.a,
                e: body.e,
                i: body.incl,
                omega_big: 0.0,
                omega: body.argp,
                mean_anomaly,
            },
            GM_SUN,
        );
        let r = state.pos.norm();
        // Opposition magnitude m = H + 5 log10(r (r - 1)) at the 50% depth.
        let h_lim = depth - 5.0 * (r * (r - 1.0)).log10();
        let bright = cumulative_size_fraction(diameter_km(h_lim));
        if bright == 0.0 {
            continue;
        }
        let mut inside = 0usize;
        for jn in 0..BIAS_GRID {
            let node = 2.0 * PI * (jn as f64 + 0.5) / BIAS_GRID as f64;
            let (s, c) = node.sin_cos();
            let p = &state.pos;
            let rotated = Vector3::new(c * p.x - s * p.y, s * p.x + c * p.y, p.z);
            let (ra, dec) = ecliptic_vec_to_equatorial_deg(&rotated);
            if des_footprint_contains(ra, dec) {
                inside += 1;
            }
        }
        sum += bright * inside as f64 / BIAS_GRID as f64;
    }
    sum / BIAS_GRID as f64
}

/// Result of a one-sample Kolmogorov–Smirnov test of data against a model
/// distribution.
#[derive(Debug, Clone, Copy)]
pub struct KsResult {
    /// Largest distance between the two cumulative distributions.
    pub d: f64,
    /// Probability of a distance at least this large if the data were drawn
    /// from the model.
    pub p: f64,
    /// Effective sample size used for `p`.
    pub n_eff: f64,
}

/// Kolmogorov distribution tail `Q_KS(lambda)`.
pub fn kolmogorov_q(lambda: f64) -> f64 {
    if lambda < 0.2 {
        return 1.0;
    }
    let mut sum = 0.0;
    for j in 1..=100 {
        let term = (-2.0 * (j as f64).powi(2) * lambda * lambda).exp();
        sum += if j % 2 == 1 { term } else { -term };
        if term < 1.0e-12 {
            break;
        }
    }
    (2.0 * sum).clamp(0.0, 1.0)
}

/// K-S test of `data` against a weighted `model` sample `(value, weight)`.
/// The model's finite size enters through its Kish effective size:
/// `n_eff = n_d n_m / (n_d + n_m)`, and the p-value uses the Stephens
/// small-sample correction.
pub fn ks_test(data: &[f64], model: &[(f64, f64)]) -> KsResult {
    let mut m: Vec<(f64, f64)> = model.iter().copied().filter(|x| x.1 > 0.0).collect();
    m.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut d_sorted = data.to_vec();
    d_sorted.sort_by(f64::total_cmp);
    let w_total: f64 = m.iter().map(|x| x.1).sum();
    let w2: f64 = m.iter().map(|x| x.1 * x.1).sum();
    if m.is_empty() || d_sorted.is_empty() {
        return KsResult {
            d: f64::NAN,
            p: f64::NAN,
            n_eff: 0.0,
        };
    }
    let n_d = d_sorted.len() as f64;
    let n_m = w_total * w_total / w2;
    // Walk both sorted samples, comparing the step functions at every jump.
    let (mut i, mut j) = (0usize, 0usize);
    let (mut fd, mut fm, mut d) = (0.0f64, 0.0f64, 0.0f64);
    while i < d_sorted.len() || j < m.len() {
        let x = match (d_sorted.get(i), m.get(j)) {
            (Some(&a), Some(&(b, _))) => a.min(b),
            (Some(&a), None) => a,
            (None, Some(&(b, _))) => b,
            (None, None) => break,
        };
        while i < d_sorted.len() && d_sorted[i] <= x {
            i += 1;
        }
        while j < m.len() && m[j].0 <= x {
            fm += m[j].1 / w_total;
            j += 1;
        }
        fd = fd.max(i as f64 / n_d);
        d = d.max((fd - fm).abs());
    }
    let n_eff = n_d * n_m / (n_d + n_m);
    let root = n_eff.sqrt();
    KsResult {
        d,
        p: kolmogorov_q((root + 0.12 + 0.11 / root) * d),
        n_eff,
    }
}

/// Weighted fraction of `model` with value above `x`.
pub fn fraction_above(model: &[(f64, f64)], x: f64) -> f64 {
    let total: f64 = model.iter().map(|m| m.1).sum();
    if total == 0.0 {
        return f64::NAN;
    }
    model.iter().filter(|m| m.0 > x).map(|m| m.1).sum::<f64>() / total
}

/// `(a, weight)` pairs for a set of bodies: unit weights if `biased` is
/// false, DES-like detection weights otherwise.
pub fn weighted_a(bodies: &[Body], biased: bool) -> Vec<(f64, f64)> {
    bodies
        .iter()
        .map(|b| (b.a, if biased { detection_weight(b) } else { 1.0 }))
        .collect()
}
