//! The paper's observational test (Brown & Mathur 2023, Sect. 4 and S.I.
//! Sect. F): how closely the apsidal vectors of the six stable Sedna-family
//! objects of Batygin et al. (2019) line up with the Galactic-centre
//! direction n̂_G.
//!
//! For each object the apsidal vector α̂ is the unit vector from the Sun to
//! perihelion (the paper's Eq. F112). The paper reports the mean of α̂·n̂_G
//! (−0.68) and a Kolmogorov-Smirnov test of u = (1 + α̂·n̂_G)/2 against the
//! uniform distribution on [0, 1] that isotropic apsidal vectors would give
//! (Eq. F113): the largest deviation Δ₆ = 0.658562 and, from 300 000
//! simulated data sets, the probability 0.0045 of a larger deviation under
//! that null.
//!
//! Here α̂ comes from p9-core's element-to-state conversion at mean anomaly
//! zero, and the K-S probability is the exact finite-n distribution
//! (Marsaglia, Tsang & Wang 2003), not a simulation.

use nalgebra::Vector3;
use p9_core::constants::GM_SUN;
use p9_core::types::{elements_to_cartesian, OrbitalElements};

/// The six objects the paper uses, the Batygin et al. (2019) stable members
/// of the Sedna family (Sect. 4; S.I. Table 1, first six rows).
pub const STABLE_SIX: [&str; 6] = [
    "Sedna",
    "2015 TG387",
    "2012 VP113",
    "2004 VN112",
    "2010 GB174",
    "2014 SR349",
];

/// Unit vector from the Sun toward perihelion for an orbit with argument of
/// perihelion `omega`, inclination `inc` and node `node` (radians, in the
/// frame the elements are referred to).
pub fn apsidal_vector(omega: f64, inc: f64, node: f64) -> Vector3<f64> {
    let perihelion = OrbitalElements {
        a: 1.0,
        e: 0.5,
        i: inc,
        omega,
        omega_big: node,
        mean_anomaly: 0.0,
    };
    elements_to_cartesian(&perihelion, GM_SUN).pos.normalize()
}

/// Two-sided Kolmogorov-Smirnov distance of a sample from the uniform
/// distribution on [0, 1]: max over u of |F_n(u) − u|.
pub fn ks_uniform_distance(u: &[f64]) -> f64 {
    let mut sorted = u.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let n = sorted.len() as f64;
    sorted
        .iter()
        .enumerate()
        .map(|(i, &x)| ((i + 1) as f64 / n - x).max(x - i as f64 / n))
        .fold(0.0, f64::max)
}

/// Exact P(D_n ≥ d) for the two-sided K-S distance of `n` uniform draws, by
/// the Durbin matrix method of Marsaglia, Tsang & Wang (2003, J. Stat.
/// Softw. 8, 18). Intended for small n (no exponent rescaling).
pub fn ks_exact_p_value(d: f64, n: usize) -> f64 {
    assert!(n > 0 && n <= 100, "exact K-S p-value is for small samples");
    if d <= 0.0 {
        return 1.0;
    }
    if d >= 1.0 {
        return 0.0;
    }
    let nd = n as f64 * d;
    let k = nd.floor() as usize + 1;
    let m = 2 * k - 1;
    let h = k as f64 - nd;
    let mut hm = vec![vec![0.0; m]; m];
    for (i, row) in hm.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            *v = if i + 1 >= j { 1.0 } else { 0.0 };
        }
    }
    for i in 0..m {
        hm[i][0] -= h.powi(i as i32 + 1);
        hm[m - 1][i] -= h.powi((m - i) as i32);
    }
    if 2.0 * h - 1.0 > 0.0 {
        hm[m - 1][0] += (2.0 * h - 1.0).powi(m as i32);
    }
    for (i, row) in hm.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            if i + 1 > j {
                for g in 1..=(i + 1 - j) {
                    *v /= g as f64;
                }
            }
        }
    }
    let mul = |a: &Vec<Vec<f64>>, b: &Vec<Vec<f64>>| -> Vec<Vec<f64>> {
        (0..m)
            .map(|i| {
                (0..m)
                    .map(|j| (0..m).map(|l| a[i][l] * b[l][j]).sum())
                    .collect()
            })
            .collect()
    };
    let mut q = hm.clone();
    for _ in 1..n {
        q = mul(&q, &hm);
    }
    let mut s = q[k - 1][k - 1];
    for i in 1..=n {
        s *= i as f64 / n as f64;
    }
    (1.0 - s).clamp(0.0, 1.0)
}

/// The alignment statistics of one sample of apsidal vectors against n̂.
#[derive(Debug, Clone, PartialEq)]
pub struct Alignment {
    /// α̂·n̂ per object, in input order.
    pub dots: Vec<f64>,
    /// Mean of α̂·n̂ (the paper's alignment parameter).
    pub mean_dot: f64,
    /// K-S distance of u = (1 + α̂·n̂)/2 from uniform.
    pub ks_distance: f64,
    /// Exact probability of a K-S distance at least this large under the
    /// isotropic null.
    pub ks_p_value: f64,
}

/// Alignment statistics of orbits given as (ω, i, Ω) in radians, referred to
/// the same frame as `n_hat`.
pub fn alignment(angles: &[(f64, f64, f64)], n_hat: &Vector3<f64>) -> Alignment {
    let n_hat = n_hat.normalize();
    let dots: Vec<f64> = angles
        .iter()
        .map(|&(w, i, node)| apsidal_vector(w, i, node).dot(&n_hat))
        .collect();
    let u: Vec<f64> = dots.iter().map(|x| 0.5 * (1.0 + x)).collect();
    let ks_distance = ks_uniform_distance(&u);
    Alignment {
        mean_dot: dots.iter().sum::<f64>() / dots.len() as f64,
        ks_p_value: ks_exact_p_value(ks_distance, dots.len()),
        ks_distance,
        dots,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    /// One-sided exact tail (Smirnov; Birnbaum & Tingey 1951). For d ≥ 1/2
    /// the two one-sided events are disjoint, so the two-sided tail is twice
    /// this: an independent check of the matrix method.
    fn one_sided_tail(d: f64, n: usize) -> f64 {
        let nf = n as f64;
        let mut binom = 1.0;
        let mut sum = 0.0;
        for j in 0..=((nf * (1.0 - d)).floor() as usize) {
            if j > 0 {
                binom *= (n - j + 1) as f64 / j as f64;
            }
            let jf = j as f64;
            sum +=
                binom * (1.0 - d - jf / nf).powi((n - j) as i32) * (d + jf / nf).powi(j as i32 - 1);
        }
        d * sum
    }

    #[test]
    fn exact_p_value_matches_the_one_sided_formula_above_one_half() {
        for &(d, n) in &[(0.55, 6), (0.658562, 6), (0.7, 6), (0.6, 10), (0.52, 4)] {
            assert_relative_eq!(
                ks_exact_p_value(d, n),
                2.0 * one_sided_tail(d, n),
                max_relative = 1e-10
            );
        }
    }

    #[test]
    fn exact_p_value_at_small_d_is_near_one_and_monotone() {
        let mut last = 1.0;
        for k in 1..20 {
            let p = ks_exact_p_value(0.05 * k as f64, 6);
            assert!(p <= last + 1e-12 && (0.0..=1.0).contains(&p));
            last = p;
        }
        // P(D_1 >= d) = 2(1 - d) for one draw with d >= 1/2.
        assert_relative_eq!(ks_exact_p_value(0.8, 1), 0.4, max_relative = 1e-12);
    }

    #[test]
    fn apsidal_vector_is_the_papers_eq_f112() {
        let (w, i, node) = (0.7_f64, 0.4_f64, 2.1_f64);
        let f112 = Vector3::new(
            w.cos() * node.cos() - w.sin() * node.sin() * i.cos(),
            w.cos() * node.sin() + w.sin() * node.cos() * i.cos(),
            w.sin() * i.sin(),
        );
        assert!((apsidal_vector(w, i, node) - f112).norm() < 1e-12);
    }

    /// Method check on the paper's own inputs (S.I. Table 1 angles and the
    /// S.I. Sect. F n̂_G at β = −5.5°, λ = 266.4°): the K-S distance comes
    /// out as the printed Δ₆ = 0.658562, and its exact tail probability
    /// lies within the Monte Carlo error of the printed 0.0045 (300 000
    /// draws: ±0.00012). The mean is −0.667; the paper prints −0.68, which
    /// its Table 2 angles (mean of cos A_K = −0.683) give but its Table 1
    /// elements do not. Not the graded number: the film grades catalogue
    /// elements, not the paper's table.
    #[test]
    fn papers_table_1_reproduces_its_printed_ks_distance() {
        let table1 = [
            (311.1, 11.9, 144.2),
            (118.0, 11.7, 300.8),
            (293.5, 24.1, 90.7),
            (326.8, 25.6, 66.0),
            (347.0, 21.6, 130.9),
            (340.0, 18.0, 34.8),
        ];
        let angles: Vec<(f64, f64, f64)> = table1
            .iter()
            .map(|&(w, i, n): &(f64, f64, f64)| (w.to_radians(), i.to_radians(), n.to_radians()))
            .collect();
        let (lam, beta) = (266.4_f64.to_radians(), (-5.5_f64).to_radians());
        let n_g = Vector3::new(beta.cos() * lam.cos(), beta.cos() * lam.sin(), beta.sin());
        let a = alignment(&angles, &n_g);
        assert!((a.ks_distance - 0.658562).abs() < 5e-7, "{}", a.ks_distance);
        assert!(
            (a.ks_p_value - 0.0045).abs() < 2.0 * 0.00012,
            "{}",
            a.ks_p_value
        );
        assert!((a.mean_dot + 0.667).abs() < 5e-4, "{}", a.mean_dot);
    }
}
