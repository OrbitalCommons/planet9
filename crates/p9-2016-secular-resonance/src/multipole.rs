//! The Legendre (multipole) coefficients h_k of the doubly averaged
//! interaction between a particle and Planet Nine, Beust (2016) Eq. (2) and
//! Appendix A, Eq. (A.8):
//!
//! ```text
//!     h_k = 1/(4π²) ∫∫ (r/a')^k (r'/a')^(−k−1) P_k(cos β) dl dl'
//! ```
//!
//! where r, r' are the heliocentric distances of the particle and the planet,
//! l, l' their mean anomalies and β the angle between the two radius vectors
//! (coplanar orbits). The secular disturbing function is −(G m'/a') Σ h_k.
//! Beust's Table 1 lists h_2 to h_50 for four particle orbits (a = 450 and
//! 150 AU, e = 0.1 and 0.6) against a' = 700 AU, e' = 0.6, Δϖ = 0, to show
//! that the series diverges once the orbits cross.
//!
//! The double integral is evaluated on a uniform grid in both eccentric
//! anomalies (dl = (1 − e cos E) dE): the integrand is smooth and periodic,
//! so the trapezoid rule converges geometrically. All orders come from one
//! pass with the Legendre recurrence.

use std::f64::consts::TAU;

/// One orbit of the pair: semi-major axis (AU), eccentricity, longitude of
/// perihelion (rad).
#[derive(Debug, Clone, Copy)]
pub struct PlanarOrbit {
    pub a: f64,
    pub e: f64,
    pub varpi: f64,
}

impl PlanarOrbit {
    /// Radius, true longitude and mean-anomaly weight at `n` eccentric
    /// anomalies spaced evenly on [0, 2π), offset by half a step.
    fn samples(&self, n: usize) -> Vec<(f64, f64, f64)> {
        (0..n)
            .map(|j| {
                let ecc = (j as f64 + 0.5) * TAU / n as f64;
                let r = self.a * (1.0 - self.e * ecc.cos());
                let f = 2.0
                    * ((1.0 + self.e).sqrt() * (0.5 * ecc).sin())
                        .atan2((1.0 - self.e).sqrt() * (0.5 * ecc).cos());
                (r, self.varpi + f, (1.0 - self.e * ecc.cos()) / n as f64)
            })
            .collect()
    }
}

/// h_0 ..= h_`k_max` for an inner orbit `inner` and the perturber `outer`,
/// with `n` eccentric-anomaly points per orbit. Index k holds h_k; h_0 and
/// h_1 are included for completeness (h_0 = 1, and h_1 = 0 is removed by the
/// indirect term in the paper's expansion).
pub fn multipole_coefficients(
    inner: &PlanarOrbit,
    outer: &PlanarOrbit,
    k_max: usize,
    n: usize,
) -> Vec<f64> {
    let inner_pts = inner.samples(n);
    let outer_pts = outer.samples(n);
    let mut h = vec![0.0; k_max + 1];
    for &(r, lon, w) in &inner_pts {
        for &(rp, lonp, wp) in &outer_pts {
            let c = (lon - lonp).cos();
            let rho = r / outer.a;
            let sigma = outer.a / rp;
            let weight = w * wp * sigma;
            // P_k(c) by recurrence, times rho^k sigma^k.
            let (mut p_prev, mut p) = (1.0, c);
            let mut scale = 1.0;
            h[0] += weight;
            for (k, hk) in h.iter_mut().enumerate().skip(1) {
                scale *= rho * sigma;
                if k > 1 {
                    let kf = (k - 1) as f64;
                    let next = ((2.0 * kf + 1.0) * c * p - kf * p_prev) / (kf + 1.0);
                    p_prev = p;
                    p = next;
                }
                *hk += weight * scale * p;
            }
        }
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    fn pair(a: f64, e: f64) -> (PlanarOrbit, PlanarOrbit) {
        (
            PlanarOrbit { a, e, varpi: 0.0 },
            PlanarOrbit {
                a: 700.0,
                e: 0.6,
                varpi: 0.0,
            },
        )
    }

    /// The paper's closed forms (A.9) and (A.10) for h_2 and h_3 at Δϖ = 0.
    /// (A.11) for h_4 is checked separately below.
    #[test]
    fn low_orders_match_the_papers_closed_forms() {
        for &(a, e) in &[(150.0, 0.1), (150.0, 0.6), (450.0, 0.1), (450.0, 0.6)] {
            let (inner, outer) = pair(a, e);
            let h = multipole_coefficients(&inner, &outer, 4, 256);
            let (x, ep) = (a / 700.0, 0.6_f64);
            let s = 1.0 - ep * ep;
            let h2 = 0.25 * x.powi(2) * (1.5 * e * e + 1.0) / s.powf(1.5);
            let h3 = -3.0 / 16.0 * x.powi(3) * e * ep * (3.75 * e * e + 5.0) / s.powf(2.5);
            assert_relative_eq!(h[0], 1.0, max_relative = 1e-12);
            assert!(h[1].abs() < 1e-12);
            assert_relative_eq!(h[2], h2, max_relative = 1e-10);
            assert_relative_eq!(h[3], h3, max_relative = 1e-10);
        }
    }

    /// (A.11) as printed: h_4 = (a/a')⁴ (1 − e'²)^(-7/2) [ (15/256)(21e²/2 + 1)
    /// e² e'² cos 2Δϖ + (9/64)(15e⁴/8 + 5e² + 1)(1 + 3e'²/2) ]. The integral
    /// (A.8), and Table 1's four h_4 values, need 21 in place of the
    /// printed 1 in the first bracket; the printed form is 2-18% low here.
    #[test]
    fn a11_needs_21_where_it_prints_1() {
        let published_h4 = [(450.0, 0.1, 0.189), (450.0, 0.6, 0.690)];
        for &(a, e) in &[(150.0, 0.1), (150.0, 0.6), (450.0, 0.1), (450.0, 0.6)] {
            let (inner, outer) = pair(a, e);
            let h4 = multipole_coefficients(&inner, &outer, 4, 256)[4];
            let (x, ep) = (a / 700.0, 0.6_f64);
            let closed = |c: f64| {
                x.powi(4) / (1.0 - ep * ep).powf(3.5)
                    * (15.0 / 256.0 * (10.5 * e * e + c) * e * e * ep * ep
                        + 9.0 / 64.0
                            * (15.0 / 8.0 * e.powi(4) + 5.0 * e * e + 1.0)
                            * (1.0 + 1.5 * ep * ep))
            };
            assert_relative_eq!(h4, closed(21.0), max_relative = 1e-10);
            assert!((closed(1.0) / h4 - 1.0).abs() > 0.015);
        }
        for (a, e, printed) in published_h4 {
            let (inner, outer) = pair(a, e);
            let h4 = multipole_coefficients(&inner, &outer, 4, 256)[4];
            assert_relative_eq!(h4, printed, max_relative = 0.005);
        }
    }

    #[test]
    fn high_orders_are_converged_in_the_grid() {
        let (inner, outer) = pair(450.0, 0.6);
        let coarse = multipole_coefficients(&inner, &outer, 50, 384);
        let fine = multipole_coefficients(&inner, &outer, 50, 768);
        for k in [10, 20, 50] {
            assert_relative_eq!(coarse[k], fine[k], max_relative = 1e-9);
        }
    }
}
