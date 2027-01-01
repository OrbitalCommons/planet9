//! The ϖ-ω correlation of Section 4.1: "Using a linear Pearson correlation,
//! we find a Pearson correlation coefficient of 0.82 using a sample size of
//! 15 ETNOs with a > 150 AU and q > 35 AU" (significant at about 99.99%).
//!
//! The paper does not list the 15 objects or say where it cuts the angles.
//! Table 3 (MPC, July 2016) has 14 objects with a > 150 AU and q > 35 AU as
//! printed. Two candidates for the 15th:
//!
//! - 2014 FE72 (Table 2: q = 36.3 AU, a = 2155 AU) meets the cut but is not
//!   in Table 3, and its ω = 134° contradicts the Conclusions' "all 15
//!   objects with q > 35 and a > 150 AU having arguments of perihelion
//!   between 290 and 40 degrees";
//! - 2013 UH15 (Table 3: q = 35.0 AU as printed) has ω = 283°, but Sect. 6.3
//!   says its perihelion is below 35 AU.
//!
//! A linear correlation of angles also depends on where each angle is cut:
//! with ω on [0°, 360°) as tabulated the two groups give a negative r; cut at
//! 180° (so the 290°-40° cluster is contiguous) the sign is positive. This
//! module evaluates every combination; none is the paper's stated sample.

use crate::discoveries::{OUTER_OORT_NAME, SHEPPARD_2016_DISCOVERIES};
use crate::sample::{clustering_sample, TABLE3};

/// Pearson product-moment correlation of two equal-length samples.
pub fn pearson_r(x: &[f64], y: &[f64]) -> f64 {
    assert_eq!(x.len(), y.len());
    assert!(x.len() > 2);
    let n = x.len() as f64;
    let mx = x.iter().sum::<f64>() / n;
    let my = y.iter().sum::<f64>() / n;
    let (mut sxy, mut sxx, mut syy) = (0.0, 0.0, 0.0);
    for (a, b) in x.iter().zip(y) {
        sxy += (a - mx) * (b - my);
        sxx += (a - mx) * (a - mx);
        syy += (b - my) * (b - my);
    }
    sxy / (sxx * syy).sqrt()
}

/// Two-sided 95% interval on a correlation coefficient by the Fisher z
/// transform: tanh(atanh r ± 1.96 / sqrt(n − 3)).
pub fn fisher_z_95(r: f64, n: usize) -> (f64, f64) {
    assert!(n > 3);
    let z = r.atanh();
    let half = 1.959_963_984_540_054 / ((n - 3) as f64).sqrt();
    ((z - half).tanh(), (z + half).tanh())
}

/// Which object, if any, is added to the 14 Table 3 objects.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FifteenthObject {
    None,
    Fe72,
    Uh15,
}

/// Where ω is cut before correlating; ϖ stays on [0°, 360°) throughout.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OmegaCut {
    /// ω on [0°, 360°), as printed.
    Printed,
    /// ω on (−180°, 180°], which keeps the 290°-40° cluster contiguous.
    Centred,
}

/// (ϖ, ω) in degrees for one reading of the sample.
pub fn sample_angles(extra: FifteenthObject, cut: OmegaCut) -> Vec<(f64, f64)> {
    let mut rows: Vec<(f64, f64)> = clustering_sample()
        .iter()
        .map(|o| (o.omega_deg, o.node_deg))
        .collect();
    match extra {
        FifteenthObject::None => {}
        FifteenthObject::Fe72 => {
            let fe72 = SHEPPARD_2016_DISCOVERIES
                .iter()
                .find(|o| o.name == OUTER_OORT_NAME)
                .expect("2014 FE72 is in Table 2");
            rows.push((fe72.omega_deg, fe72.omega_big_deg));
        }
        FifteenthObject::Uh15 => {
            let uh15 = TABLE3
                .iter()
                .find(|o| o.name == "2013 UH15")
                .expect("2013 UH15 is in Table 3");
            rows.push((uh15.omega_deg, uh15.node_deg));
        }
    }
    rows.iter()
        .map(|&(w, node)| {
            let varpi = (w + node).rem_euclid(360.0);
            let omega = match cut {
                OmegaCut::Printed => w.rem_euclid(360.0),
                OmegaCut::Centred if w > 180.0 => w - 360.0,
                OmegaCut::Centred => w,
            };
            (varpi, omega)
        })
        .collect()
}

/// Pearson r of ϖ against ω for one reading, with its sample size.
pub fn varpi_omega_r(extra: FifteenthObject, cut: OmegaCut) -> (f64, usize) {
    let pairs = sample_angles(extra, cut);
    let (x, y): (Vec<f64>, Vec<f64>) = pairs.into_iter().unzip();
    (pearson_r(&x, &y), x.len())
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn pearson_and_fisher_basics() {
        let x = [1.0, 2.0, 3.0, 4.0, 5.0];
        assert_relative_eq!(pearson_r(&x, &[2.0, 4.0, 6.0, 8.0, 10.0]), 1.0);
        assert_relative_eq!(pearson_r(&x, &[5.0, 4.0, 3.0, 2.0, 1.0]), -1.0);
        let (lo, hi) = fisher_z_95(0.5, 28);
        assert!(lo < 0.5 && hi > 0.5);
        // Symmetric in z: atanh(lo) + atanh(hi) = 2 atanh(r).
        assert_relative_eq!(
            lo.atanh() + hi.atanh(),
            2.0 * 0.5_f64.atanh(),
            epsilon = 1e-12
        );
    }

    #[test]
    fn readings_have_the_stated_sizes_and_signs() {
        use FifteenthObject::*;
        use OmegaCut::*;
        assert_eq!(varpi_omega_r(None, Printed).1, 14);
        for extra in [Fe72, Uh15] {
            let (printed, n) = varpi_omega_r(extra, Printed);
            let (centred, _) = varpi_omega_r(extra, Centred);
            assert_eq!(n, 15);
            assert!(printed < 0.0 && centred > 0.0);
        }
    }
}
