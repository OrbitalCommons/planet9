//! The two V-band albedo estimates of Russell & White (2025), Sect. 5.
//!
//! Both start from the geometric V albedos of the giant planets in Mallama,
//! Krobusek & Pavlov, "Comprehensive wide-band magnitudes and albedos for the
//! planets" (Icarus; arXiv:1609.05048, Table 7, Johnson-Cousins V column),
//! which the paper cites as "Mallama et al., (2016)".
//!
//! - Method (a): the mean of Uranus and Neptune, (0.488 + 0.442)/2 = 0.465.
//! - Method (b): a two-parameter power law A(r) = c·r^k fitted to all four
//!   giant planets against heliocentric distance and extrapolated to the
//!   630 au aphelion. Fig. 1's legend prints the fit, A(r) = 0.6343 r^−0.1002
//!   with R² = 0.9112, and Sect. 5 the extrapolated A9 = 0.333.
//!
//! Here the fit is an ordinary least-squares line through (ln a, ln A), with
//! the semi-major axes from p9-core's [`GIANT_PLANETS`]; R² is taken in the
//! same log space. The paper does not name its fitting method; this one
//! reproduces all four printed digits of both coefficients and of R².

use p9_core::initial_conditions::giant_planets::GIANT_PLANETS;

/// Geometric V-band albedos of Jupiter, Saturn, Uranus and Neptune (Mallama,
/// Krobusek & Pavlov, Table 7, Johnson-Cousins V). Input data.
pub const GIANT_V_ALBEDO: [f64; 4] = [0.538, 0.499, 0.488, 0.442];

/// A power law A(r) = `coeff`·r^`exponent` and its R² in log space.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PowerLaw {
    pub coeff: f64,
    pub exponent: f64,
    pub r_squared: f64,
}

impl PowerLaw {
    /// Albedo at heliocentric distance `r_au`.
    pub fn at(&self, r_au: f64) -> f64 {
        self.coeff * r_au.powf(self.exponent)
    }
}

/// Method (a): the mean V albedo of Uranus and Neptune.
pub fn uranus_neptune_mean() -> f64 {
    0.5 * (GIANT_V_ALBEDO[2] + GIANT_V_ALBEDO[3])
}

/// Method (b): least-squares power law of the giant planets' V albedo
/// against semi-major axis.
pub fn giant_power_law() -> PowerLaw {
    let x: Vec<f64> = GIANT_PLANETS.iter().map(|&(_, a)| a.ln()).collect();
    let y: Vec<f64> = GIANT_V_ALBEDO.iter().map(|p| p.ln()).collect();
    let n = x.len() as f64;
    let mx = x.iter().sum::<f64>() / n;
    let my = y.iter().sum::<f64>() / n;
    let sxy: f64 = x.iter().zip(&y).map(|(xi, yi)| (xi - mx) * (yi - my)).sum();
    let sxx: f64 = x.iter().map(|xi| (xi - mx).powi(2)).sum();
    let syy: f64 = y.iter().map(|yi| (yi - my).powi(2)).sum();
    let exponent = sxy / sxx;
    let intercept = my - exponent * mx;
    let ss_res: f64 = x
        .iter()
        .zip(&y)
        .map(|(xi, yi)| (yi - intercept - exponent * xi).powi(2))
        .sum();
    PowerLaw {
        coeff: intercept.exp(),
        exponent,
        r_squared: 1.0 - ss_res / syy,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uranus_neptune_mean_is_0_465() {
        assert!((uranus_neptune_mean() - 0.465).abs() < 1e-12);
    }

    #[test]
    fn power_law_falls_with_distance() {
        let fit = giant_power_law();
        assert!(fit.exponent < 0.0 && fit.r_squared > 0.0 && fit.r_squared < 1.0);
    }
}
