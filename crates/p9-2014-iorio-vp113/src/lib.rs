//! Reproduction of Iorio (2014), "Planet X revamped after the discovery of
//! the Sedna-like object 2012 VP113?" (arXiv:1404.0258; MNRAS 444, L78).
//!
//! # What the paper does
//!
//! Trujillo & Sheppard (2014) proposed a super-Earth of 2-15 M_earth at
//! 200-300 au to explain the clustering of arguments of perihelion. This
//! two-page letter takes the lower bounds on the distance of a 0.7 M_earth
//! body that Iorio (2012) drew from planetary perihelion precessions,
//! tightens them with the supplementary precessions of Mars and Saturn from
//! Pitjeva & Pitjev (2013), and rescales them to the proposed masses with
//! `d_X ~ (m_X / d varpi)^(1/3)`.
//!
//! # Headline numbers (all from the paper, Section 2 and abstract)
//!
//! | quantity | published |
//! |---|---|
//! | lower bound on d_X, 0.7 M_earth, from Mars and Saturn | 350-400 au |
//! | lower bound on d_X, 2 M_earth | 496-570 au |
//! | lower bound on d_X, 15 M_earth | 970-1111 au |
//! | New Horizons, 10 m range residuals, 0.7 M_earth | about 4700 au |
//!
//! # What we compute
//!
//! 1. The rescaling, which is arithmetic: 350-400 au times `(2/0.7)^(1/3)`
//!    and `(15/0.7)^(1/3)`. It gives 497-568 and 972-1111 au.
//! 2. The updated 350-400 au estimate, which the paper does not derive.
//!    The cited Iorio (2012) figure uses older inputs, not these bounds. We rebuild it from the tidal-precession
//!    model of the `p9-2009-iorio-saturn` crate (the Gauss-equation average
//!    of Iorio's own papers) and the Pitjeva & Pitjev (2013) uncertainties,
//!    which the letter cites but does not print; they are quoted in
//!    [`published::PP2013_SIGMA_MAS_CY`] from Table 4 of that paper
//!    (arXiv:1306.3043). For a body in the ecliptic at right angles to the
//!    planet's apsidal line, where the precession is most retrograde, the
//!    1-sigma bounds are 346 au (Mars) and 371 au (Saturn); along the apsidal
//!    line, where it is prograde and 1.5 times faster, 396 and 425 au. That
//!    is the published 350-400 au to within 1% at the low end and 6% at the
//!    high end.
//!
//! What the published range hides: the precession changes sign with the
//! direction of X, so each planet has four ecliptic longitudes at which it
//! gives no bound at all. Taking the stronger of Mars and Saturn at each
//! longitude (the paper's "combined use"), the bound is at least 350 au over
//! 72% of the ecliptic (median 372 au) but falls to 244 au in its weakest
//! direction; see [`combined_bound_au`] and the headline tests. Rescaled to
//! 2 M_earth that weakest bound is 346 au, so the Trujillo & Sheppard body
//! at 300 au is still excluded at every ecliptic longitude, by 1.5 sigma in
//! the weakest direction and by 5 sigma or more in the favourable ones.
//!
//! # Directional-summary trace
//!
//! Pitjeva & Pitjev (2013), immediately after Table 4, explicitly suggest
//! using the uncertainties as upper limits, so the sigma-only convention
//! has a source. The 2014 letter does not define its approximate 350-400 AU
//! interval as an extremum or quantile. At latitude 0/5/10 degrees the
//! computed minima remain 243.60/243.82/244.98 AU, with medians
//! 371.92/370.97/368.80 AU. Taking |central value| + sigma gives a 207.97 AU
//! minimum; imposing the full signed central-value +/- sigma intervals gives
//! the same minimum but a 500.06 AU median. Neither yields a uniform 350 AU
//! floor. The original method of summarizing the updated directional map
//! remains unspecified; changing to the median merely to match is unjustified.
//! No numerical model or ledger verdict changes in this trace. Run
//! `cargo run --release -p p9-2014-iorio-vp113 --example directional_summary`;
//! see `reports/numerics/vp113-directional-summary.md`.
//!
//! The New Horizons figure is carried over from Iorio (2013), which says
//! 4,500 au; see the `p9-2013-iorio-new-horizons` crate for why that number
//! is the direct, not the tidal, pull of X.

use p9_2009_iorio_saturn::saturn_mean_elements;
use p9_core::analysis::tidal::{direction, distance_au, tidal_parameter, OrbitSamples};
use p9_core::constants::{DEG2RAD, EARTH_MASS_SOLAR, GM_SUN};
use p9_core::types::OrbitalElements;

/// Mars's approximate Keplerian elements at J2000, mean ecliptic and equinox of
/// J2000: JPL "Approximate Positions of the Planets", Table 1 (1800-2050),
/// <https://ssd.jpl.nasa.gov/planets/approx_pos.html>:
/// a = 1.52371034 au, e = 0.09339410, I = 1.84969142 deg, long. peri. =
/// -23.94362959 deg, long. node = 49.55953891 deg.
pub fn mars_mean_elements() -> OrbitalElements {
    let node_deg = 49.559_538_91;
    let varpi_deg = -23.943_629_59;
    OrbitalElements {
        a: 1.523_710_34,
        e: 0.093_394_10,
        i: 1.849_691_42 * DEG2RAD,
        omega_big: node_deg * DEG2RAD,
        omega: (varpi_deg - node_deg).rem_euclid(360.0) * DEG2RAD,
        mean_anomaly: 0.0,
    }
}

/// The paper's rescaling `d_X ~ (m_X / d varpi)^(1/3)` at a fixed precession
/// bound: the distance bound for `m_to` given the one for `m_from`.
pub fn rescale_distance(d_au: f64, m_from: f64, m_to: f64) -> f64 {
    d_au * (m_to / m_from).cbrt()
}

/// A planet whose perihelion constrains X: its orbit average and the bound
/// on its anomalous perihelion rate.
#[derive(Debug, Clone)]
pub struct Constraint {
    pub name: &'static str,
    samples: OrbitSamples,
    /// Longitude of perihelion, degrees.
    pub varpi_deg: f64,
    /// Upper bound on the magnitude of the anomalous rate, mas/cy.
    pub bound_mas_cy: f64,
}

impl Constraint {
    pub fn new(name: &'static str, orbit: &OrbitalElements, bound_mas_cy: f64) -> Self {
        Self {
            name,
            samples: OrbitSamples::new(orbit),
            varpi_deg: ((orbit.omega_big + orbit.omega) / DEG2RAD).rem_euclid(360.0),
            bound_mas_cy,
        }
    }

    /// Mars with the Pitjeva & Pitjev (2013) 1-sigma uncertainty.
    pub fn mars() -> Self {
        Self::new(
            "Mars",
            &mars_mean_elements(),
            published::PP2013_SIGMA_MAS_CY[0].1,
        )
    }

    /// Saturn with the Pitjeva & Pitjev (2013) 1-sigma uncertainty.
    pub fn saturn() -> Self {
        Self::new(
            "Saturn",
            &saturn_mean_elements(),
            published::PP2013_SIGMA_MAS_CY[1].1,
        )
    }

    /// Smallest distance (AU) at which a body of `mass_earth` Earth masses
    /// toward ecliptic (`lambda_deg`, `beta_deg`) keeps this planet's
    /// tidal perihelion rate, of either sign, within the bound.
    pub fn lower_bound_au(&self, mass_earth: f64, lambda_deg: f64, beta_deg: f64) -> f64 {
        let f = self
            .samples
            .rates_per_k(&direction(lambda_deg, beta_deg))
            .varpi;
        let k_max = tidal_parameter(self.bound_mas_cy, f.abs());
        distance_au(GM_SUN * EARTH_MASS_SOLAR * mass_earth, k_max)
    }

    /// Perihelion rate (mas/cy) this planet would show for a body of
    /// `mass_earth` Earth masses at `d_au` toward (`lambda_deg`,
    /// `beta_deg`).
    pub fn rate_mas_cy(&self, mass_earth: f64, d_au: f64, lambda_deg: f64, beta_deg: f64) -> f64 {
        // The bound is reached at lower_bound_au and the rate goes as d^-3.
        let d0 = self.lower_bound_au(mass_earth, lambda_deg, beta_deg);
        let sign = self
            .samples
            .rates_per_k(&direction(lambda_deg, beta_deg))
            .varpi
            .signum();
        sign * self.bound_mas_cy * (d0 / d_au).powi(3)
    }
}

/// The stronger of the Mars and Saturn bounds (AU) for a body of
/// `mass_earth` Earth masses toward (`lambda_deg`, `beta_deg`).
pub fn combined_bound_au(
    constraints: &[Constraint],
    mass_earth: f64,
    lambda_deg: f64,
    beta_deg: f64,
) -> f64 {
    constraints
        .iter()
        .map(|c| c.lower_bound_au(mass_earth, lambda_deg, beta_deg))
        .fold(0.0, f64::max)
}

/// Summary of the combined bound around the ecliptic.
#[derive(Debug, Clone, Copy)]
pub struct EclipticScan {
    pub min_au: f64,
    pub min_lambda_deg: f64,
    pub median_au: f64,
    pub max_au: f64,
    /// Fraction of longitudes at which the bound is at least the lower end
    /// of the published range for 0.7 M_earth, rescaled to this mass.
    pub fraction_above_published_floor: f64,
}

/// Scan the combined bound in ecliptic longitude at latitude `beta_deg`, in
/// 1 degree steps.
pub fn ecliptic_scan(constraints: &[Constraint], mass_earth: f64, beta_deg: f64) -> EclipticScan {
    let floor = rescale_distance(
        published::D_07_AU.0,
        published::REFERENCE_MASS_EARTH,
        mass_earth,
    );
    let mut values: Vec<(f64, f64)> = (0..360)
        .map(|l| {
            let lambda = l as f64;
            (
                combined_bound_au(constraints, mass_earth, lambda, beta_deg),
                lambda,
            )
        })
        .collect();
    let above = values.iter().filter(|(d, _)| *d >= floor).count();
    values.sort_by(|a, b| a.0.total_cmp(&b.0));
    EclipticScan {
        min_au: values[0].0,
        min_lambda_deg: values[0].1,
        median_au: values[values.len() / 2].0,
        max_au: values[values.len() - 1].0,
        fraction_above_published_floor: above as f64 / values.len() as f64,
    }
}

/// Numbers from arXiv:1404.0258v2 (Section 2 and abstract), and the
/// Pitjeva & Pitjev (2013) inputs it cites.
pub mod published {
    /// Mass of the body the 350-400 au bound refers to, Earth masses.
    pub const REFERENCE_MASS_EARTH: f64 = 0.7;
    /// Section 2: "overall tighter bounds of the order of d_X >~ 350-400 AU"
    /// for 0.7 M_earth from the perihelia of Mars and Saturn.
    pub const D_07_AU: (f64, f64) = (350.0, 400.0);
    /// Abstract and Section 2: d_X >~ 496-570 AU for 2 M_earth.
    pub const D_2_AU: (f64, f64) = (496.0, 570.0);
    /// Abstract and Section 2: d_X >~ 970-1111 AU for 15 M_earth.
    pub const D_15_AU: (f64, f64) = (970.0, 1111.0);
    /// Abstract: the Trujillo & Sheppard (2014) super-Earth, mass range in
    /// Earth masses and distance range in AU.
    pub const TS14_MASS_EARTH: (f64, f64) = (2.0, 15.0);
    pub const TS14_DISTANCE_AU: (f64, f64) = (200.0, 300.0);
    /// Section 2: Iorio (2012)'s earlier bound for 0.7 M_earth, AU.
    pub const D_07_IORIO_2012_AU: (f64, f64) = (250.0, 450.0);
    /// Section 2: New Horizons bound for 0.7 M_earth with 10 m range
    /// residuals, AU, attributed to Iorio (2013).
    pub const NEW_HORIZONS_AU: f64 = 4700.0;

    /// Pitjeva & Pitjev (2013, MNRAS 432, 3431; arXiv:1306.3043), Table 4:
    /// 1-sigma uncertainty of the additional perihelion precession, mas/cy,
    /// for Mars (-0.00020 +/- 0.00037 mas/yr) and Saturn (-0.0032 +/- 0.0047
    /// mas/yr). Not printed in arXiv:1404.0258, which cites them.
    pub const PP2013_SIGMA_MAS_CY: [(&str, f64); 2] = [("Mars", 0.037), ("Saturn", 0.47)];
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rescaling_is_a_cube_root() {
        assert!((rescale_distance(100.0, 1.0, 8.0) - 200.0).abs() < 1e-9);
    }

    /// The rate reconstructed from the bound equals the bound at the bound.
    #[test]
    fn rate_equals_bound_at_the_lower_bound() {
        let saturn = Constraint::saturn();
        let d = saturn.lower_bound_au(0.7, 183.0, 0.0);
        let rate = saturn.rate_mas_cy(0.7, d, 183.0, 0.0);
        assert!((rate.abs() / saturn.bound_mas_cy - 1.0).abs() < 1e-12);
        assert!(rate < 0.0, "retrograde across the apsidal line");
    }
}
