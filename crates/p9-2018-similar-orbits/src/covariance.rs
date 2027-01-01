//! Later DES Y4 state covariance for one triplet member, not the missing 2018 fit.
use crate::metric::Aei;
use nalgebra::{SMatrix, SVector, Vector3};
use p9_core::constants::{
    GM_EARTH_MOON, GM_JUPITER, GM_MARS, GM_MERCURY, GM_NEPTUNE, GM_PLUTO, GM_SATURN, GM_SUN,
    GM_URANUS, GM_VENUS, YEAR_DAYS,
};
use p9_core::coords::sky::equatorial_to_ecliptic_matrix;
use p9_core::types::{cartesian_to_elements, StateVector};
use rand::{rngs::StdRng, SeedableRng};
use rand_distr::{Distribution, StandardNormal};
use serde::Deserialize;

#[derive(Deserialize)]
pub struct CatalogueObject {
    pub state: [f64; 6],
    pub covariance: [[f64; 6]; 6],
}
pub fn qv89_catalogue() -> CatalogueObject {
    serde_json::from_str(include_str!("../data/qv89-des-y4.json")).unwrap()
}
/// Physical Solar System GM, independently summed from core's planetary
/// constants, not inferred by fitting the catalogue's printed semi-major axis.
fn barycentric_gm() -> f64 {
    GM_SUN
        + GM_MERCURY
        + GM_VENUS
        + GM_EARTH_MOON
        + GM_MARS
        + GM_JUPITER
        + GM_SATURN
        + GM_URANUS
        + GM_NEPTUNE
        + GM_PLUTO
}
fn elements(s: SVector<f64, 6>) -> Aei {
    let rot = equatorial_to_ecliptic_matrix();
    let state = StateVector::new(
        rot * Vector3::new(s[0], s[1], s[2]),
        rot * Vector3::new(s[3], s[4], s[5]) / YEAR_DAYS,
    );
    let e = cartesian_to_elements(&state, barycentric_gm());
    [e.a, e.e, e.i.to_degrees()]
}
pub fn qv89_clones(n: usize, seed: u64) -> Vec<Aei> {
    let d = qv89_catalogue();
    let cov = SMatrix::<f64, 6, 6>::from_fn(|i, j| d.covariance[i][j]);
    let l = cov
        .cholesky()
        .expect("published state covariance must be positive definite")
        .l();
    let mean = SVector::from_row_slice(&d.state);
    let mut rng = StdRng::seed_from_u64(seed);
    (0..n)
        .map(|_| {
            let z = SVector::from_fn(|_, _| StandardNormal.sample(&mut rng));
            elements(mean + l * z)
        })
        .collect()
}
pub fn qv89_nominal() -> Aei {
    elements(SVector::from_row_slice(&qv89_catalogue().state))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn actual_catalogue_state_and_units_recover_the_published_elements() {
        let e = qv89_nominal();
        assert!((e[0] - 171.61434768446).abs() < 1e-4);
        assert!((e[1] - 0.767175332996).abs() < 1e-7);
        // Core's SPICE obliquity differs slightly from the catalogue convention.
        // Independent vector calculation with SPICE J2000 obliquity.
        // Catalogue i=21.3875757783 instead implies 23.43928-degree obliquity.
        assert!((e[2] - 21.3875868116).abs() < 1e-8);
    }
    #[test]
    fn full_state_covariance_recovers_marginal_widths() {
        let c = qv89_clones(100_000, 21);
        let mean: [f64; 3] =
            std::array::from_fn(|k| c.iter().map(|x| x[k]).sum::<f64>() / c.len() as f64);
        let sigma: [f64; 3] = std::array::from_fn(|k| {
            (c.iter().map(|x| (x[k] - mean[k]).powi(2)).sum::<f64>() / c.len() as f64).sqrt()
        });
        for (s, p) in sigma
            .iter()
            .zip([0.1636166514, 0.000255452686, 0.000135293056])
        {
            assert!((s / p - 1.0).abs() < 0.02, "{sigma:?}");
        }
    }
}
