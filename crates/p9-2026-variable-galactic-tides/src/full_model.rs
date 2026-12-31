//! Full, globally solved potential from the paper-linked AGAMA implementation.
//! `tools/full_model.py` computes the fields and independently integrates the
//! orbits; this module rotates Cartesian Hessians (Eq.13) and summarizes them.
//! Stored fields are calculated artifacts, not copied paper time series.
use nalgebra::{Matrix3, Vector3};
use serde::Deserialize;

#[derive(Deserialize)]
pub struct Orbit {
    pub times_myr: Vec<f64>,
    pub positions_kpc: Vec<[f64; 3]>,
    /// xx,yy,zz,xy,yz,zx in (km/s)^2/kpc^2.
    pub hessian: Vec<[f64; 6]>,
}
#[derive(Deserialize)]
pub struct Sample {
    pub g3_range: [f64; 2],
    pub ratios_max: [f64; 5],
}
#[derive(Deserialize)]
pub struct FullRun {
    pub agama_commit: String,
    pub time_unit_myr: f64,
    pub agama_g: f64,
    pub density_solar: Option<f64>,
    pub density_plane: f64,
    pub nominal: Orbit,
    pub axisymmetric: Orbit,
    pub ensemble: Vec<Sample>,
}
/// Transform the full tensor, retaining all cross terms and the Sun's height.
pub fn rotate(position: [f64; 3], h: [f64; 6]) -> Matrix3<f64> {
    let p = Vector3::from(position);
    let er = p.normalize();
    let ep = Vector3::new(-p.y, p.x, 0.0).normalize();
    let b = Matrix3::from_columns(&[er, ep, er.cross(&ep)]);
    let h = Matrix3::new(h[0], h[3], h[5], h[3], h[1], h[4], h[5], h[4], h[2]);
    b.transpose() * h * b
}
#[derive(Debug)]
pub struct Summary {
    pub g3_range_per_year2: [f64; 2],
    pub variation: f64,
    pub ratios: [f64; 5],
}
pub fn summarize(orbit: &Orbit, time_unit_myr: f64) -> Summary {
    assert_eq!(orbit.times_myr.len(), orbit.positions_kpc.len());
    assert_eq!(orbit.hessian.len(), orbit.positions_kpc.len());
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    let mut ratios = [0.0_f64; 5];
    for (&position, &h) in orbit.positions_kpc.iter().zip(&orbit.hessian) {
        let t = rotate(position, h);
        let g3 = t[(2, 2)];
        assert!(g3 > 0.0);
        low = low.min(g3);
        high = high.max(g3);
        for (i, (a, b)) in [(0, 0), (1, 1), (0, 1), (0, 2), (1, 2)]
            .into_iter()
            .enumerate()
        {
            ratios[i] = ratios[i].max((t[(a, b)] / g3).abs());
        }
    }
    let conversion = (time_unit_myr * 1e6).powi(2);
    Summary {
        g3_range_per_year2: [low / conversion, high / conversion],
        variation: high / low,
        ratios,
    }
}
pub fn archived() -> FullRun {
    serde_json::from_str(include_str!("../data/full-model-fine.json")).expect("full-field artifact")
}
