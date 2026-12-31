//! Bougakov et al. (2026), Galactic tides in the Solar System within a
//! non-axisymmetric Milky Way model adjusted to Gaia data, arXiv:2609.02693v1,
//! https://arxiv.org/abs/2609.02693.
//!
//! The default binary and `full_model` module use the full field of Sect. 2:
//! AGAMA for the axisymmetric part and the bar, Eq. 1 in closed form for the
//! spiral arms. `published` holds the authors' tabulated nominal series
//! (Zenodo, doi:10.5281/zenodo.20933813, CC-BY-4.0) and `series_comparison`
//! sets our integration against it row by row. See RECONSTRUCTION.md and
//! tools/full_model.py for what was taken from where and for regeneration.
//! The functions below retain the OLD REDUCED MODEL as a before comparison.
//! Section 4's logarithmic
//! in-plane toy potential is extended with local exponential-disc slabs, using
//! section 2 footnote 1 masses/scales (4.32e10 Msun,2.4/.3 kpc; 1.01e10,
//! 4.8/.13 kpc), and a constant local halo density .013 Msun/pc^3.
//! Circular speed is explicitly set to the nominal solar azimuthal speed
//! 250.2 km/s (Eq.22); this is an approximation, not the fitted rotation curve.
//! Add both analytic spiral modes using Eq.1 and the paper-linked AGAMA
//! example_mw_potential_khalil25.py (Khalil 2025 coefficients), with this
//! paper's h=.260 kpc and outer cuts 12.75/11.6 kpc. Radial cut widths remain
//! the example values. Omit the bar, spheroidal bulge and global density solver;
//! smooth analytic vertical taper is used instead of solving a truncated
//! density distribution. These differences may materially affect migration.
//!
//! Integrate the Sun back 1 Gyr; take the full Cartesian potential Hessian
//! and rotate into radial/azimuthal/normal directions, yielding six tidal
//! coefficients as in Eq.13. Report G3 extrema and instantaneous ratios
//! against abstract order-of-magnitude claims (~10 variation, G1/G3~.5,
//! G2/G3~.25, cross terms~.1), without tuning the model to them.
//! Also compare the local density inferred by Poisson's equation with Fig.1's
//! .108 Msun/pc^3. Any mismatch is a limitation of this toy model, not a
//! refutation of the full Galactic calculation. No comet flux is reproduced.
//! Coefficient source (retrieved 2026-12-29):
//! https://github.com/GalacticDynamics-Oxford/Agama/blob/f302756b8af2b763db58e278e30478517dc8eea3/py/example_mw_potential_khalil25.py
//! Reflect the paper's x axis: its (-8.275,0,.020), (-11.1,250.2,7.25)
//! become (+8.275,0,.020), (+11.1,250.2,7.25) in the source's convention.
pub mod full_model;
pub mod published;
pub mod series_comparison;

use nalgebra::{Matrix3, Vector3};
use p9_core::constants::{GM_SUN, KMS_TO_AUDAY, PC_AU, YEAR_DAYS};
use std::f64::consts::PI;
const KPC_AU: f64 = 1000.0 * PC_AU;
const MYR_DAYS: f64 = 1e6 * YEAR_DAYS;
const G: f64 = GM_SUN * MYR_DAYS * MYR_DAYS / (KPC_AU * KPC_AU * KPC_AU);
const VCONV: f64 = KMS_TO_AUDAY * MYR_DAYS / KPC_AU;
const R0: f64 = 8.275;
/// Potential in kpc^2/Myr^2. Positive-x Sun / counter-clockwise AGAMA convention.
pub fn potential(p: Vector3<f64>, t_myr: f64, spirals: bool) -> f64 {
    let r = p.x.hypot(p.y);
    let z = p.z.abs();
    let phi = p.y.atan2(p.x);
    let mut value = (250.2 * VCONV).powi(2) * (r / R0).ln();
    for (mass, scale, height) in [(4.32e10, 2.4, 0.3), (1.01e10, 4.8, 0.13)] {
        let surface = mass / (2.0 * PI * scale * scale) * (-r / scale).exp();
        value += 2.0 * PI * G * surface * (z + height * ((-z / height).exp() - 1.0));
    }
    value += 2.0 * PI * G * 0.013e9 * z * z;
    if spirals {
        let a3 = 2818.1 / ((16.406_f64 / 13.071).powi(2) * 0.2386_f64.tan() / 0.1415_f64.tan());
        for (m, a, omega, pitch, phase, inner, outer, width) in [
            (2.0, 2818.1, 13.071, 0.1415_f64, 3.9765, 6.6461, 12.75, 0.3),
            (3.0, a3, 16.406, 0.2386_f64, 1.4261, 7.9695, 11.6, 1.1612),
        ] {
            let k = m / (r * pitch.sin());
            let h = 0.260;
            let beta = k * h * (1.0 + 0.4 * k * h);
            let d = 1.0 / (1.0 + 0.3 * k * h) + k * h;
            let cut =
                0.25 * (1.0 + ((r - inner) / width).tanh()) * (1.0 + ((outer - r) / width).tanh());
            let theta = m * (phi - omega * VCONV * t_myr + (r / R0).ln() / pitch.tan() - phase);
            value += -a * VCONV * VCONV / (R0 * k * d)
                * cut
                * theta.cos()
                * (1.0 / (z * k / beta).cosh()).powf(beta);
        }
    }
    value
}
pub fn hessian(p: Vector3<f64>, t: f64, spirals: bool, h: f64) -> Matrix3<f64> {
    let mut result = Matrix3::zeros();
    let center = potential(p, t, spirals);
    for i in 0..3 {
        let mut di = Vector3::zeros();
        di[i] = h;
        result[(i, i)] = (potential(p + di, t, spirals) - 2.0 * center
            + potential(p - di, t, spirals))
            / (h * h);
        for j in 0..i {
            let mut dj = Vector3::zeros();
            dj[j] = h;
            let v = (potential(p + di + dj, t, spirals)
                - potential(p + di - dj, t, spirals)
                - potential(p - di + dj, t, spirals)
                + potential(p - di - dj, t, spirals))
                / (4.0 * h * h);
            result[(i, j)] = v;
            result[(j, i)] = v;
        }
    }
    result
}
fn acceleration(p: Vector3<f64>, t: f64, spirals: bool) -> Vector3<f64> {
    let h = 1e-5;
    Vector3::from_fn(|i, _| {
        let mut d = Vector3::zeros();
        d[i] = h;
        -(potential(p + d, t, spirals) - potential(p - d, t, spirals)) / (2.0 * h)
    })
}
pub fn tidal_components(p: Vector3<f64>, t: f64, spirals: bool) -> [f64; 6] {
    let radial = p.normalize();
    let azimuth = Vector3::new(-p.y, p.x, 0.0).normalize();
    let normal = radial.cross(&azimuth);
    let basis = Matrix3::from_columns(&[radial, azimuth, normal]);
    let h = basis.transpose() * hessian(p, t, spirals, 1e-4) * basis;
    [
        h[(0, 0)],
        h[(1, 1)],
        h[(2, 2)],
        h[(0, 1)],
        h[(0, 2)],
        h[(1, 2)],
    ]
}
pub fn local_density_msun_pc3() -> f64 {
    hessian(Vector3::new(R0, 0.0, 0.0), 0.0, true, 1e-4).trace() / (4.0 * PI * G) / 1e9
}
#[derive(Debug)]
pub struct Tides {
    pub g3_min: f64,
    pub g3_max: f64,
    pub ratio_max: [f64; 5],
    pub radial_range_kpc: [f64; 2],
    pub max_height_kpc: f64,
}
pub fn integrate(years_myr: f64, step_myr: f64, spirals: bool) -> Tides {
    assert!(years_myr > 0.0 && step_myr > 0.0);
    let n = (years_myr / step_myr).ceil() as usize;
    let dt = -years_myr / n as f64;
    let mut p = Vector3::new(R0, 0.0, 0.020);
    let mut v = Vector3::new(11.1, 250.2, 7.25) * VCONV;
    let mut out = Tides {
        g3_min: f64::INFINITY,
        g3_max: 0.0,
        ratio_max: [0.0; 5],
        radial_range_kpc: [f64::INFINITY, 0.0],
        max_height_kpc: 0.0,
    };
    for i in 0..=n {
        let t = i as f64 * dt;
        let g = tidal_components(p, t, spirals);
        out.g3_min = out.g3_min.min(g[2]);
        out.g3_max = out.g3_max.max(g[2]);
        for (j, k) in [0, 1, 3, 4, 5].into_iter().enumerate() {
            out.ratio_max[j] = out.ratio_max[j].max((g[k] / g[2]).abs());
        }
        let r = p.x.hypot(p.y);
        out.radial_range_kpc[0] = out.radial_range_kpc[0].min(r);
        out.radial_range_kpc[1] = out.radial_range_kpc[1].max(r);
        out.max_height_kpc = out.max_height_kpc.max(p.z.abs());
        if i < n {
            v += 0.5 * dt * acceleration(p, t, spirals);
            p += dt * v;
            v += 0.5 * dt * acceleration(p, t + dt, spirals);
        }
    }
    out
}
