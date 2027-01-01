//! Conditional P9 response fitted to the later INPOP19a normal points.
//! This is not the full INPOP ephemeris adjustment or the 2016 data reduction.
use nalgebra::{DMatrix, DVector, Matrix3, Vector3};
use p9_core::constants::{AU_KM, GM_SUN, YEAR_DAYS};
use p9_core::data::cassini::{CassiniGroup, CassiniNormalPoint, CASSINI_NORMAL_POINTS};
use p9_core::data::ephemeris_constraint::brown_batygin_orbit;
use p9_core::initial_conditions::planets::Timescale;
use p9_core::types::{position_at_true_anomaly, P9Params};
use serde::Serialize;
use std::sync::LazyLock;

struct Geometry {
    jd: f64,
    state: [[f64; 6]; 2],
}
static GEOMETRY: LazyLock<Vec<Geometry>> = LazyLock::new(|| {
    include_str!("../data/geometry.csv")
        .lines()
        .skip(1)
        .map(|line| {
            let f: Vec<f64> = line.split(',').map(|s| s.parse().unwrap()).collect();
            assert_eq!(f.len(), 13);
            Geometry {
                jd: f[0],
                state: [f[1..7].try_into().unwrap(), f[7..13].try_into().unwrap()],
            }
        })
        .collect()
});
/// Cubic Hermite interpolation is required: linear interpolation perturbs
/// the almost-degenerate orbit-state nuisance subspace enough to move the fit.
fn positions(jd: f64) -> [Vector3<f64>; 2] {
    let g = &*GEOMETRY;
    let spacing = g[1].jd - g[0].jd;
    assert!(jd >= g[0].jd && jd <= g.last().unwrap().jd);
    let k = (((jd - g[0].jd) / spacing).floor() as usize).min(g.len() - 2);
    let f = (jd - g[k].jd) / spacing;
    std::array::from_fn(|b| {
        let a = &g[k].state[b];
        let z = &g[k + 1].state[b];
        Vector3::from_fn(|j, _| {
            (2.0 * f.powi(3) - 3.0 * f * f + 1.0) * a[j]
                + (f.powi(3) - 2.0 * f * f + f) * spacing * a[j + 3]
                + (-2.0 * f.powi(3) + 3.0 * f * f) * z[j]
                + (f.powi(3) - f * f) * spacing * z[j + 3]
        })
    })
}
fn derivative(
    t: f64,
    z: &DMatrix<f64>,
    planet_positions: &[Vector3<f64>],
    gm: f64,
) -> DMatrix<f64> {
    let p = positions(t);
    let mut out = DMatrix::zeros(z.nrows(), z.ncols());
    for (b, position) in p.iter().enumerate() {
        let r = position.norm();
        let jac = GM_SUN
            * (3.0 * position * position.transpose() / r.powi(5) - Matrix3::identity() / r.powi(3));
        let offset = 6 * b;
        for col in 0..z.ncols() {
            let displacement =
                Vector3::new(z[(offset, col)], z[(offset + 1, col)], z[(offset + 2, col)]);
            let mut acceleration = jac * displacement;
            if col >= 12 {
                let rp = planet_positions[col - 12];
                let dr = rp - position;
                acceleration += gm * (dr / dr.norm().powi(3) - rp / rp.norm().powi(3));
            }
            for j in 0..3 {
                out[(offset + j, col)] = z[(offset + 3 + j, col)];
                out[(offset + 3 + j, col)] = acceleration[j];
            }
        }
    }
    out
}
struct Response {
    design: DMatrix<f64>,
    signals: DMatrix<f64>,
}
fn response(
    params: &P9Params,
    n: usize,
    step_days: f64,
    points: &[CassiniNormalPoint],
) -> Response {
    assert!(n > 0 && step_days > 0.0 && step_days.is_finite() && !points.is_empty());
    let ts = Timescale::default();
    let times: Vec<_> = points.iter().map(|p| p.epoch(&ts).tdb()).collect();
    assert!(times.windows(2).all(|w| w[0] <= w[1]));
    let planets: Vec<_> = (0..n)
        .map(|k| {
            position_at_true_anomaly(params, std::f64::consts::TAU * k as f64 / n as f64).position
        })
        .collect();
    let mut z = DMatrix::<f64>::zeros(12, 12 + n);
    for k in 0..12 {
        z[(k, k)] = if k % 6 < 3 { 1.0 } else { 1.0 / YEAR_DAYS };
    }
    let mut design = DMatrix::zeros(points.len(), 13);
    let mut signals = DMatrix::zeros(points.len(), n);
    let mut t = times[0];
    for (row, &stop) in times.iter().enumerate() {
        while stop - t > 1e-9 {
            let h = step_days.min(stop - t);
            let k1 = derivative(t, &z, &planets, params.gm());
            let k2 = derivative(t + h / 2.0, &(&z + &k1 * (h / 2.0)), &planets, params.gm());
            let k3 = derivative(t + h / 2.0, &(&z + &k2 * (h / 2.0)), &planets, params.gm());
            let k4 = derivative(t + h, &(&z + &k3 * h), &planets, params.gm());
            z += (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (h / 6.0);
            t += h;
        }
        let p = positions(stop);
        let los = (p[1] - p[0]).normalize();
        for col in 0..12 + n {
            let dr = Vector3::new(
                z[(6, col)] - z[(0, col)],
                z[(7, col)] - z[(1, col)],
                z[(8, col)] - z[(2, col)],
            );
            // Normal points are two-way metres, not one-way AU.
            let value = 2.0 * AU_KM * 1000.0 * los.dot(&dr);
            if col < 12 {
                design[(row, col)] = value;
            } else {
                signals[(row, col - 12)] = value;
            }
        }
        design[(row, 12)] = 1.0;
    }
    Response { design, signals }
}
fn basis(mut design: DMatrix<f64>) -> DMatrix<f64> {
    for col in 0..design.ncols() {
        let norm = design.column(col).norm();
        assert!(norm > 0.0);
        design.column_mut(col).scale_mut(1.0 / norm);
    }
    let svd = design.svd(true, false);
    let rank = svd
        .singular_values
        .iter()
        .filter(|&&s| s > svd.singular_values[0] * 1e-10)
        .count();
    svd.u.unwrap().columns(0, rank).into_owned()
}
fn remove_nuisance(v: &DMatrix<f64>, u: &DMatrix<f64>) -> DMatrix<f64> {
    v - u * (u.transpose() * v)
}
#[derive(Clone, Copy, Serialize, Debug)]
pub struct FitConfig {
    pub angle_samples: usize,
    pub step_days: f64,
    pub equal_group_weight: bool,
    pub through_year: Option<f64>,
}
impl Default for FitConfig {
    fn default() -> Self {
        Self {
            angle_samples: 360,
            step_days: 0.5,
            equal_group_weight: false,
            through_year: None,
        }
    }
}
#[derive(Serialize, Debug)]
pub struct ObservedFit {
    pub n: usize,
    pub nuisance_rank: usize,
    pub config: FitConfig,
    pub best_nu_deg: f64,
    pub baseline_rms_two_way_m: f64,
    pub best_rms_two_way_m: f64,
    pub true_anomaly_deg: Vec<f64>,
    pub fitted_rms_two_way_m: Vec<f64>,
    pub prefit_signal_rms_two_way_m: Vec<f64>,
    pub postfit_signal_rms_two_way_m: Vec<f64>,
}
/// Equal-weight diagnostic with 12 Earth/Saturn initial-state corrections
/// and a common range bias. No per-point uncertainty or confidence interval
/// is inferred from the provider's three-column files.
pub fn fit(config: FitConfig) -> ObservedFit {
    let n = config.angle_samples;
    let points: Vec<_> = CASSINI_NORMAL_POINTS
        .iter()
        .filter(|p| config.through_year.is_none_or(|y| p.decimal_year_utc <= y))
        .cloned()
        .collect();
    let Response {
        mut design,
        mut signals,
    } = response(&brown_batygin_orbit(), n, config.step_days, &points);
    let mut weights = vec![1.0; points.len()];
    if config.equal_group_weight {
        let index = |g| match g {
            CassiniGroup::Navigation => 0,
            CassiniGroup::Titan => 1,
            CassiniGroup::GrandFinale => 2,
        };
        let mut counts = [0usize; 3];
        for p in &points {
            counts[index(p.group)] += 1;
        }
        let groups = counts.iter().filter(|&&n| n > 0).count();
        for (i, p) in points.iter().enumerate() {
            weights[i] = (points.len() as f64 / (groups * counts[index(p.group)]) as f64).sqrt();
            design.row_mut(i).scale_mut(weights[i]);
            signals.row_mut(i).scale_mut(weights[i]);
        }
    }
    let u = basis(design);
    let rank = u.ncols();
    let y = DMatrix::from_column_slice(
        points.len(),
        1,
        &points
            .iter()
            .zip(&weights)
            .map(|(p, w)| p.residual_two_way_m * w)
            .collect::<Vec<_>>(),
    );
    let y = remove_nuisance(&y, &u);
    let projected = remove_nuisance(&signals, &u);
    let rms = |v: DVector<f64>| v.norm() / (points.len() as f64).sqrt();
    let curve: Vec<_> = (0..n)
        .map(|k| rms((y.column(0) - projected.column(k)).into_owned()))
        .collect();
    let best = (0..n)
        .min_by(|&a, &b| curve[a].total_cmp(&curve[b]))
        .unwrap();
    ObservedFit {
        n: points.len(),
        nuisance_rank: rank,
        config,
        best_nu_deg: 360.0 * best as f64 / n as f64,
        baseline_rms_two_way_m: rms(y.column(0).into_owned()),
        best_rms_two_way_m: curve[best],
        true_anomaly_deg: (0..n).map(|k| 360.0 * k as f64 / n as f64).collect(),
        fitted_rms_two_way_m: curve,
        prefit_signal_rms_two_way_m: (0..n)
            .map(|k| rms(signals.column(k).into_owned()))
            .collect(),
        postfit_signal_rms_two_way_m: (0..n)
            .map(|k| rms(projected.column(k).into_owned()))
            .collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn zero_mass_has_no_range_signature() {
        let mut p = brown_batygin_orbit();
        p.mass_earth = 0.0;
        let out = response(&p, 4, 1.0, &CASSINI_NORMAL_POINTS[..12]);
        assert_eq!(out.signals.norm(), 0.0);
        // Common Earth/Saturn displacement cannot change the first range.
        for k in 0..3 {
            assert!((out.design[(0, k)] + out.design[(0, k + 6)]).abs() < 1e-6);
        }
    }
    #[test]
    fn linear_tidal_response_scales_with_mass() {
        let mut p = brown_batygin_orbit();
        let a = response(&p, 8, 1.0, &CASSINI_NORMAL_POINTS[..12]);
        p.mass_earth *= 2.0;
        let b = response(&p, 8, 1.0, &CASSINI_NORMAL_POINTS[..12]);
        assert!((&b.signals - &a.signals * 2.0).norm() < 1e-8);
    }
    #[test]
    fn nuisance_projection_removes_fitted_state_modes() {
        let x = DMatrix::from_fn(20, 3, |i, j| (i as f64 / 20.0).powi(j as i32));
        let u = basis(x.clone());
        let clean = remove_nuisance(&x, &u);
        assert!(clean.norm() < 1e-12);
        let arbitrary = DMatrix::from_fn(20, 1, |i, _| (i as f64).sin());
        let projected = remove_nuisance(&arbitrary, &u);
        assert!((u.transpose() * projected).norm() < 1e-12);
    }
    #[test]
    fn independent_numpy_fit_and_step_halving_agree() {
        let a = fit(FitConfig::default());
        let b = fit(FitConfig {
            step_days: 0.25,
            ..FitConfig::default()
        });
        // Cross-language diagnostic, not an assertion against Fienga's result.
        assert_eq!(a.n, 623);
        assert_eq!(a.nuisance_rank, 13);
        assert!((a.baseline_rms_two_way_m - 4.57036376558).abs() < 1e-5);
        assert!((a.best_rms_two_way_m - 4.36629818305).abs() < 1e-5);
        assert_eq!(a.best_nu_deg, 119.0);
        assert_eq!(a.best_nu_deg, b.best_nu_deg);
        assert!((a.best_rms_two_way_m - b.best_rms_two_way_m).abs() < 1e-5);
    }
}
