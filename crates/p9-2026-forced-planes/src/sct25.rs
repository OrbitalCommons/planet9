//! Mean-plane estimators of the paper's §2: the plain von Mises-Fisher (vMF)
//! mean pole and the bias-insensitive maximum-likelihood "SCT25" estimator
//! of Siraj, Chyba & Tremaine (2025), with its 95% credible width θ95%, plus
//! a synthetic biased survey to exercise them.
//!
//! SCT25 log-likelihood (paper Eq. 1):
//!
//! ```text
//!   log L(m̂, γ) = γ m̂·Σ Ĵ_i − Σ log I₀(γ sin θ_i),   cos θ_i = m̂·r̂_i
//! ```
//!
//! It is maximised over m̂ (parametrised by its (q, p), Eq. 6) and γ. The
//! credible region is the contour L_ref/L_est = 0.05 (Eq. 4) in the (q, p)
//! plane at fixed γ = γ_est; θ95% is the geometric mean of its semi-axes,
//! computed here as √(area/π) of the contour traced along 96 rays.

use p9_core::analysis::circular::ln_bessel_i0;
use p9_core::analysis::poles::mean_pole_direction;
use p9_core::constants::GM_SUN;
use p9_core::types::{elements_to_cartesian, OrbitalElements};
use rand::Rng;
use std::f64::consts::PI;

use crate::laplace::pole_from_qp;

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// One observed object: unit orbit normal Ĵ and unit position r̂.
#[derive(Debug, Clone, Copy)]
pub struct Observation {
    pub pole: [f64; 3],
    pub rhat: [f64; 3],
}

/// SCT25 log-likelihood, paper Eq. 1.
pub fn sct25_log_likelihood(m: [f64; 3], gamma: f64, obs: &[Observation]) -> f64 {
    let mut ll = 0.0;
    for o in obs {
        let c = dot(m, o.rhat).clamp(-1.0, 1.0);
        let s = (1.0 - c * c).sqrt();
        ll += gamma * dot(m, o.pole) - ln_bessel_i0(gamma * s);
    }
    ll
}

/// Maximise a unimodal 1-D function on [lo, hi] by golden section.
fn golden_max(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64, iters: usize) -> f64 {
    let r = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut x1 = hi - r * (hi - lo);
    let mut x2 = lo + r * (hi - lo);
    let (mut f1, mut f2) = (f(x1), f(x2));
    for _ in 0..iters {
        if f1 < f2 {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + r * (hi - lo);
            f2 = f(x2);
        } else {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - r * (hi - lo);
            f1 = f(x1);
        }
    }
    0.5 * (lo + hi)
}

/// γ maximising Eq. 1 at fixed m̂ (search in ln γ over [0.1, 10⁴]).
pub fn profile_gamma(m: [f64; 3], obs: &[Observation]) -> f64 {
    let lg = golden_max(
        |x| sct25_log_likelihood(m, x.exp(), obs),
        0.1_f64.ln(),
        1e4_f64.ln(),
        60,
    );
    lg.exp()
}

/// Result of a mean-plane fit.
#[derive(Debug, Clone, Copy)]
pub struct PlaneFit {
    pub q: f64,
    pub p: f64,
    pub gamma: f64,
    pub log_l: f64,
}

impl PlaneFit {
    pub fn pole(&self) -> [f64; 3] {
        pole_from_qp(self.q, self.p)
    }
}

/// Plain vMF fit: normalised resultant of the poles, γ from the large-γ
/// MLE γ ≈ (N − 1)/(N − R) (Fisher et al. 1993).
pub fn vmf_fit(obs: &[Observation]) -> PlaneFit {
    let poles: Vec<[f64; 3]> = obs.iter().map(|o| o.pole).collect();
    let m = mean_pole_direction(&poles);
    let r = poles.iter().map(|p| dot(m, *p)).sum::<f64>();
    let n = obs.len() as f64;
    PlaneFit {
        q: -m[1],
        p: m[0],
        gamma: (n - 1.0) / (n - r),
        log_l: f64::NAN,
    }
}

/// SCT25 maximum-likelihood fit (Nelder-Mead over (q, p) on the γ-profiled
/// likelihood), started from the vMF mean pole.
pub fn sct25_fit(obs: &[Observation]) -> PlaneFit {
    let start = vmf_fit(obs);
    let neg = |x: [f64; 2]| {
        let m = pole_from_qp(x[0], x[1]);
        -sct25_log_likelihood(m, profile_gamma(m, obs), obs)
    };
    let step = 0.01;
    let mut simplex = [
        [start.q, start.p],
        [start.q + step, start.p],
        [start.q, start.p + step],
    ];
    let mut vals = simplex.map(neg);
    for _ in 0..300 {
        let mut idx = [0usize, 1, 2];
        idx.sort_by(|&a, &b| vals[a].total_cmp(&vals[b]));
        simplex = idx.map(|i| simplex[i]);
        vals = idx.map(|i| vals[i]);
        let size =
            ((simplex[2][0] - simplex[0][0]).abs()).max((simplex[2][1] - simplex[0][1]).abs());
        if size < 1e-7 {
            break;
        }
        let c = [
            0.5 * (simplex[0][0] + simplex[1][0]),
            0.5 * (simplex[0][1] + simplex[1][1]),
        ];
        let at = |t: f64| {
            [
                c[0] + t * (simplex[2][0] - c[0]),
                c[1] + t * (simplex[2][1] - c[1]),
            ]
        };
        let xr = at(-1.0);
        let fr = neg(xr);
        if fr < vals[0] {
            let xe = at(-2.0);
            let fe = neg(xe);
            if fe < fr {
                simplex[2] = xe;
                vals[2] = fe;
            } else {
                simplex[2] = xr;
                vals[2] = fr;
            }
        } else if fr < vals[1] {
            simplex[2] = xr;
            vals[2] = fr;
        } else {
            let xc = at(0.5);
            let fc = neg(xc);
            if fc < vals[2] {
                simplex[2] = xc;
                vals[2] = fc;
            } else {
                for k in 1..3 {
                    simplex[k] = [
                        0.5 * (simplex[0][0] + simplex[k][0]),
                        0.5 * (simplex[0][1] + simplex[k][1]),
                    ];
                    vals[k] = neg(simplex[k]);
                }
            }
        }
    }
    let best = (0..3)
        .min_by(|&a, &b| vals[a].total_cmp(&vals[b]))
        .unwrap_or(0);
    let [q, p] = simplex[best];
    let m = pole_from_qp(q, p);
    let gamma = profile_gamma(m, obs);
    PlaneFit {
        q,
        p,
        gamma,
        log_l: sct25_log_likelihood(m, gamma, obs),
    }
}

/// θ95% (degrees) of the SCT25 credible region: the contour
/// log L_est − log L(m̂) = ln 20 at γ = γ_est in the (q, p) plane, reported
/// as √(area/π) (the geometric mean of the semi-axes for an ellipse).
pub fn sct25_theta95_deg(fit: &PlaneFit, obs: &[Observation]) -> f64 {
    let target = 20.0_f64.ln();
    let n_rays = 96;
    let mut area = 0.0;
    for k in 0..n_rays {
        let phi = 2.0 * PI * k as f64 / n_rays as f64;
        let drop = |r: f64| {
            let m = pole_from_qp(fit.q + r * phi.cos(), fit.p + r * phi.sin());
            fit.log_l - sct25_log_likelihood(m, fit.gamma, obs)
        };
        let mut hi = 0.01;
        while drop(hi) < target && hi < 0.5 {
            hi *= 2.0;
        }
        let mut lo = 0.0;
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if drop(mid) < target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let r = 0.5 * (lo + hi);
        area += 0.5 * r * r * (2.0 * PI / n_rays as f64);
    }
    (area / PI).sqrt().to_degrees()
}

/// Draw a unit vector from a vMF distribution with mean `m` and
/// concentration γ (Wood 1994 inversion for the 3-sphere case).
pub fn sample_vmf<R: Rng>(m: [f64; 3], gamma: f64, rng: &mut R) -> [f64; 3] {
    let u: f64 = rng.gen();
    let w = 1.0 + (u + (1.0 - u) * (-2.0 * gamma).exp()).ln() / gamma;
    let phi = 2.0 * PI * rng.gen::<f64>();
    let s = (1.0 - w * w).max(0.0).sqrt();
    // Orthonormal basis (e1, e2, m).
    let helper = if m[2].abs() < 0.9 {
        [0.0, 0.0, 1.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let e1 = normalize(cross(helper, m));
    let e2 = cross(m, e1);
    let (c, sn) = (phi.cos(), phi.sin());
    [
        w * m[0] + s * (c * e1[0] + sn * e2[0]),
        w * m[1] + s * (c * e1[1] + sn * e2[1]),
        w * m[2] + s * (c * e1[2] + sn * e2[2]),
    ]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn normalize(a: [f64; 3]) -> [f64; 3] {
    let n = dot(a, a).sqrt();
    [a[0] / n, a[1] / n, a[2] / n]
}

/// 95th percentile (degrees) of the angular error of the plain vMF mean
/// pole of `n` poles drawn with concentration γ: the sampling-distribution
/// radius θ95% the paper quotes for its vMF row (Table 1).
pub fn vmf_theta95_monte_carlo<R: Rng>(n: usize, gamma: f64, trials: usize, rng: &mut R) -> f64 {
    let truth = [0.0, 0.0, 1.0];
    let mut errs: Vec<f64> = (0..trials)
        .map(|_| {
            let poles: Vec<[f64; 3]> = (0..n).map(|_| sample_vmf(truth, gamma, rng)).collect();
            dot(mean_pole_direction(&poles), truth)
                .clamp(-1.0, 1.0)
                .acos()
                .to_degrees()
        })
        .collect();
    errs.sort_by(f64::total_cmp);
    errs[((0.95 * trials as f64) as usize).min(trials - 1)]
}

/// Synthetic biased survey of a resonant population.
#[derive(Debug, Clone, Copy)]
pub struct SurveyModel {
    /// True mean-plane pole of the source population.
    pub true_pole: [f64; 3],
    /// True vMF concentration of the source population.
    pub gamma: f64,
    /// Semimajor-axis range (AU), uniform.
    pub a_range: (f64, f64),
    /// Eccentricity range, uniform.
    pub e_range: (f64, f64),
    /// Detection window: |ecliptic latitude| below this (radians).
    pub max_latitude: f64,
}

/// Draw source objects until `n` are detected (|β| < max_latitude).
pub fn simulate_survey<R: Rng>(model: &SurveyModel, n: usize, rng: &mut R) -> Vec<Observation> {
    let mut out = Vec::with_capacity(n);
    while out.len() < n {
        let pole = sample_vmf(model.true_pole, model.gamma, rng);
        let i = pole[2].clamp(-1.0, 1.0).acos();
        // Eq. 5: J = (sin i sin Ω, −sin i cos Ω, cos i).
        let node = pole[0].atan2(-pole[1]).rem_euclid(2.0 * PI);
        let el = OrbitalElements {
            a: rng.gen_range(model.a_range.0..model.a_range.1),
            e: rng.gen_range(model.e_range.0..model.e_range.1),
            i,
            omega_big: node,
            omega: rng.gen_range(0.0..2.0 * PI),
            mean_anomaly: rng.gen_range(0.0..2.0 * PI),
        };
        let st = elements_to_cartesian(&el, GM_SUN);
        let r = st.pos.norm();
        let rhat = [st.pos.x / r, st.pos.y / r, st.pos.z / r];
        if rhat[2].abs().asin() < model.max_latitude {
            out.push(Observation { pole, rhat });
        }
    }
    out
}
