//! Equation (1) nodal distances and the paper's Monte Carlo error estimate.

use std::f64::consts::FRAC_PI_2;

use p9_core::constants::DEG2RAD;
use p9_core::types::OrbitalElements;
use rand::rngs::StdRng;
use rand::SeedableRng;
use rand_distr::{Distribution, StandardNormal};

/// Number of Monte Carlo instances per object (Section 3: "2 500 instances").
pub const MC_INSTANCES: usize = 2500;

/// Equation (1): r_n = a(1 − e²) / (1 ± e cos ω), returned as (r+, r−).
///
/// '+' is the ascending node, '−' the descending node for a prograde orbit;
/// "for a retrograde orbit (i > 90°) the signs are switched" (Section 2). We
/// follow that convention so the labels match Table 2.
pub fn nodal_distances(el: &OrbitalElements) -> (f64, f64) {
    let p = el.semi_latus_rectum();
    let s = if el.i > FRAC_PI_2 { -1.0 } else { 1.0 };
    let ec = s * el.e * el.omega.cos();
    (p / (1.0 + ec), p / (1.0 - ec))
}

/// Elements from (a, e, i, ω) in au and degrees; Ω and M do not enter Eq. (1).
pub fn elements(a: f64, e: f64, i_deg: f64, omega_deg: f64) -> OrbitalElements {
    OrbitalElements {
        a,
        e,
        i: i_deg * DEG2RAD,
        omega_big: 0.0,
        omega: omega_deg * DEG2RAD,
        mean_anomaly: 0.0,
    }
}

/// Mean and sample standard deviation of one node over the Monte Carlo.
#[derive(Debug, Clone, Copy)]
pub struct NodeStat {
    pub mean: f64,
    pub sigma: f64,
}

/// Monte Carlo of Section 3: draw `n` instances of (a, e, ω), each as
/// nominal + σ·r with r standard normal, apply Eq. (1), and return the mean
/// and standard deviation of (r+, r−). No clipping is applied (the paper
/// describes none), so orbits with large σ_e can sample e > 1; that is how the
/// paper's ±1733 au for 2003 SS422 arises.
#[allow(clippy::too_many_arguments)]
pub fn monte_carlo_nodes(
    a: f64,
    sigma_a: f64,
    e: f64,
    sigma_e: f64,
    i_deg: f64,
    omega_deg: f64,
    sigma_omega_deg: f64,
    n: usize,
    seed: u64,
) -> (NodeStat, NodeStat) {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut asc = Vec::with_capacity(n);
    let mut desc = Vec::with_capacity(n);
    for _ in 0..n {
        let ra: f64 = StandardNormal.sample(&mut rng);
        let re: f64 = StandardNormal.sample(&mut rng);
        let rw: f64 = StandardNormal.sample(&mut rng);
        let el = elements(
            a + sigma_a * ra,
            e + sigma_e * re,
            i_deg,
            omega_deg + sigma_omega_deg * rw,
        );
        let (rp, rm) = nodal_distances(&el);
        asc.push(rp);
        desc.push(rm);
    }
    (mean_sd(&asc), mean_sd(&desc))
}

fn mean_sd(x: &[f64]) -> NodeStat {
    let n = x.len() as f64;
    let mean = x.iter().sum::<f64>() / n;
    let var = x.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0);
    NodeStat {
        mean,
        sigma: var.sqrt(),
    }
}
