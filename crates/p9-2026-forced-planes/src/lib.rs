//! Reproduction of Matheson & Malhotra (2026), "The forced orbital planes of
//! the Plutinos and other resonant KBOs", arXiv:2608.05457.
//!
//! The paper measures the debiased mean orbital plane of the observed
//! Plutinos (446 objects, Volk & Van Laerhoven 2024 classification) and of
//! the 5:3, 7:4, 2:1 and 5:2 resonant groups with the maximum-likelihood
//! method of Siraj, Chyba & Tremaine (2025) ("SCT25", paper Eq. 1-4), and
//! compares each with three reference planes: Neptune's orbit plane, the
//! invariable plane, and the local Laplace plane of linear Laplace-Lagrange
//! secular theory. It finds the Plutino plane (i = 1.88°, Ω = 46.83°,
//! θ95% = 2.04°) far from the Laplace plane but consistent with the
//! invariable plane.
//!
//! The catalogue itself (446 Plutinos and the other resonant samples) is not
//! vendored here, so the measured planes are taken as published inputs. What
//! this crate computes from models:
//!
//! **Model outputs**
//! - [`laplace`]: the four-giant-planet Laplace-Lagrange inclination system
//!   from p9-core's DE440 J2000 states, the forced (Laplace) plane at each
//!   resonance's nominal a, the invariable plane, Neptune's plane, and the
//!   ν18 singularity. Compared with
//!   - the angular separations of the published mean planes from the three
//!     reference planes, Table 1 (block 2, sct25 row: Invariable 1.77°,
//!     Neptune 2.46°, Laplace 4.76°), Table 2 (g+: 5.74°, 5.22°, 4.58°;
//!     g−: 7.17°, 7.89°, 10.24°) and Table 3 (5:3: 2.43°, 3.05°, 2.01°;
//!     7:4: 1.12°, 1.83°, 0.49°; 2:1: 0.79°, 0.79°, 0.62°; 5:2: 5.07°,
//!     5.80°, 5.09°);
//!   - the location of the ν18 secular resonance, "a ≈ 40.3 au" (§3, the
//!     paragraph after Fig. 3).
//! - [`sct25`]: the SCT25 likelihood, its maximum-likelihood fit and the
//!   θ95% credible width, run on a synthetic biased survey (vMF source
//!   population around the published Plutino plane with the published
//!   γ_est = 26.4, a ∈ [39.0, 39.8] au, detected only within 10° of the
//!   ecliptic). Compared with
//!   - θ95% = 2.04° for N = 446 (Table 1/2, sct25 row; §5 item 1);
//!   - θ95% = 1.19° for the plain vMF estimator at N = 446, γ = 31.5
//!     (Table 1, vMF row), from a Monte Carlo of the vMF sampling
//!     distribution;
//!   - the LSST forecast that a sample 11.7× larger (5220 Plutinos) shrinks
//!     the credible region by a factor ≈ 3.4 (§5, last paragraph), from
//!     refitting a simulated N = 5220 survey.
//!
//! **Bookkeeping check** (the paper's own one-line conversion, not a model)
//! - σ_est = arcsin γ_est^(−1/2) (§2): 11.2°, 12.2°, 13.8° for γ = 26.4,
//!   22.0, 17.1 (Table 2) and 9.5°, 7.8°, 9.4°, 12.4° for γ = 36.6, 53.6,
//!   37.2, 21.5 (Table 3).
//!
//! Simplifications: the planets' osculating J2000 elements stand in for mean
//! elements; only the four giant planets enter the secular system and the
//! invariable plane; the survey model is a pure ecliptic-latitude cut (the
//! real catalogue's field-selection biases are what displace the biased vMF
//! plane by 3.61° in Table 1, and are not modelled).

pub mod laplace;
pub mod sct25;

/// Published mean plane (i, Ω) in degrees, J2000 ecliptic.
#[derive(Debug, Clone, Copy)]
pub struct PublishedPlane {
    pub label: &'static str,
    /// Nominal resonance j:k (exterior, j > k).
    pub resonance: (u32, u32),
    pub i_deg: f64,
    pub node_deg: f64,
    /// Published separations (deg) from invariable, Neptune, Laplace.
    pub sep_invariable: f64,
    pub sep_neptune: f64,
    pub sep_laplace: f64,
}

/// SCT25 mean planes and their separations, Tables 2 and 3.
pub const PUBLISHED_PLANES: [PublishedPlane; 7] = [
    PublishedPlane {
        label: "3:2 all",
        resonance: (3, 2),
        i_deg: 1.88,
        node_deg: 46.83,
        sep_invariable: 1.77,
        sep_neptune: 2.46,
        sep_laplace: 4.76,
    },
    PublishedPlane {
        label: "3:2 g+",
        resonance: (3, 2),
        i_deg: 6.93,
        node_deg: 144.06,
        sep_invariable: 5.74,
        sep_neptune: 5.22,
        sep_laplace: 4.58,
    },
    PublishedPlane {
        label: "3:2 g-",
        resonance: (3, 2),
        i_deg: 7.13,
        node_deg: 22.39,
        sep_invariable: 7.17,
        sep_neptune: 7.89,
        sep_laplace: 10.24,
    },
    PublishedPlane {
        label: "5:3",
        resonance: (5, 3),
        i_deg: 1.90,
        node_deg: 19.41,
        sep_invariable: 2.43,
        sep_neptune: 3.05,
        sep_laplace: 2.01,
    },
    PublishedPlane {
        label: "7:4",
        resonance: (7, 4),
        i_deg: 2.12,
        node_deg: 76.30,
        sep_invariable: 1.12,
        sep_neptune: 1.83,
        sep_laplace: 0.49,
    },
    PublishedPlane {
        label: "2:1",
        resonance: (2, 1),
        i_deg: 2.32,
        node_deg: 115.64,
        sep_invariable: 0.79,
        sep_neptune: 0.79,
        sep_laplace: 0.62,
    },
    PublishedPlane {
        label: "5:2",
        resonance: (5, 2),
        i_deg: 5.20,
        node_deg: 31.07,
        sep_invariable: 5.07,
        sep_neptune: 5.80,
        sep_laplace: 5.09,
    },
];

/// ν18 location, §3: "a ≈ 40.3 au".
pub const PUBLISHED_NU18_A_AU: f64 = 40.3;
/// Plutino sample size and SCT25 results, Table 2.
pub const PLUTINO_N: usize = 446;
pub const PLUTINO_GAMMA_SCT25: f64 = 26.4;
pub const PLUTINO_THETA95_SCT25_DEG: f64 = 2.04;
/// Biased vMF row of Table 1.
pub const PLUTINO_GAMMA_VMF: f64 = 31.5;
pub const PLUTINO_THETA95_VMF_DEG: f64 = 1.19;
/// LSST forecast, §5: 5220 Plutinos, credible region smaller by ≈ 3.4.
pub const LSST_PLUTINO_N: usize = 5220;
pub const PUBLISHED_LSST_SHRINK: f64 = 3.4;
/// (γ_est, published σ_est in degrees), Tables 2 and 3.
pub const PUBLISHED_GAMMA_SIGMA: [(f64, f64); 7] = [
    (26.4, 11.2),
    (22.0, 12.2),
    (17.1, 13.8),
    (36.6, 9.5),
    (53.6, 7.8),
    (37.2, 9.4),
    (21.5, 12.4),
];

/// σ = arcsin γ^(−1/2), degrees (§2).
pub fn rayleigh_width_deg(gamma: f64) -> f64 {
    gamma.powf(-0.5).asin().to_degrees()
}
