//! The three occulter populations (Section 3.1, Fig. 1).
//!
//! The paper plots its assumed counts but prints no formula. Each is
//! recovered here from the source the paper names:
//!
//! * main belt: Eq. (5.1) of the LSST Science Book (arXiv:0912.0201),
//!   N(<H) = 267,000 × 10^(0.43x) / (10^(0.18x) + 10^(−0.18x)), x = H − 15.7.
//!   It passes through the star of Fig. 1 (3.6e6 at H = 20.25).
//! * Trojans: "we extrapolate the power law fit" to the Minor Planet Center
//!   counts. Neither this paper nor Gomes et al. (2023) prints the fit, so
//!   the dashed line of Fig. 1 is read off: 100 at H = 10.69 and 2.0e5 at
//!   the star, H = 17.24, a slope of 0.50 dex/mag (±10% in normalisation).
//! * trans-Neptunian objects: the rolling power law of Bernardinelli et al.
//!   (2025, arXiv:2501.01551) Eq. (20), dN/dH ∝ 10^(θ(H−7) + θ′(H−7)²) with
//!   θ = 0.844 and θ′ = −0.227 (their Section 4.2), normalised to the
//!   30,000 objects of Section 3.6 at the LSST depth.

use crate::noise::{diameter_km, ALBEDO_DEFAULT};
use crate::reference::{A_MBA_AU, A_TNO_AU, A_TROJAN_AU};

/// Section 3.1: single-visit LSST depth, m_V = 24.4.
pub const LSST_DEPTH_MAG: f64 = 24.4;
/// LSST Science Book Eq. (5.1).
pub const MBA_NORMALISATION: f64 = 267_000.0;
pub const MBA_H_BREAK: f64 = 15.7;
/// Fig. 1, read off the dashed Trojan line.
pub const TROJAN_AT_DEPTH: f64 = 2.0e5;
pub const TROJAN_SLOPE: f64 = 0.50;
/// Section 3.6: objects LSST will find with good orbits.
pub const TNO_AT_DEPTH: f64 = 30_000.0;
/// Bernardinelli et al. (2025), common fit to both colour families.
pub const TNO_THETA: f64 = 0.844;
pub const TNO_THETA_PRIME: f64 = -0.227;
/// Bright end of their fitted range.
pub const TNO_H_BRIGHT: f64 = 5.5;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Population {
    MainBelt,
    Trojan,
    Tno,
}

fn tno_shape(h: f64) -> f64 {
    let x = h - 7.0;
    10.0_f64.powf(TNO_THETA * x + TNO_THETA_PRIME * x * x)
}

fn tno_integral(h: f64) -> f64 {
    let steps = 400;
    let dh = (h - TNO_H_BRIGHT) / steps as f64;
    (0..steps)
        .map(|k| tno_shape(TNO_H_BRIGHT + (k as f64 + 0.5) * dh) * dh)
        .sum()
}

impl Population {
    /// Section 3.1: common semi-major axis (AU).
    pub fn a_au(self) -> f64 {
        match self {
            Population::MainBelt => A_MBA_AU,
            Population::Trojan => A_TROJAN_AU,
            Population::Tno => A_TNO_AU,
        }
    }

    /// Faintest absolute magnitude LSST detects, with the body at
    /// heliocentric and observer distance a_T (Table 1: D_T = a_T).
    pub fn h_limit(self) -> f64 {
        LSST_DEPTH_MAG - 10.0 * self.a_au().log10()
    }

    /// Brightest absolute magnitude considered.
    pub fn h_bright(self) -> f64 {
        match self {
            Population::MainBelt | Population::Trojan => 8.0,
            Population::Tno => TNO_H_BRIGHT,
        }
    }

    /// Cumulative count N(<H).
    pub fn cumulative(self, h: f64) -> f64 {
        match self {
            Population::MainBelt => {
                let x = h - MBA_H_BREAK;
                MBA_NORMALISATION * 10.0_f64.powf(0.43 * x)
                    / (10.0_f64.powf(0.18 * x) + 10.0_f64.powf(-0.18 * x))
            }
            Population::Trojan => {
                TROJAN_AT_DEPTH * 10.0_f64.powf(TROJAN_SLOPE * (h - Population::Trojan.h_limit()))
            }
            Population::Tno => {
                if h <= TNO_H_BRIGHT {
                    0.0
                } else {
                    TNO_AT_DEPTH * tno_integral(h) / tno_integral(Population::Tno.h_limit())
                }
            }
        }
    }

    /// Differential count dN/dH (mag⁻¹).
    pub fn differential(self, h: f64) -> f64 {
        let dh = 1.0e-3;
        (self.cumulative(h + dh) - self.cumulative(h - dh)) / (2.0 * dh)
    }

    /// Number LSST will know: N(<H) at the depth.
    pub fn usable(self) -> f64 {
        self.cumulative(self.h_limit())
    }

    /// Smallest usable diameter for the Table 1 albedo (km).
    pub fn smallest_diameter_km(self) -> f64 {
        diameter_km(self.h_limit(), ALBEDO_DEFAULT)
    }
}
