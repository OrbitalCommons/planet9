//! Numbers published in Iorio (2009), and the Mars orbit used to model them.

use p9_core::constants::{DEG2RAD, EARTH_MASS_SOLAR, GM_JUPITER, GM_MARS, GM_SUN};
use p9_core::types::OrbitalElements;

/// Correction to Mars' perihelion precession, mas/cy (Table 1).
pub const MARS_CORRECTION_MAS_CY: f64 = 0.1;
/// Its uncertainty, mas/cy (Table 1).
pub const MARS_UNCERTAINTY_MAS_CY: f64 = 0.5;

/// Largest acceleration of the Solar System barycentre, m/s^2 (Table 3).
pub const A_BARY_MAX_M_S2: f64 = 1.2e-9;

/// Ecliptic longitudes (deg) where the Mars-mass bound peaks (Sec. 3).
pub const PEAK_LONGITUDES_DEG: [f64; 5] = [0.0, 60.0, 150.0, 250.0, 345.0];

/// A candidate body X with the distances (AU) the paper derives for it.
#[derive(Debug, Clone, Copy)]
pub struct Candidate {
    pub label: &'static str,
    /// Gravitational parameter, AU^3/day^2.
    pub gm: f64,
    /// Minimum distance along the z axis (Table 2).
    pub z_axis_au: f64,
    /// Upper end of the range of minimum distances (abstract).
    pub upper_au: f64,
    /// Pulsar-timing limit (Table 3), where given.
    pub pulsar_au: Option<f64>,
}

pub const CANDIDATES: [Candidate; 6] = [
    Candidate {
        label: "Mars",
        gm: GM_MARS,
        z_axis_au: 70.0,
        upper_au: 85.0,
        pulsar_au: Some(1.4),
    },
    Candidate {
        label: "Earth",
        gm: EARTH_MASS_SOLAR * GM_SUN,
        z_axis_au: 147.0,
        upper_au: 175.0,
        pulsar_au: Some(3.9),
    },
    Candidate {
        label: "Jupiter",
        gm: GM_JUPITER,
        z_axis_au: 1006.0,
        upper_au: 1200.0,
        pulsar_au: Some(68.6),
    },
    Candidate {
        label: "80 Jupiters",
        gm: 80.0 * GM_JUPITER,
        z_axis_au: 4336.0,
        upper_au: 5170.0,
        pulsar_au: None,
    },
    Candidate {
        label: "0.5 Sun",
        gm: 0.5 * GM_SUN,
        z_axis_au: 8113.0,
        upper_au: 9524.0,
        pulsar_au: None,
    },
    Candidate {
        label: "Sun",
        gm: GM_SUN,
        z_axis_au: 10222.0,
        upper_au: 12000.0,
        pulsar_au: Some(2224.0),
    },
];

/// Mars' J2000 mean ecliptic elements. The paper does not list the elements it
/// used; these are from JPL's "Approximate Positions of the Planets", Table 1.
pub fn mars() -> OrbitalElements {
    let varpi = -23.943_629_59;
    let node = 49.559_538_91;
    OrbitalElements {
        a: 1.523_710_34,
        e: 0.093_394_10,
        i: 1.849_691_42 * DEG2RAD,
        omega_big: node * DEG2RAD,
        omega: (varpi - node) * DEG2RAD,
        mean_anomaly: 0.0,
    }
}

/// Table 2 and the text of arXiv:0904.1562v2 (14 April 2009): minimum
/// distances (AU) "according to eq. (12) and the value of Table 1 for Mars",
/// where eq. (12) is the Hooke term alone, `(3/2) K sqrt(1 - e^2) / n`.
/// Entries are (label, gravitational parameter in AU^3/day^2, distance).
/// Mars, Earth, Jupiter and the Sun are in the table; the brown-dwarf
/// (75 and 80 Jupiter masses) and red-dwarf (0.075 and 0.5 solar masses)
/// ends are in the abstract and Section 2.
pub const V2_HOOKE_ONLY_AU: [(&str, f64, f64); 8] = [
    ("Mars", GM_MARS, 62.0),
    ("Earth", EARTH_MASS_SOLAR * GM_SUN, 130.0),
    ("Jupiter", GM_JUPITER, 886.0),
    ("75 Jupiters", 75.0 * GM_JUPITER, 3736.0),
    ("80 Jupiters", 80.0 * GM_JUPITER, 3817.0),
    ("0.075 Sun", 0.075 * GM_SUN, 3793.0),
    ("0.5 Sun", 0.5 * GM_SUN, 7139.0),
    ("Sun", GM_SUN, 8995.0),
];
