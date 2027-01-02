//! First-harmonic isotropy test in ecliptic longitude (Sec. 2.7, Eqs. 2-4).

/// Chance probability of a larger amplitude than `r` from `n` isotropic
/// directions (Eq. 4, Linsley 1975).
pub fn chance_of_amplitude(r: f64, n: u32) -> f64 {
    (-0.25 * r * r * f64::from(n)).exp()
}

/// A row of Table 2.
#[derive(Debug, Clone, Copy)]
pub struct Row {
    pub sample: &'static str,
    pub n: u32,
    pub amplitude: f64,
    pub phase_deg: f64,
    pub chance: f64,
}

/// Table 2 as printed.
pub const TABLE_2: [Row; 3] = [
    Row {
        sample: "northern aphelia",
        n: 136,
        amplitude: 0.364,
        phase_deg: 44.2,
        chance: 0.011,
    },
    Row {
        sample: "southern aphelia",
        n: 194,
        amplitude: 0.228,
        phase_deg: -84.9,
        chance: 0.080,
    },
    Row {
        sample: "all",
        n: 330,
        amplitude: 0.257,
        phase_deg: 68.1,
        chance: 0.004,
    },
];
