//! Least mass Gaia detects over a given share of the sky, Eq. 9.

/// One branch of Eq. 9.
#[derive(Debug, Clone, Copy)]
pub struct Reach {
    /// Share of the sky.
    pub sky: f64,
    /// Coefficient of Eq. 9 (Earth masses).
    pub mass_earth: f64,
    /// Break distance (AU), beyond which less than one star falls within the
    /// parallax radius.
    pub break_au: f64,
}

pub const REACH: [Reach; 3] = [
    Reach {
        sky: 0.1,
        mass_earth: 290.0,
        break_au: 4470.0,
    },
    Reach {
        sky: 0.5,
        mass_earth: 490.0,
        break_au: 1550.0,
    },
    Reach {
        sky: 1.0,
        mass_earth: 750.0,
        break_au: 780.0,
    },
];

impl Reach {
    /// Least mass (Earth masses) detected at S/N of `threshold`.
    pub fn least_mass(&self, distance_au: f64, threshold: f64) -> f64 {
        self.mass_earth
            * (distance_au / 1e4)
            * (distance_au / self.break_au).max(1.0)
            * (threshold / 5.0)
    }

    /// S/N of a given body, which Eq. 9 makes proportional to its mass.
    pub fn snr(&self, mass_earth: f64, distance_au: f64) -> f64 {
        mass_earth / self.least_mass(distance_au, 1.0)
    }
}
