//! The DES six-year extreme-TNO (a > 150 AU, q > 30 AU) subset.
//!
//! Provenance: Bernardinelli et al. (2021), "A search for trans-Neptunian
//! objects with the six-year Dark Energy Survey" (arXiv:2109.03758). The full
//! journal catalog has 812 TNOs; the paper isolates 16 *extreme* TNOs (a > 150 AU,
//! q > 30 AU) for the clustering / Planet-Nine discussion.
//!
//! All 16 objects are selected directly from the published journal Table 3
//! with a>150 AU and q>30 AU. Barycentric J2000-ecliptic elements at 2016.0;
//! journal H_r, with separately labelled 2023 colours for exploratory replay.
//! See data/source.json and data/README.md for provenance and version caveats.

use p9_core::constants::{DEG2RAD, TWO_PI};
use p9_core::units::{self, au, degrees, radians, Length};
use serde::Deserialize;
use std::sync::LazyLock;

/// A DES extreme TNO with the elements needed for clustering and completeness.
#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct DesTno {
    pub name: String,
    /// Semi-major axis (AU).
    pub a: f64,
    /// Eccentricity.
    pub e: f64,
    /// Inclination (degrees).
    pub i_deg: f64,
    /// Longitude of ascending node Ω (degrees).
    pub node_deg: f64,
    /// Argument of perihelion ω (degrees).
    pub argp_deg: f64,
    /// Absolute magnitude H (r-band).
    pub h_mag: f64,
    pub g_minus_r: f64,
    pub r_minus_i: f64,
    pub r_minus_z: f64,
}

impl DesTno {
    // ---- typed boundary accessors (dimension-checked views of the f64 fields) ----

    /// Semi-major axis as a typed [`Length`].
    pub fn semi_major_axis(&self) -> Length {
        au(self.a)
    }

    /// Perihelion distance q = a(1 − e) as a typed [`Length`].
    pub fn perihelion_typed(&self) -> Length {
        au(self.a * (1.0 - self.e))
    }

    /// Aphelion distance Q = a(1 + e) as a typed [`Length`].
    pub fn aphelion_typed(&self) -> Length {
        au(self.a * (1.0 + self.e))
    }

    /// Inclination as a typed [`units::Angle`].
    pub fn inclination(&self) -> units::Angle {
        degrees(self.i_deg)
    }

    /// Longitude of ascending node Ω as a typed [`units::Angle`]
    /// (wrapped to [0, 2π)).
    pub fn node_typed(&self) -> units::Angle {
        radians((self.node_deg * DEG2RAD).rem_euclid(TWO_PI))
    }

    /// Argument of perihelion ω as a typed [`units::Angle`]
    /// (wrapped to [0, 2π)).
    pub fn argp_typed(&self) -> units::Angle {
        radians((self.argp_deg * DEG2RAD).rem_euclid(TWO_PI))
    }

    /// Longitude of perihelion ϖ = ω + Ω as a typed [`units::Angle`]
    /// (wrapped to [0, 2π)).
    pub fn varpi_typed(&self) -> units::Angle {
        radians(((self.argp_deg + self.node_deg) * DEG2RAD).rem_euclid(TWO_PI))
    }
}

/// Semimajor-axis cut defining an *extreme* TNO (AU; a > 150 AU).
pub const EXTREME_A_MIN_AU: f64 = 150.0;
/// Perihelion cut defining an *extreme* TNO (AU; q > 30 AU).
pub const EXTREME_Q_MIN_AU: f64 = 30.0;

/// Journal Table 3: all 16 extreme TNOs, without a hand-selected subset.
pub static DES_EXTREME_TNOS: LazyLock<Vec<DesTno>> = LazyLock::new(|| {
    serde_json::from_str(include_str!("../data/extreme_tnos.json")).expect("archived DES rows")
});

/// The three orbital angles tested for clustering.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Angle {
    /// Longitude of ascending node Ω.
    Node,
    /// Argument of perihelion ω.
    ArgPeri,
    /// Longitude of perihelion ϖ = ω + Ω (the Planet 9 alignment angle).
    Varpi,
}

impl Angle {
    pub fn all() -> [Angle; 3] {
        [Angle::Node, Angle::ArgPeri, Angle::Varpi]
    }

    pub fn label(&self) -> &'static str {
        match self {
            Angle::Node => "Omega",
            Angle::ArgPeri => "omega",
            Angle::Varpi => "varpi",
        }
    }

    /// Extract this angle (radians) from an object.
    pub fn of(&self, o: &DesTno) -> f64 {
        let a = match self {
            Angle::Node => o.node_typed(),
            Angle::ArgPeri => o.argp_typed(),
            Angle::Varpi => o.varpi_typed(),
        };
        (a / p9_core::units::radians(1.0)).value
    }
}

/// Angle values (radians) for a sample.
pub fn angle_values(sample: &[DesTno], angle: Angle) -> Vec<f64> {
    sample.iter().map(|o| angle.of(o)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_objects_are_extreme_tnos() {
        for o in DES_EXTREME_TNOS.iter() {
            assert!(o.a > EXTREME_A_MIN_AU, "{}: a = {}", o.name, o.a);
            let q = (o.perihelion_typed() / au(1.0)).value;
            assert!(q > EXTREME_Q_MIN_AU, "{}: q = {:.1}", o.name, q);
        }
    }

    #[test]
    fn full_journal_selection_has_all_sixteen() {
        // Full journal sample; RF98 is not a Y6-catalogue member.
        assert_eq!(DES_EXTREME_TNOS.len(), 16);
        assert_eq!(DES_EXTREME_TNOS.len(), crate::reference::N_EXTREME_TNOS);
        assert!(!DES_EXTREME_TNOS.iter().any(|o| o.name == "2013 RF98"));
    }

    #[test]
    fn typed_accessors_match_formulas() {
        use approx::assert_relative_eq;
        use uom::si::angle::{degree, radian};
        use uom::si::length::astronomical_unit;

        let o = &DES_EXTREME_TNOS[0];
        assert_relative_eq!(
            o.semi_major_axis().get::<astronomical_unit>(),
            o.a,
            epsilon = 1e-12
        );
        assert_relative_eq!(
            o.perihelion_typed().get::<astronomical_unit>(),
            o.a * (1.0 - o.e),
            epsilon = 1e-12
        );
        assert_relative_eq!(
            o.aphelion_typed().get::<astronomical_unit>(),
            o.a * (1.0 + o.e),
            epsilon = 1e-12
        );
        assert_relative_eq!(o.inclination().get::<degree>(), o.i_deg, epsilon = 1e-12);
        assert_relative_eq!(
            o.node_typed().get::<radian>(),
            (o.node_deg * DEG2RAD).rem_euclid(TWO_PI),
            epsilon = 1e-12
        );
        assert_relative_eq!(
            o.argp_typed().get::<radian>(),
            (o.argp_deg * DEG2RAD).rem_euclid(TWO_PI),
            epsilon = 1e-12
        );
        assert_relative_eq!(
            o.varpi_typed().get::<radian>(),
            ((o.argp_deg + o.node_deg) * DEG2RAD).rem_euclid(TWO_PI),
            epsilon = 1e-12
        );
    }

    #[test]
    fn varpi_matches_node_plus_argp() {
        // Spot-check 2013 RA109: 104.79 + 262.91 = 367.70 -> 7.70 deg.
        let o = DES_EXTREME_TNOS
            .iter()
            .find(|o| o.name == "2013 RA109")
            .unwrap();
        let varpi_rad = (o.varpi_typed() / radians(1.0)).value;
        let varpi_deg = varpi_rad * p9_core::constants::RAD2DEG;
        assert!((varpi_deg - 7.70).abs() < 0.05, "varpi = {varpi_deg:.2}");
    }
}
