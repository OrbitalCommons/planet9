//! WISE W1 forecast with the observed tile footprint.
//!
//! The sky selection is the published tile table, evaluated as overlapping
//! spherical detector polygons. The uniform 16.5-mag logistic depth remains
//! a reduced forecast: it does not reproduce spatial/cadence completeness or
//! the paper's distance-dependent parallax-smearing selection.
use crate::footprint::{FOOTPRINT, SKY_FRACTION};
use p9_core::analysis::surveys::{limiting_magnitude, logistic_efficiency};
use serde::{Deserialize, Serialize};

/// Legacy uniform-depth anchor from the workspace survey table (Vega).
pub const W1_DEPTH_REFERENCE: f64 = 16.5;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WiseSurvey {
    pub w1_depth: f64,
    pub efficiency_steepness: f64,
    /// Disable only for explicit all-sky forecast/control experiments.
    pub apply_footprint: bool,
}

impl Default for WiseSurvey {
    fn default() -> Self {
        Self {
            w1_depth: limiting_magnitude("WISE W1").expect("WISE W1 in survey table"),
            efficiency_steepness: 4.0,
            apply_footprint: true,
        }
    }
}
impl WiseSurvey {
    pub fn detection_efficiency(&self, w1_mag: f64) -> f64 {
        logistic_efficiency(w1_mag, self.w1_depth, self.efficiency_steepness)
    }
    /// Equatorial J2000 coordinates, degrees.
    pub fn in_footprint(&self, ra_deg: f64, dec_deg: f64) -> bool {
        !self.apply_footprint || FOOTPRINT.contains(ra_deg, dec_deg)
    }
    pub fn sky_coverage_fraction(&self) -> f64 {
        if self.apply_footprint {
            *SKY_FRACTION
        } else {
            1.0
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn uniform_forecast_depth_is_explicit() {
        let s = WiseSurvey::default();
        assert_eq!(s.w1_depth, W1_DEPTH_REFERENCE);
        assert!((s.detection_efficiency(s.w1_depth) - 0.5).abs() < 1e-12);
        assert!(s.detection_efficiency(14.0) > 0.99);
        assert!(s.detection_efficiency(19.0) < 0.01);
    }
    #[test]
    fn all_sky_control_disables_real_mask() {
        let s = WiseSurvey::default();
        assert!(!s.in_footprint(270.0, 66.56));
        let all = WiseSurvey {
            apply_footprint: false,
            ..s
        };
        assert!(all.in_footprint(270.0, 66.56));
        assert_eq!(all.sky_coverage_fraction(), 1.0);
    }
}
