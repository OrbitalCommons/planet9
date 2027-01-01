//! A uniform-depth brightness diagnostic, NOT Holman's trained linking model.
//! The paper uses catalogue injections and tracklets, not image coaddition.
use crate::photometry::v_minus_w;
use crate::published::{PS1_DEC_LIMIT_DEG, PS1_DEPTH_W};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Ps1CatalogueSurvey {
    /// Nominal w-band single-exposure limit; the real exposure map is unavailable.
    pub depth_w: f64,
    pub dec_limit_deg: f64,
    /// Assumed diagnostic roll-off, not fitted or claimed as the paper's model.
    pub efficiency_steepness: f64,
}
impl Default for Ps1CatalogueSurvey {
    fn default() -> Self {
        Self {
            depth_w: PS1_DEPTH_W,
            dec_limit_deg: PS1_DEC_LIMIT_DEG,
            efficiency_steepness: 3.0,
        }
    }
}
impl Ps1CatalogueSurvey {
    pub fn in_footprint(&self, dec_deg: f64) -> bool {
        dec_deg > self.dec_limit_deg
    }
    pub fn brightness_efficiency(&self, w: f64) -> f64 {
        1. / (1. + ((w - self.depth_w) * self.efficiency_steepness).exp())
    }
    /// Average over the paper's g-r~U(0,1.5) colour prescription. Jester's
    /// V=g-0.59(g-r)-0.01 and the paper's r-w=0.1 imply V-w=0.41(g-r)+0.09.
    /// This marginalizes photometric colour only, not detection histories.
    pub fn color_averaged_efficiency(&self, v: f64, dec_deg: f64) -> f64 {
        if !self.in_footprint(dec_deg) {
            return 0.;
        }
        let w0 = v - v_minus_w(1.5);
        let w1 = v - v_minus_w(0.0);
        let k = self.efficiency_steepness;
        assert!(k > 0. && k.is_finite());
        let softplus = |x: f64| x.max(0.) + (-x.abs()).exp().ln_1p();
        (1. - (softplus(k * (w1 - self.depth_w)) - softplus(k * (w0 - self.depth_w)))
            / (k * (w1 - w0)))
            .clamp(0., 1.)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn color_integral_matches_independent_midpoint_sum() {
        let s = Ps1CatalogueSurvey::default();
        for v in [20., 22.5, 24.] {
            let n = 10000;
            let sampled = (0..n)
                .map(|i| s.brightness_efficiency(v - v_minus_w(1.5 * (i as f64 + 0.5) / n as f64)))
                .sum::<f64>()
                / n as f64;
            assert!((sampled - s.color_averaged_efficiency(v, 0.)).abs() < 1e-8);
        }
    }
    #[test]
    fn southern_footprint_is_not_brightened_into_coverage() {
        assert_eq!(
            Ps1CatalogueSurvey::default().color_averaged_efficiency(10., -45.),
            0.
        );
    }
}
