//! Nguyen, De Rosa & Kalas (2020), First detection of orbital motion for
//! HD 106906 b, arXiv:2012.04712v1, https://arxiv.org/abs/2012.04712.
//!
//! Table 2 relative astrometry is fitted with weighted linear motion in each
//! coordinate. Select one measurement per epoch (ACS, WFC3 f153m, STIS,
//! WFC3 f153m) to avoid treating correlated WFC3 filters as independent epochs.
//! Fit in the tangent plane; alpha-star already contains cos(delta).
//! Section 5 parallax 9.6774 mas sets distance. Section 6.2 reports projected
//! speed 1.2+/-0.2 km/s, escape speed 2.6 km/s at 737 AU and 2.71 solar masses,
//! and projected/escape ratio 48+/-8%. Our straight-line fit is an independent
//! short-arc approximation, not the paper's OFTI orbital posterior.
//! Unknown radial velocity/separation preclude proving binding; no a/e,
//! periastron or disk-inclination posterior is claimed.
use p9_core::constants::{AU_KM, DAY_S, GM_SUN, YEAR_DAYS};
/// MJD, alpha-star arcsec, its sigma, delta arcsec, its sigma; Table 2.
const DATA: [(f64, f64, f64, f64, f64); 4] = [
    (53340.7, -5.6903, 0.0054, 4.2997, 0.0054),
    (57416.9, -5.6539, 0.0127, 4.3096, 0.0114),
    (57808.8, -5.6585, 0.0039, 4.3058, 0.0037),
    (58276.1, -5.6568, 0.0120, 4.3126, 0.0120),
];
fn weighted_slope(ra: bool) -> (f64, f64) {
    let (mut sw, mut st, mut sy, mut stt, mut sty) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for &(mjd, a, sa, d, sd) in &DATA {
        let (y, sigma) = if ra { (a, sa) } else { (d, sd) };
        let w = 1.0 / (sigma * sigma);
        let t = (mjd - 53340.7) / YEAR_DAYS;
        sw += w;
        st += w * t;
        sy += w * y;
        stt += w * t * t;
        sty += w * t * y;
    }
    let norm = stt - st * st / sw;
    ((sty - st * sy / sw) / norm, norm.sqrt().recip())
}
#[derive(Debug)]
pub struct Motion {
    pub ra_mas_year: f64,
    pub dec_mas_year: f64,
    pub speed_kms: f64,
    pub sigma_speed_kms: f64,
    pub escape_kms: f64,
}
pub fn fit_motion() -> Motion {
    let (a, sa) = weighted_slope(true);
    let (d, sd) = weighted_slope(false);
    let distance_pc = 1000.0 / 9.6774;
    let factor = distance_pc * AU_KM / (YEAR_DAYS * DAY_S);
    let mu = a.hypot(d);
    let speed_kms = mu * factor;
    let sigma_speed_kms = ((a * sa).powi(2) + (d * sd).powi(2)).sqrt() / mu * factor;
    let escape_kms = (2.0 * GM_SUN * 2.71 / 737.0).sqrt() * AU_KM / DAY_S;
    Motion {
        ra_mas_year: a * 1000.0,
        dec_mas_year: d * 1000.0,
        speed_kms,
        sigma_speed_kms,
        escape_kms,
    }
}
