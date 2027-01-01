//! Photometric colour conversion used by the catalogue-brightness diagnostic.
//! Holman et al. Section III: g-r uniform in [0,1.5], r-w=0.1;
//! Jester et al. transformation V=g-0.59(g-r)-0.01.
pub fn v_minus_w(g_minus_r: f64) -> f64 {
    0.41 * g_minus_r + 0.09
}
