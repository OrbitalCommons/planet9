//! Film data from p9-2020-hd106906-motion; see its module documentation and headline tests.

use p9_2020_hd106906_motion::fit_motion;
use serde_json::{Value, json};
pub fn export() -> Value {
    let m = fit_motion();
    // Section 6.2 projected speed 1.2 +/- 0.2 km/s; escape speed 2.6 km/s.
    json!({"speed_kms":m.speed_kms,"speed_sigma_kms":m.sigma_speed_kms,"escape_kms":m.escape_kms,"speed_escape_ratio":m.speed_kms/m.escape_kms,"published":1.2,"published_sigma_kms":0.2,"scope":"weighted linear astrometry, not the OFTI posterior"})
}
