//! Film data from p9-2017-vn112-pair; see its module documentation and headline tests.

use p9_2017_vn112_pair::{PUBLISHED_NEW, PUBLISHED_NEW_SIGMA, RF98_NEW, VN112, separations};
use serde_json::{Value, json};
pub fn export() -> Value {
    let a = separations(&VN112, &RF98_NEW);
    json!({"pole_deg":a[1],"published":PUBLISHED_NEW[1],"published_sigma_deg":PUBLISHED_NEW_SIGMA[1],"separations_deg":a,"published_separations_deg":PUBLISHED_NEW,"scope":"printed orbital elements at different epochs; no spectrum refit"})
}
