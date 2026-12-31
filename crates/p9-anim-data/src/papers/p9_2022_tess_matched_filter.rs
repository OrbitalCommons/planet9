//! Film data from p9-2022-tess-matched-filter; see its module documentation and headline tests.

use p9_2022_tess_matched_filter::{paper_displacement_px, reflex_displacement_px};
use serde_json::{Value, json};
pub fn export() -> Value {
    // Table 1 nominal horizontal shifts and distances.
    let rows:Vec<Value>=[("Sedna",86.2,46.0),("BP519",54.4,75.0),("TG422",36.8,94.0)].into_iter().map(|(n,d,p)|json!({"name":n,"distance_au":d,"pixels":paper_displacement_px(d),"published_pixels":p})).collect();
    json!({"tg422_pixels":paper_displacement_px(36.8),"published":94.0,"objects":rows,"ideal_reflex_50au_pixels":reflex_displacement_px(50.0),"scope":"approximate shift law, no real-TESS recovery or completeness"})
}
