//! Film data from p9-2024-neptune-discovery; see its module documentation and headline tests.

use p9_2024_neptune_discovery::pluto_perturbation;
use serde_json::{Value, json};
pub fn export() -> Value {
    let r = pluto_perturbation(165.0, 1.0);
    // Figure 5 graph-read extrema: RA*cos(dec) ~16 mas and Dec ~4.8 mas.
    json!({"ra_mas":r.max_ra_mas,"published":16.0,"dec_mas":r.max_dec_mas,"published_dec_mas":4.8,"final_ra_mas":r.final_ra_mas,"final_dec_mas":r.final_dec_mas,"span_years":165.0,"step_days":1.0,"scope":"paired Pluto on/off integration, projected RA not raw RA"})
}
