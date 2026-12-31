//! Film data from p9-2009-iorio-saturn; see its module documentation and headline tests.

use p9_2009_iorio_saturn::published::{
    DVARPI_PITJEVA_MAS_CY, K_GC, K_MAX_DIRECTION_DEG, K_MIN_DIRECTION_DEG,
};
use p9_2009_iorio_saturn::{galactic_centre_ecliptic_deg, saturn_mean_elements};
use p9_core::analysis::tidal::{direction, secular_rates_per_k, tidal_parameter};
use serde_json::{Value, json};
pub fn export() -> Value {
    let saturn = saturn_mean_elements();
    let gc = galactic_centre_ecliptic_deg();
    let rows:Vec<Value>=[("Galactic Centre",gc),("paper minimum",K_MIN_DIRECTION_DEG),("paper maximum",K_MAX_DIRECTION_DEG)].into_iter().map(|(label,(lon,lat))|json!({"label":label,"longitude_deg":lon,"latitude_deg":lat,"k_s2":tidal_parameter(DVARPI_PITJEVA_MAS_CY.0,secular_rates_per_k(&saturn,&direction(lon,lat)).varpi)})).collect();
    json!({"k_gc":rows[0]["k_s2"],"published":K_GC[0].0,"directions":rows,"scope":"Galactic Centre sign audit; no global maximum K"})
}
