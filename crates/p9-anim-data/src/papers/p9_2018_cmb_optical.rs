//! Film data from p9-2018-cmb-optical; see its module documentation and headline tests.

use p9_2018_cmb_optical::{SURVEYS, detection_horizons};
use serde_json::{Value, json};
pub fn export() -> Value {
    let h = detection_horizons();
    // Figure 4 approximate graph readings, as audited in the reproduction tests.
    let published = [(1100.0, 260.0), (1600.0, 380.0), (3300.0, 800.0)];
    let rows:Vec<Value>=h.iter().zip(SURVEYS).zip(published).map(|(((name,r),(_,limit)),(n,e))|json!({"survey":name,"limit_mjy":limit,"neptune_au":r[0],"earth_au":r[1],"extension_5_earth_mass_au":r[2],"extension_10_earth_mass_au":r[3],"published_neptune_au":n,"published_earth_au":e})).collect();
    json!({"s4_neptune_au":h[2].1[0],"published":published[2].0,"surveys":rows,"scope":"thermal flux horizons; 5/10 Earth-mass radii are model extensions, not paper fits"})
}
