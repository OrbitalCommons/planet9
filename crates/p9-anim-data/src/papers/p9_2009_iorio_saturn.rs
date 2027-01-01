//! Film data from p9-2009-iorio-saturn; see its module documentation and headline tests.
//!
//! The paper's tidal strength for "the Galactic Centre" was computed at the
//! direction its first five arXiv versions and the journal print (183.15,
//! -5.61 deg). arXiv v6 corrected the direction to 266.744, -5.407 deg and
//! left the strength unchanged. `k_before_v6` is our strength at the first
//! direction and is what the ledger compares with the published value;
//! `k_gc` is our strength at the Galactic Centre itself, which has the
//! opposite sign and has no published counterpart.

use p9_2009_iorio_saturn::published::{
    DVARPI_PITJEVA_MAS_CY, GC_ECLIPTIC_BEFORE_V6_DEG, K_GC, K_MAX_DIRECTION_DEG,
    K_MIN_DIRECTION_DEG,
};
use p9_2009_iorio_saturn::{galactic_centre_ecliptic_deg, saturn_mean_elements};
use p9_core::analysis::tidal::{direction, secular_rates_per_k, tidal_parameter};
use serde_json::{Value, json};

pub fn export() -> Value {
    let saturn = saturn_mean_elements();
    let rows: Vec<Value> = [
        ("direction first printed", GC_ECLIPTIC_BEFORE_V6_DEG),
        ("Galactic Centre", galactic_centre_ecliptic_deg()),
        ("paper minimum", K_MIN_DIRECTION_DEG),
        ("paper maximum", K_MAX_DIRECTION_DEG),
    ]
    .into_iter()
    .map(|(label, (lon, lat))| {
        let f = secular_rates_per_k(&saturn, &direction(lon, lat)).varpi;
        json!({
            "label": label,
            "longitude_deg": lon,
            "latitude_deg": lat,
            "k_s2": tidal_parameter(DVARPI_PITJEVA_MAS_CY.0, f),
        })
    })
    .collect();
    json!({
        "k_before_v6": rows[0]["k_s2"],
        "k_gc": rows[1]["k_s2"],
        "published": K_GC[0].0,
        "directions": rows,
        "scope": "The published K is reproduced at the direction printed in arXiv v1-v5 and the \
                  journal (183.15, -5.61 deg). v6 corrected the direction to the Galactic Centre \
                  without recomputing K; there our K has the opposite sign. No global maximum K.",
    })
}
