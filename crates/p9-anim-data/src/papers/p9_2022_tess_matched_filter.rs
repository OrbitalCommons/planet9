//! Nominal TESS track geometry, not observed significance/completeness.
use p9_2022_tess_matched_filter::geometry::archived_geometry;
use p9_2022_tess_matched_filter::{paper_displacement_px, reflex_displacement_px};
use serde_json::{Value, json};
pub fn export() -> Value {
    let geometry = archived_geometry();
    // Ganapathi Table 1 distances are used only by the legacy approximate rule.
    let rows: Vec<Value> = geometry.iter().zip([("Sedna",86.2),("BP519",54.4),("TG422",36.8)])
        .map(|(g,(name,distance))| {
            let [dx,dy] = g.displacement_pixels();
            json!({"name":name,"distance_au":distance,"pixels":dx,"vertical_pixels":dy,
                "approximate_pixels":paper_displacement_px(distance),
                "published_pixels":g.published_shift_px[0],"published_vertical_pixels":g.published_shift_px[1],
                "baseline_days":g.epochs_jd_tt[1]-g.epochs_jd_tt[0]})
        }).collect();
    json!({"tg422_pixels":geometry[2].displacement_pixels()[0],"published":geometry[2].published_shift_px[0],
        "objects":rows,"ideal_reflex_50au_pixels":reflex_displacement_px(50.0),
        "scope":"nominal tracks from public geometry; no real-TESS recovery or completeness"})
}
