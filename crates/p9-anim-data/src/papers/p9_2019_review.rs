//! Film export for `p9-2019-review`: the numbers its scene and ledger entry draw.

use p9_2019_clustering::kbo_sample::paper_sample_a230;
use p9_2019_review::detection_prospects::{brightness_table, survey_limits};
use p9_2019_review::parameter_survey::{
    ParameterGrid, critical_semi_major_axis, has_anti_aligned_island,
};
use p9_2019_review::revised_parameters::{
    P9ParameterSet, ParameterRange, best_fit_5me, best_fit_10me, original_2016, revised_2019,
};
use p9_core::types::P9Params;
use serde_json::{Value, json};

use super::p9_2016_evidence::{orbit_json, p9_orbit_json};

fn range_json(r: &ParameterRange) -> Value {
    json!({"min": r.min, "max": r.max, "best": r.best})
}

fn set_json(s: &P9ParameterSet) -> Value {
    json!({
        "label": s.label,
        "mass": range_json(&s.mass_earth),
        "a": range_json(&s.a),
        "e": range_json(&s.e),
        "i": range_json(&s.i_deg),
    })
}

/// Step of the crate's onset scan (AU): `critical_semi_major_axis` returns the
/// first grid point with an anti-aligned island, so the onset lies in the grid
/// interval just below it.
const SCAN_STEP_AU: f64 = 25.0;
/// Quadrature points, as in `critical_semi_major_axis`.
const N_QUAD: usize = 48;
/// Bisection stops once the bracket is this narrow (AU).
const ONSET_RESOLUTION_AU: f64 = 0.5;

/// The onset of the anti-aligned island, bisected inside the grid interval
/// that brackets it; the midpoint of the final bracket.
fn refined_onset(p9: &P9Params) -> Option<f64> {
    let mut hi = critical_semi_major_axis(p9)?;
    let mut lo = hi - SCAN_STEP_AU;
    while hi - lo > ONSET_RESOLUTION_AU {
        let mid = 0.5 * (lo + hi);
        if has_anti_aligned_island(mid, p9, N_QUAD) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

pub fn export() -> Value {
    let before = P9Params::nominal_2016();
    let after = P9Params::revised_2019();
    let a_c_before = critical_semi_major_axis(&before);
    let a_c_after = critical_semi_major_axis(&after);

    let fits: Vec<Value> = best_fit_5me()
        .iter()
        .chain(best_fit_10me().iter())
        .map(|p| {
            let mut orbit = p9_orbit_json("fit", p);
            orbit["a_c"] = json!(critical_semi_major_axis(p));
            orbit
        })
        .collect();

    let brightness: Vec<Value> = brightness_table()
        .iter()
        .map(|b| {
            json!({
                "label": b.label,
                "mass": b.mass_earth,
                "v_perihelion_bright": b.v_perihelion_bright,
                "v_perihelion_faint": b.v_perihelion_faint,
                "v_aphelion_bright": b.v_aphelion_bright,
                "v_aphelion_faint": b.v_aphelion_faint,
            })
        })
        .collect();
    let surveys: Vec<Value> = survey_limits()
        .iter()
        .map(|s| json!({"name": s.name, "v_limit": s.v_limit}))
        .collect();

    let objects: Vec<Value> = paper_sample_a230()
        .iter()
        .map(|k| orbit_json(k.name, &k.elements))
        .collect();

    json!({
        "mass": after.mass_earth,
        "a": after.a,
        "e": after.e,
        "i": after.i.to_degrees(),
        "orbit_2016": p9_orbit_json("Batygin & Brown 2016", &before),
        "orbit_2019": p9_orbit_json("Batygin et al. 2019", &after),
        "ranges_2016": set_json(&original_2016()),
        "ranges_2019": set_json(&revised_2019()),
        "a_c_2016": a_c_before,
        "a_c": a_c_after,
        "a_c_refined_2016": refined_onset(&before),
        "a_c_refined": refined_onset(&after),
        "a_c_scan_step_au": SCAN_STEP_AU,
        "fits": fits,
        "n_simulations": ParameterGrid::paper_grid().count_viable(),
        "brightness": brightness,
        "surveys": surveys,
        "objects": objects,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refined_onset_lies_inside_the_grid_interval_that_brackets_it() {
        for p9 in [P9Params::nominal_2016(), P9Params::revised_2019()] {
            let grid = critical_semi_major_axis(&p9).unwrap();
            let refined = refined_onset(&p9).unwrap();
            println!("grid onset {grid} AU, refined onset {refined} AU");
            assert!(refined > grid - SCAN_STEP_AU && refined <= grid);
            // The bracket's ends are what the bisection assumed.
            assert!(!has_anti_aligned_island(grid - SCAN_STEP_AU, &p9, N_QUAD));
            assert!(has_anti_aligned_island(grid, &p9, N_QUAD));
        }
    }
}
