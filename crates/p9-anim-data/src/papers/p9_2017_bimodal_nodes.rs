//! Film data from p9-2017-bimodal-nodes; see its module documentation and headline tests.

use p9_2017_bimodal_nodes::analysis::{
    AVOIDED_RANGE_AU, centaurs_passing_cut, counts_after_named_exclusions, etnos_passing_cut,
};
use p9_2017_bimodal_nodes::nodes::{elements, nodal_distances};
use p9_2017_bimodal_nodes::tables::TABLE1;
use serde_json::{Value, json};
pub fn export() -> Value {
    let selected = etnos_passing_cut().len() + centaurs_passing_cut().len();
    let (e, c) = counts_after_named_exclusions();
    let rows: Vec<Value> = TABLE1
        .iter()
        .map(|r| {
            let (a, d) = nodal_distances(&elements(r.a_b, r.e_b, r.i_b_deg, r.omega_b_deg));
            json!({"name":r.name,"ascending_au":a,"descending_au":d,"inclination_deg":r.i_b_deg})
        })
        .collect();
    // Section 5 prints 20 ETNOs + 21 Centaurs = 41.
    json!({"selected_count":selected,"published":41,"named_exclusion_count":e+c,"nodes":rows,"published_avoided_range_au":AVOIDED_RANGE_AU,"scope":"Table 1 geometry and literal uncertainty cut; no comet significance"})
}
