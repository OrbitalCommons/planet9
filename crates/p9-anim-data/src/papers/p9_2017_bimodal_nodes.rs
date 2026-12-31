//! Film data from p9-2017-bimodal-nodes; see its module documentation and headline tests.

use p9_2017_bimodal_nodes::analysis::{
    AVOIDED_RANGE_AU, centaurs_passing_cut, counts_after_named_exclusions, etnos_passing_cut,
};
use p9_2017_bimodal_nodes::comets::{
    FEB_2017, FIG1_TOP_BINS, FIG5_BINS, PUBLISHED_COMETS_A_LT_1000, deepest_dip, fig1_top_bins,
    fig5_bins, fig5_first_dip_significance, fig5_second_dip_significance, short_axis_comets,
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
    // Comets: JPL element file as archived 2017 February 2, 123 days before
    // the paper's data date.
    let comets = FEB_2017.comets();
    let fig5 = fig5_bins(&comets);
    let comet = json!({
        "snapshot_date":FEB_2017.date,
        "days_from_paper":FEB_2017.days_from_paper,
        "a_lt_1000_count":short_axis_comets(&comets).len(),
        "published_a_lt_1000_count":PUBLISHED_COMETS_A_LT_1000,
        "fig1_top_bins":fig1_top_bins(&comets),
        "published_fig1_top_bins":FIG1_TOP_BINS,
        "fig1_dip_sigma":deepest_dip(&fig1_top_bins(&comets)).significance(),
        "published_fig1_dip_sigma_above":8.0,
        "fig5_bins":fig5,
        "published_fig5_bins":FIG5_BINS,
        "fig5_first_dip_sigma":fig5_first_dip_significance(&fig5),
        "published_fig5_first_dip_sigma_above":4.0,
        "fig5_second_dip_sigma":fig5_second_dip_significance(&fig5),
        "published_fig5_second_dip_sigma":3.7,
    });
    // Section 5 prints 20 ETNOs + 21 Centaurs = 41.
    json!({"selected_count":selected,"published":41,"named_exclusion_count":e+c,"nodes":rows,"published_avoided_range_au":AVOIDED_RANGE_AU,"comets":comet,"scope":"Table 1 geometry, literal uncertainty cut and comet histograms from an archived JPL catalogue; the cut behind the paper's 118-object histogram is not stated"})
}
