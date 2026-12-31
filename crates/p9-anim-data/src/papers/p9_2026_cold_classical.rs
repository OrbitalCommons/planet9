//! Film data from p9-2026-cold-classical; see its module documentation and headline tests.

use p9_2026_cold_classical::published::M_CC_EARTH;
use p9_2026_cold_classical::secular::{A_CC_AU, particle_nodal_rates, s8};
use p9_2026_cold_classical::stirring::{
    ALBEDO_COLD, self_stirring_irms_deg, size_bins, total_mass_earth,
};
use p9_core::constants::EARTH_MASS_SOLAR;
use serde_json::{Value, json};
pub fn export() -> Value {
    let bins = size_bins(5.0, 300.0, 14, ALBEDO_COLD, 1.0);
    let (b, bn) = particle_nodal_rates(A_CC_AU);
    json!({"size_bins":bins.iter().map(|b|json!({"diameter_km":b.d_km,"mass_earth":b.mass*b.count/EARTH_MASS_SOLAR})).collect::<Vec<_>>(),"belt_mass_earth":total_mass_earth(&bins),"published":M_CC_EARTH,"self_stirred_i_deg":self_stirring_irms_deg(&bins),"nodal_rate_arcsec_year":b,"neptune_rate_arcsec_year":bn,"s8_arcsec_year":s8(),"scope":"size-distribution integration, stirring and secular rates; no 2100-run grid"})
}
