//! Film data from p9-2017-planet-x-audit; see its module documentation and headline tests.

use p9_2017_planet_x_audit::{Frame, Method, PAPER_SPAN_DAYS, reconstruct};
use serde_json::{Value, json};
pub fn export() -> Value {
    // Corrected epoch and converged reduced step from tests/headline.rs.
    let r = reconstruct(0.125, Frame::Ecliptic, Method::WisdomHolman);
    // Table 3, including the published Venus difference (not its inconsistent subtraction).
    let published = [0.11, 0.30, 31.7, -3.10];
    json!({"earth_period_change_days":r.endpoint_changes_days[2],"published":published[2],"published_period_changes_days":published,"period_changes_days":r.endpoint_changes_days,"bodies":["Mercury","Venus","Earth","Mars"],"closest_earth_au":r.closest_earth_au,"closest_day":r.closest_day_from_start,"span_days":PAPER_SPAN_DAYS,"step_days":0.125,"scope":"corrected epoch, ecliptic Table 2 interpretation; exact GUI geometry unspecified"})
}
