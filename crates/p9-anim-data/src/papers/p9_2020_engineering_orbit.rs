//! Film data from p9-2020-engineering-orbit; see its module documentation and headline tests.

use p9_2020_engineering_orbit::{
    maximum_phase_deg, paper_phase_magnitude, period_years, resonance_offsets,
};
use serde_json::{Value, json};
pub fn export() -> Value {
    // Page 13: r=84.4 AU, phase 10 deg, V=18.93; page 15: a=233 AU.
    json!({"magnitude":paper_phase_magnitude(),"published":18.93,"maximum_phase_deg":maximum_phase_deg(84.4),"published_assumed_phase_deg":10.0,"resonance_offsets":resonance_offsets(),"period_years":period_years(233.0),"scope":"internal consistency audit, not an orbit inference"})
}
