//! Film data from p9-2017-binary-stripping; see its module documentation and headline tests.

use crate::comparison::Comparison;
use p9_2017_binary_stripping::chance::{Epoch, pair_fractions, synthetic_population};
use p9_2017_binary_stripping::pair::{RF98, VN112, pair_geometry};
use p9_2017_binary_stripping::published::MC_JOINT_UPPER;
use rand::{SeedableRng, rngs::StdRng};
use serde_json::{Value, json};
pub fn export() -> Value {
    // Same reduced sample/seed as tests/headline.rs, not the disruption ensemble.
    let mut rng = StdRng::seed_from_u64(1709_06813);
    let pop = synthetic_population(20_000, Epoch::Random, &mut rng);
    let f = pair_fractions(&pop.survivors, 1_000_000, &mut rng);
    let g = pair_geometry(&VN112, &RF98);
    json!({"joint_probability":f.joint,"published":MC_JOINT_UPPER,"pole_probability":f.pole,"perihelion_probability":f.perihelion,"independent_product":f.pole*f.perihelion,"survivors":pop.survivors.len(),"drawn":pop.drawn,"pole_separation_deg":g.pole_sep_deg,"perihelion_separation_deg":g.perihelion_sep_deg,"comparison":Comparison::UpperLimit(MC_JOINT_UPPER).evaluate(f.joint,"above the paper's joint-probability limit"),"scope":"alignment Monte Carlo; no binary-stripping N-body ensemble"})
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exported_upper_limit_remains_a_miss() {
        let d = export();
        assert_eq!(d["comparison"]["kind"], "upper_limit");
        assert_eq!(d["comparison"]["within"], false);
        assert!(d["joint_probability"].as_f64().unwrap() > d["published"].as_f64().unwrap());
    }
}
