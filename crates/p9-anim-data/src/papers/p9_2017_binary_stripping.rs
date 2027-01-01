//! Film data from p9-2017-binary-stripping; see its module documentation and headline tests.
//!
//! The Monte Carlo applies the paper's selection at perigee (the closest
//! approach of the test orbit and Earth's orbit), as its Sect. 2.2 specifies
//! through arXiv:1406.0715. The pole separation is the barycentric one, which
//! is what the paper's "4.059°" is.

use crate::comparison::Comparison;
use p9_2017_binary_stripping::chance::{Epoch, SEED, monte_carlo};
use p9_2017_binary_stripping::pair::{
    RF98_BARYCENTRIC, RF98_HELIOCENTRIC, VN112_BARYCENTRIC, VN112_HELIOCENTRIC, pair_geometry,
};
use p9_2017_binary_stripping::published::{MC_JOINT_UPPER, POLE_SEP_DEG};
use serde_json::{Value, json};

pub fn export() -> Value {
    // Same reduced sample/seed as tests/headline.rs, not the disruption ensemble.
    let (pop, f) = monte_carlo(20_000, 1_000_000, Epoch::Perigee, SEED);
    let barycentric = pair_geometry(&VN112_BARYCENTRIC, &RF98_BARYCENTRIC);
    let heliocentric = pair_geometry(&VN112_HELIOCENTRIC, &RF98_HELIOCENTRIC);
    json!({
        "joint_probability": f.joint,
        "published": MC_JOINT_UPPER,
        "pole_probability": f.pole,
        "perihelion_probability": f.perihelion,
        "independent_product": f.pole * f.perihelion,
        "survivors": pop.survivors.len(),
        "drawn": pop.drawn,
        "pole_separation_deg": barycentric.pole_sep_deg,
        "published_pole_separation_deg": POLE_SEP_DEG,
        "heliocentric_pole_separation_deg": heliocentric.pole_sep_deg,
        "perihelion_separation_deg": barycentric.perihelion_sep_deg,
        "comparison": Comparison::UpperLimit(MC_JOINT_UPPER)
            .evaluate(f.joint, "above the paper's joint-probability limit"),
        "scope": "alignment Monte Carlo with the selection at perigee; no binary-stripping \
                  N-body ensemble",
    })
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

    #[test]
    fn exported_pole_separation_is_like_with_like() {
        let d = export();
        let ours = d["pole_separation_deg"].as_f64().unwrap();
        let published = d["published_pole_separation_deg"].as_f64().unwrap();
        assert!((ours - published).abs() < 0.0005, "{ours}");
    }
}
