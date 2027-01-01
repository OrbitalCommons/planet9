//! Film data from p9-2023-small-spacecraft; see its module documentation and headline tests.

use crate::comparison::Comparison;
use p9_2023_small_spacecraft::integrated::{PUBLISHED_GIANT_RATIO_APPROX, compute};
use p9_2023_small_spacecraft::orders::{deflection_angle, speed_from_beta};
use p9_2023_small_spacecraft::reference::{
    BETA, DEFLECTION_RAD, IMPACT_AU, MU_P9_EARTH, THRESHOLD_RAD,
};
use p9_core::constants::YEAR_DAYS;
use serde_json::{Value, json};
pub fn export() -> Value {
    let integrated = compute();
    let v = speed_from_beta(BETA);
    let curve: Vec<Value> = [15.0, 30.0, 45.0, 63.0]
        .into_iter()
        .map(|s| json!({"speed_au_year":s,"angle_rad":deflection_angle(s/YEAR_DAYS,IMPACT_AU)}))
        .collect();
    json!({"integrated":integrated,"maximum_magnetic_rad":integrated.maximum_magnetic_rad,
        "published_giant_ratio_approx":PUBLISHED_GIANT_RATIO_APPROX,
        "comparison": Comparison::ContextOnly.evaluate(integrated.maximum_magnetic_rad, "paper prints only a bound; plotted value needs digitising"),
        "planet_mass_earth":MU_P9_EARTH,"reference_speed_au_year":v*YEAR_DAYS,"deflection_rad":deflection_angle(v,IMPACT_AU),"published":DEFLECTION_RAD,"threshold_rad":THRESHOLD_RAD,"impact_au":IMPACT_AU,"curve":curve,"scope":"integrated values are context-only; the printed magnetic bound is too loose to test the model; case-B 50 AU ordering partly misses and drag speed trend misses; giant phases are unspecified"})
}
