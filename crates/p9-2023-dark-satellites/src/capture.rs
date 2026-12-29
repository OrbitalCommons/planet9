//! How many trans-Neptunian objects Planet Nine captures (Sec. 2).

use crate::reference::Perturber;
use p9_core::constants::EARTH_MASS_SOLAR;
use std::f64::consts::PI;

/// Capture distance (AU) from the energy argument of eq. (4), for an orbital
/// inclination `delta_i` (rad) between planet and object.
pub fn slingshot_distance_au(p9: &Perturber, delta_i: f64) -> f64 {
    p9.a_au * (1.0 - delta_i.cos()).powi(-3) * p9.mass_earth * EARTH_MASS_SOLAR
}

/// Radius of influence (AU), eq. (5).
pub fn influence_radius_au(p9: &Perturber) -> f64 {
    p9.a_au * (p9.mass_earth * EARTH_MASS_SOLAR).powf(0.4)
}

/// Volume (AU^3) swept by a disk of radius `b_au` along the orbit, eq. (6).
pub fn capture_volume_au3(p9: &Perturber, b_au: f64) -> f64 {
    2.0 * PI * p9.a_au * (1.0 - p9.e * p9.e / 2.0).sqrt() * PI * b_au * b_au
}

/// Volume (AU^3) of the annular slab standing in for the scattered disk.
pub fn disk_volume_au3(inner_au: f64, outer_au: f64, half_thickness_au: f64) -> f64 {
    2.0 * half_thickness_au * PI * (outer_au * outer_au - inner_au * inner_au)
}

/// Number of objects larger than `d_min_km`, extrapolated from `count` objects
/// larger than `d_ref_km` with the size distribution dN/dD ~ D^-q.
pub fn extrapolate_count(count: f64, d_ref_km: f64, d_min_km: f64, q: f64) -> f64 {
    count * (d_ref_km / d_min_km).powf(q - 1.0)
}
