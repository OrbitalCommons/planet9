//! Appendix C: a possible HD 7977 flyby (m = 1.07 M☉, v = 26.8 km/s,
//! b ≈ 3,900 AU, 2.8 Myr ago) acting on P9 at a9 = 700 AU.
//!
//! The paper takes the star's ICRS position and velocity from Gaia DR3,
//! turns them to the ecliptic frame, starts the star 1 pc away with the Gaia
//! velocity, and shifts the start position until b ≈ 3,900 AU (the 5%
//! quantile of the perihelion distance in Bailer-Jones 2022, Table 1:
//! 0.019 pc). P9's mean anomaly is varied in 12 steps of 30°.
//!
//! Here the same is done with the Gaia DR3 astrometry of source
//! 510911618569239040 (from the Gaia archive, `gaiadr3.gaia_source`). The
//! star is receding almost radially, so its velocity direction is its
//! present sky position to within 0.1°. The paper does not say along which
//! direction the start position is shifted; the natural choice, used here,
//! keeps the Gaia geometry: the impact vector points where the straight-line
//! trajectory through the present position passes closest to the Sun (the
//! direction opposite the proper motion). The proper motion is 0.14 mas/yr
//! with pmdec consistent with zero, so that direction is uncertain by about
//! 15°; [`hd7977_shifts_rotated`] turns it about the velocity to show how
//! much it matters.

use crate::encounter::Encounter;
use crate::ensemble::pool;
use crate::system::{integrate_window, outer_solar_system, DT_DAYS, P9_SET_700};
use nalgebra::Vector3;
use p9_core::constants::{DEG2RAD, PC_AU, RAD2DEG};
use p9_core::coords::sky::equatorial_to_ecliptic_matrix;
use rayon::prelude::*;

/// HD 7977 mass (M☉), Appendix C.
pub const HD7977_MASS_SOLAR: f64 = 1.07;
/// HD 7977 speed (km/s), Appendix C and Bailer-Jones (2022) Table 1.
pub const HD7977_SPEED_KMS: f64 = 26.8;
/// Impact parameter (AU), Appendix C.
pub const HD7977_B_AU: f64 = 3_900.0;

/// Gaia DR3 510911618569239040 (epoch 2016.0, ICRS): right ascension and
/// declination (deg), parallax (mas), proper motion in α* and δ (mas/yr),
/// radial velocity (km/s).
pub const GAIA_RA_DEG: f64 = 20.131_652_206_655_247;
pub const GAIA_DEC_DEG: f64 = 61.882_521_645_503_466;
pub const GAIA_PARALLAX_MAS: f64 = 13.211_847_460_727_075;
pub const GAIA_PMRA_MAS_YR: f64 = 0.144_110_095_016_391_2;
pub const GAIA_PMDEC_MAS_YR: f64 = 0.009_536_279_528_663_762;
pub const GAIA_RV_KMS: f64 = 26.756_247;

/// km/s per (mas/yr)/mas.
const KMS_PER_MAS_YR_PER_MAS: f64 = 4.740_47;

/// Largest |Δa| (AU), |Δe|, |ΔI| (deg) over the 12 mean anomalies.
#[derive(Debug, Clone, Copy)]
pub struct HdShift {
    pub da_au: f64,
    pub de: f64,
    pub di_deg: f64,
}

/// HD 7977's velocity direction and the direction from the Sun to the
/// closest point of its straight-line path, both unit vectors in the
/// ecliptic frame, from the Gaia DR3 astrometry.
pub fn gaia_geometry() -> (Vector3<f64>, Vector3<f64>) {
    let (sin_a, cos_a) = (GAIA_RA_DEG * DEG2RAD).sin_cos();
    let (sin_d, cos_d) = (GAIA_DEC_DEG * DEG2RAD).sin_cos();
    let r_hat = Vector3::new(cos_d * cos_a, cos_d * sin_a, sin_d);
    let east = Vector3::new(-sin_a, cos_a, 0.0);
    let north = Vector3::new(-sin_d * cos_a, -sin_d * sin_a, cos_d);
    let k = KMS_PER_MAS_YR_PER_MAS / GAIA_PARALLAX_MAS;
    let vel = GAIA_RV_KMS * r_hat + k * (GAIA_PMRA_MAS_YR * east + GAIA_PMDEC_MAS_YR * north);
    let to_ecl = equatorial_to_ecliptic_matrix();
    let v_hat = (to_ecl * vel).normalize();
    let r_ecl = to_ecl * r_hat;
    let b_hat = (r_ecl - r_ecl.dot(&v_hat) * v_hat).normalize();
    (v_hat, b_hat)
}

/// The Appendix C encounter with the impact vector turned by `azimuth_deg`
/// about the velocity (0 = the Gaia geometry).
pub fn hd7977_encounter(azimuth_deg: f64) -> Encounter {
    let (s_hat, b0) = gaia_geometry();
    let (sin_p, cos_p) = (azimuth_deg * DEG2RAD).sin_cos();
    Encounter {
        mass_solar: HD7977_MASS_SOLAR,
        v_inf_kms: HD7977_SPEED_KMS,
        b_au: HD7977_B_AU,
        s_hat,
        b_hat: cos_p * b0 + sin_p * s_hat.cross(&b0),
    }
}

/// Shifts of P9 (a9 = 700 AU, 10 M⊕, with the giant planets) for each of the
/// 12 mean anomalies at the start of the trajectory, the star going from
/// 1 pc inbound to 1 pc outbound: (Δa in AU, Δe, ΔI in degrees) per anomaly,
/// from P9's Jacobi elements.
pub fn hd7977_shifts_rotated(azimuth_deg: f64) -> Vec<(f64, f64, f64)> {
    let enc = hd7977_encounter(azimuth_deg);
    pool().install(|| {
        (0..12)
            .into_par_iter()
            .map(|j| {
                let mut bodies = outer_solar_system(&P9_SET_700, j as f64 * 30.0 * DEG2RAD);
                let r = integrate_window(&mut bodies, &enc, PC_AU, DT_DAYS);
                (
                    r.after.a - r.before.a,
                    r.after.e - r.before.e,
                    (r.after.i - r.before.i) * RAD2DEG,
                )
            })
            .collect()
    })
}

/// Largest absolute shifts over the 12 mean anomalies.
pub fn largest_shift(shifts: &[(f64, f64, f64)]) -> HdShift {
    let max =
        |f: fn(&(f64, f64, f64)) -> f64| shifts.iter().map(|s| f(s).abs()).fold(0.0, f64::max);
    HdShift {
        da_au: max(|s| s.0),
        de: max(|s| s.1),
        di_deg: max(|s| s.2),
    }
}
