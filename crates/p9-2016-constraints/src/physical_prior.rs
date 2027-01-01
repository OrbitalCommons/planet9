//! Section IV physical/orbital prior of Brown & Batygin (2016),
//! https://arxiv.org/html/1603.05712v2. This is a forward brightness model,
//! not a re-fit of the dynamical simulations or a historical survey mask.
use crate::detection_limits::{estimate_radius, predicted_v_magnitude, sky_position};
use p9_core::analysis::hansen::mean_to_true_anomaly;
use p9_core::coords::sky::ecliptic_to_equatorial;
use p9_core::types::P9Params;
use p9_core::units::km;
use rand::{rngs::StdRng, Rng, SeedableRng};
use serde::Serialize;
use std::f64::consts::TAU;

/// Section IV bounds, not posterior credible intervals.
pub const MASS_RANGE: [f64; 2] = [5.0, 20.0];
pub const INCLINATION_RANGE_DEG: [f64; 2] = [22.0, 40.0];
pub const ARG_PERI_RANGE_DEG: [f64; 2] = [120.0, 160.0];
pub const PERI_LONGITUDE_RANGE_DEG: [f64; 2] = [226.0, 256.0];
pub const ALBEDO_RANGE: [f64; 2] = [0.3, 0.75];

#[derive(Clone, Debug, Serialize)]
pub struct Sample {
    pub mass_earth: f64,
    pub a_au: f64,
    pub e: f64,
    pub inclination_deg: f64,
    pub argument_perihelion_deg: f64,
    pub perihelion_longitude_deg: f64,
    pub albedo: f64,
    pub ra_deg: f64,
    pub dec_deg: f64,
    pub distance_au: f64,
    pub v_mag: f64,
    pub v_aphelion: f64,
}

/// A uniform draw in the printed parameter ranges. Negative eccentricities
/// implied by a small corner of the approximate bounds are rejected. Mean
/// anomaly is uniform (a random observation time); the paper's Figure 10
/// instead displays whole orbital paths. Neither distribution is a posterior.
pub fn sample_population(n: usize, seed: u64) -> Vec<Sample> {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut samples = Vec::with_capacity(n);
    while samples.len() < n {
        let mass = rng.gen_range(MASS_RANGE[0]..MASS_RANGE[1]);
        let a = rng.gen_range(200.0 + 30.0 * mass..600.0 + 20.0 * mass);
        let e = 0.75 - ((250.0 + 20.0 * mass) / a).powi(8);
        if !(0.0..1.0).contains(&e) {
            continue;
        }
        let i: f64 = rng.gen_range(INCLINATION_RANGE_DEG[0]..INCLINATION_RANGE_DEG[1]);
        let omega: f64 = rng.gen_range(ARG_PERI_RANGE_DEG[0]..ARG_PERI_RANGE_DEG[1]);
        let longitude: f64 =
            rng.gen_range(PERI_LONGITUDE_RANGE_DEG[0]..PERI_LONGITUDE_RANGE_DEG[1]);
        let mut p9 = P9Params::nominal_2016();
        p9.mass_earth = mass;
        p9.a = a;
        p9.e = e;
        p9.i = i.to_radians();
        p9.omega = omega.to_radians();
        // The printed longitude is the physical perihelion direction, not Ω+ω.
        p9.omega_big = longitude.to_radians() - (p9.omega.sin() * p9.i.cos()).atan2(p9.omega.cos());
        let albedo = rng.gen_range(ALBEDO_RANGE[0]..ALBEDO_RANGE[1]);
        let nu = mean_to_true_anomaly(rng.gen_range(0.0..TAU), e);
        let radius = (estimate_radius(mass) / km(1.0)).value;
        let (lon, lat) = sky_position(&p9, nu);
        let (ra, dec) = ecliptic_to_equatorial(lon, lat);
        samples.push(Sample {
            mass_earth: mass,
            a_au: a,
            e,
            inclination_deg: i,
            argument_perihelion_deg: omega,
            perihelion_longitude_deg: longitude,
            albedo,
            ra_deg: ra.to_degrees().rem_euclid(360.0),
            dec_deg: dec.to_degrees(),
            distance_au: a * (1.0 - e * e) / (1.0 + e * nu.cos()),
            v_mag: predicted_v_magnitude(&p9, nu, albedo, radius),
            v_aphelion: predicted_v_magnitude(&p9, std::f64::consts::PI, albedo, radius),
        });
    }
    samples
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn physical_prior_has_the_printed_perihelion_direction() {
        for s in sample_population(512, 2016) {
            let mut p = P9Params::nominal_2016();
            p.a = s.a_au;
            p.e = s.e;
            p.i = s.inclination_deg.to_radians();
            p.omega = s.argument_perihelion_deg.to_radians();
            p.omega_big = s.perihelion_longitude_deg.to_radians()
                - (p.omega.sin() * p.i.cos()).atan2(p.omega.cos());
            let (lon, _) = sky_position(&p, 0.0);
            assert!(
                (lon.to_degrees().rem_euclid(360.0) - s.perihelion_longitude_deg).abs() < 1e-10
            );
            assert!(s.a_au >= 200.0 + 30.0 * s.mass_earth);
            assert!(s.a_au <= 600.0 + 20.0 * s.mass_earth);
            assert!((0.0..0.75).contains(&s.e));
            assert!(s.v_mag <= s.v_aphelion + 1e-10);
        }
    }
}
