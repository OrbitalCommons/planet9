//! Clones of 514107 Ka'epaoka'awela (2015 BZ509) from Table 1 of Köhne &
//! Batygin (2020).
//!
//! The paper generates its 6200 S1 clones "using the observed orbital elements
//! and their uncertainties, see Tab. 1". Table 1 gives the six heliocentric
//! elements with 1-sigma uncertainties and no covariance, so each element is
//! drawn here from an independent Gaussian. The uncertainties are tiny
//! (1e-5 AU in a); with a ~7 ka Lyapunov time the clones decorrelate within
//! about 100 ka regardless of how the initial cloud is shaped.

use p9_core::constants::DEG2RAD;
use p9_core::types::OrbitalElements;
use rand::Rng;
use rand_distr::StandardNormal;

use crate::published::{
    BZ509_ARGPERI_DEG, BZ509_A_AU, BZ509_E, BZ509_I_DEG, BZ509_MEAN_ANOMALY_DEG, BZ509_NODE_DEG,
};

/// The nominal orbit of Table 1 (angles in radians).
pub fn nominal_elements() -> OrbitalElements {
    OrbitalElements {
        a: BZ509_A_AU.0,
        e: BZ509_E.0,
        i: BZ509_I_DEG.0 * DEG2RAD,
        omega_big: BZ509_NODE_DEG.0 * DEG2RAD,
        omega: BZ509_ARGPERI_DEG.0 * DEG2RAD,
        mean_anomaly: BZ509_MEAN_ANOMALY_DEG.0 * DEG2RAD,
    }
}

/// One clone: every element of Table 1 offset by an independent Gaussian of
/// its 1-sigma uncertainty.
pub fn draw_clone<R: Rng>(rng: &mut R) -> OrbitalElements {
    let mut draw = |(value, sigma): (f64, f64)| -> f64 {
        let z: f64 = rng.sample(StandardNormal);
        value + sigma * z
    };
    OrbitalElements {
        a: draw(BZ509_A_AU),
        e: draw(BZ509_E),
        i: draw(BZ509_I_DEG) * DEG2RAD,
        omega_big: draw(BZ509_NODE_DEG) * DEG2RAD,
        omega: draw(BZ509_ARGPERI_DEG) * DEG2RAD,
        mean_anomaly: draw(BZ509_MEAN_ANOMALY_DEG) * DEG2RAD,
    }
}

/// `n` clones from one generator.
pub fn draw_clones<R: Rng>(n: usize, rng: &mut R) -> Vec<OrbitalElements> {
    (0..n).map(|_| draw_clone(rng)).collect()
}

/// A replica of `parent` whose semi-major axis is changed by the fraction
/// `eps * U(-1, 1)`: the paper's re-cloning rule in S1 (eps = 1e-6) and its
/// clone generation in S3 (eps = 1e-9).
pub fn perturbed_replica<R: Rng>(
    parent: &OrbitalElements,
    eps: f64,
    rng: &mut R,
) -> OrbitalElements {
    let mut replica = *parent;
    replica.a *= 1.0 + eps * rng.gen_range(-1.0..1.0);
    replica
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    #[test]
    fn nominal_orbit_is_a_retrograde_jupiter_coorbital() {
        let el = nominal_elements();
        assert!((el.i / DEG2RAD - 163.0).abs() < 0.01);
        // Jupiter: a = 5.2026 AU. The clone is 1.2% inside it.
        assert!((el.a / 5.2026 - 1.0).abs() < 0.02);
        // Perihelion 3.18 AU, aphelion 7.10 AU: crosses Jupiter's orbit.
        assert!((el.a * (1.0 - el.e) - 3.1836).abs() < 1e-3);
        assert!((el.a * (1.0 + el.e) - 7.0971).abs() < 1e-3);
    }

    #[test]
    fn clone_scatter_matches_table1_sigmas() {
        let mut rng = StdRng::seed_from_u64(7);
        let clones = draw_clones(4000, &mut rng);
        let rms = |f: &dyn Fn(&OrbitalElements) -> f64, mean: f64| -> f64 {
            (clones.iter().map(|c| (f(c) - mean).powi(2)).sum::<f64>() / clones.len() as f64).sqrt()
        };
        let sa = rms(&|c| c.a, BZ509_A_AU.0);
        let se = rms(&|c| c.e, BZ509_E.0);
        let sw = rms(&|c| c.omega / DEG2RAD, BZ509_ARGPERI_DEG.0);
        assert!(
            (sa / BZ509_A_AU.1 - 1.0).abs() < 0.05,
            "sigma_a ratio {}",
            sa / BZ509_A_AU.1
        );
        assert!(
            (se / BZ509_E.1 - 1.0).abs() < 0.05,
            "sigma_e ratio {}",
            se / BZ509_E.1
        );
        assert!(
            (sw / BZ509_ARGPERI_DEG.1 - 1.0).abs() < 0.05,
            "sigma_omega ratio {}",
            sw / BZ509_ARGPERI_DEG.1
        );
    }

    #[test]
    fn replica_changes_only_the_semi_major_axis() {
        let mut rng = StdRng::seed_from_u64(1);
        let parent = nominal_elements();
        let replica = perturbed_replica(&parent, 1e-6, &mut rng);
        assert!(replica.a != parent.a);
        assert!((replica.a / parent.a - 1.0).abs() <= 1e-6);
        assert_eq!(replica.e, parent.e);
        assert_eq!(replica.mean_anomaly, parent.mean_anomaly);
    }
}
