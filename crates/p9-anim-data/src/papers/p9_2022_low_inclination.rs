//! Film data from p9-2022-low-inclination; see its module documentation and headline tests.
//!
//! The graded number is the nodal period of the best-fit orbit from the
//! crate's 320 Myr four-giant N-body run (`clones::integrate_clones`, the
//! ignored headline test `nbody_full_cycle_inclination_and_period`). That run
//! was measured at 586 seconds, so its sampled history is archived in
//! `data/p9-2022-low-inclination/best_fit_320myr.json` (see
//! [`crate::archive`]) and the period and inclination range are computed from
//! it here with the crate's own `CloneHistory` methods.

use crate::archive;
use p9_2022_low_inclination::clones::CloneHistory;
use p9_2022_low_inclination::orbit::{nominal_elements, perihelion_au};
use p9_2022_low_inclination::secular::{
    ecliptic_inclination_range, inclination_to_pole, invariable_pole, quadrupole_nodal_period_yr,
};
use p9_core::constants::RAD2DEG;
use p9_core::initial_conditions::planets::giant_planets_j2000;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

/// Length of the archived N-body run (years): one full nodal cycle.
const NBODY_YEARS: f64 = 3.2e8;
/// Chen et al. Section III: covariance clones in the no-extra-planet run.
const PUBLISHED_CLONE_COUNT: usize = 1000;
const ARCHIVE: &str = include_str!("../../data/p9-2022-low-inclination/best_fit_320myr.json");

/// The crate's `CloneHistory`, as archived.
#[derive(Serialize, Deserialize)]
struct History {
    survived: bool,
    t_yr: Vec<f64>,
    a: Vec<f64>,
    q: Vec<f64>,
    i: Vec<f64>,
    node_inv: Vec<f64>,
}

impl History {
    #[cfg(test)]
    fn of(h: &CloneHistory) -> Self {
        Self {
            survived: h.survived,
            t_yr: h.t_yr.clone(),
            a: h.a.clone(),
            q: h.q.clone(),
            i: h.i.clone(),
            node_inv: h.node_inv.clone(),
        }
    }

    fn result(self) -> CloneHistory {
        CloneHistory {
            survived: self.survived,
            t_yr: self.t_yr,
            a: self.a,
            q: self.q,
            i: self.i,
            node_inv: self.node_inv,
        }
    }
}

pub fn export() -> Value {
    let e = nominal_elements();
    let bodies = giant_planets_j2000();
    let pole = invariable_pole(&bodies);
    let i = inclination_to_pole(&e, &pole);
    let (lo, hi) = ecliptic_inclination_range(i, pole.z.acos());
    let t = quadrupole_nodal_period_yr(&e, &bodies, i) / 1e6;
    // Analytic precession cone: start at the maximum ecliptic tilt.
    let curve: Vec<Value> = (0..=120)
        .map(|k| {
            let phase = std::f64::consts::TAU * k as f64 / 120.0;
            let tilt = (i.cos() * pole.z - i.sin() * (1.0 - pole.z * pole.z).sqrt() * phase.cos())
                .clamp(-1.0, 1.0)
                .acos()
                .to_degrees();
            json!({"time_myr":t*k as f64/120.0,"inclination_deg":tilt})
        })
        .collect();

    // Independent nominal-orbit diagnostic; the author epoch/covariance and
    // inclination-period estimator remain unavailable. Do not call it an exact replication.
    let nbody = archive::result::<History>(ARCHIVE).result();
    let (nb_lo, nb_hi) = nbody.i_range();
    json!({
        "precession_curve":curve,
        "period_myr":t,
        "nbody_period_myr":nbody.nodal_period_yr() / 1e6,
        "nbody_span_myr":NBODY_YEARS / 1e6,
        "published_clone_count":PUBLISHED_CLONE_COUNT,
        "initialization_note":"Heliocentric inputs; osculating epoch assumed J2000.",
        "nbody_survived":nbody.survived,
        "nbody_max_dq_au":nbody.max_dq(),
        "nbody_inclination_range_deg":[nb_lo * RAD2DEG, nb_hi * RAD2DEG],
        "nbody_a_end_au":nbody.a.last().copied(),
        "nbody_time_myr":nbody.t_yr.iter().map(|t| t / 1e6).collect::<Vec<_>>(),
        "nbody_inclination_deg":nbody.i.iter().map(|i| i * RAD2DEG).collect::<Vec<_>>(),
        "published":100.0,
        "inclination_range_deg":[lo.to_degrees(),hi.to_degrees()],
        "perihelion_au":perihelion_au(&e),
        "scope":"one best-fit orbit for 320 Myr (the paper: 1000 clones for 1 Gyr); quadrupole clock shown for context"
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::archive::regenerate::{Spec, check_or_write};
    use p9_2022_low_inclination::clones::{DT_DAYS, integrate_clones, sample_clones};

    /// Samples recorded over the run (plus t = 0).
    const NBODY_SAMPLES: usize = 200;
    /// Clone-sampling seed of the crate's headline test; clone 0 is the best fit.
    const SEED: u64 = 2022;

    #[test]
    fn export_reads_the_archive() {
        let d = export();
        let p = d["nbody_period_myr"].as_f64().unwrap();
        assert!(d["nbody_survived"].as_bool().unwrap());
        // Own fixed-input regression, not a paper-agreement assertion.
        assert!(
            (p / 302.386_956_75 - 1.0).abs() < 0.001,
            "own regression: {p}"
        );
        assert!(
            p > 1.2 * d["published"].as_f64().unwrap(),
            "paper miss: {p}"
        );
        assert!(d["nbody_max_dq_au"].as_f64().unwrap() < 1.0);
        let range = d["nbody_inclination_range_deg"].as_array().unwrap();
        assert!((range[0].as_f64().unwrap() - 4.0).abs() < 1.0);
        assert!((range[1].as_f64().unwrap() - 7.0).abs() < 1.0);
    }

    /// Rerun the 320 Myr best-fit integration and compare it with the
    /// archive. One particle, one thread; measured 586 seconds.
    #[test]
    #[ignore = "320 Myr N-body run, measured about 10 CPU-minutes"]
    fn regenerate_nbody_archive() {
        let spec = Spec {
            paper_crate: "p9-2022-low-inclination",
            file: "best_fit_320myr.json",
            test: "papers::p9_2022_low_inclination::tests::regenerate_nbody_archive",
            inputs: json!({"call":"clones::integrate_clones(&sample_clones(1, 2022), 3.2e8, DT_DAYS, 200)[0]",
                           "seed":SEED,"t_years":NBODY_YEARS,"dt_days":DT_DAYS,
                           "n_samples":NBODY_SAMPLES,"input_frame":"heliocentric (paper Section II)","epoch_assumption":"J2000; paper epoch unpublished"}),
            crate_pool_threads: Some(1),
            count_tolerance: 0,
        };
        check_or_write(spec, ARCHIVE, || {
            let clones = sample_clones(1, SEED);
            let h = &integrate_clones(&clones, NBODY_YEARS, DT_DAYS, NBODY_SAMPLES)[0];
            serde_json::to_value(History::of(h)).expect("serialises")
        });
    }
}
