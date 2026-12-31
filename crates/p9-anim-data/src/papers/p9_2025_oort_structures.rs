//! Torres (2025), arXiv:2510.23653: single stellar flybys through a disk
//! around the Sun and its four giant planets (the paper's set-up, the
//! crate's `run_with_planets`), at reduced particle counts so the export
//! stays near two minutes: 400 particles per inclination for Extended 1
//! (the paper and the crate's ignored full test use 1000) and 300 for
//! Compact 1 at 0°. The cluster runs ("Extended N", "Compact N") use
//! stand-in encounter histories and cost a quarter to half a core-hour per
//! system; they are not run here and appear only as context.
//!
//! The six flybys (about two minutes at four threads) are archived in
//! `data/p9-2025-oort-structures/single_flybys_400_300.json` (see
//! [`crate::archive`]): per flyby the star's closest approach and, per
//! particle, the initial semimajor axis, the final heliocentric energy and
//! the collided/captured flags. They are rebuilt into the crate's `Outcome`
//! (final states and planets are not archived and are left empty), whose
//! fractions give every number below.

use p9_2025_oort_structures::flyby::{FinalOrbit, Outcome};
use p9_2025_oort_structures::{
    COMPACT_1_Q_AU, COMPACT_DISK_AU, EXTENDED_1_DISK_AU, EXTENDED_1_Q_AU, INCLINATIONS_DEG,
    INNER_OORT_CLOUD_AU, N_PARTICLES_SINGLE, PUBLISHED_COMPACT_1_FEJ, PUBLISHED_EXTENDED_1_FEJ,
    PUBLISHED_EXTENDED_1_IOC, PUBLISHED_EXTENDED_N,
};
use p9_core::types::StateVector;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::archive;

/// Particles per Extended 1 inclination and for Compact 1 at 0°.
const N_EXTENDED: usize = 400;
const N_COMPACT: usize = 300;
const ARCHIVE: &str = include_str!("../../data/p9-2025-oort-structures/single_flybys_400_300.json");

/// One flyby, as archived: per-particle columns of the crate's `Outcome`.
#[derive(Serialize, Deserialize)]
struct Flyby {
    star_closest_au: f64,
    halted_chunks: usize,
    a0: Vec<f64>,
    /// `None` for collided particles, whose energy the crate sets to NaN
    /// (JSON has no NaN; nothing reads it, since a collided particle is
    /// neither bound nor unbound).
    energy: Vec<Option<f64>>,
    /// Indices of particles removed by a collision.
    collided: Vec<usize>,
    /// Indices of particles left orbiting the star.
    captured: Vec<usize>,
}

impl Flyby {
    #[cfg(test)]
    fn of(out: &Outcome) -> Self {
        let which = |f: fn(&FinalOrbit) -> bool| -> Vec<usize> {
            (0..out.orbits.len())
                .filter(|&k| f(&out.orbits[k]))
                .collect()
        };
        Self {
            star_closest_au: out.star_closest_au,
            halted_chunks: out.halted_chunks,
            a0: out.orbits.iter().map(|o| o.a0).collect(),
            energy: out
                .orbits
                .iter()
                .map(|o| o.energy.is_finite().then_some(o.energy))
                .collect(),
            collided: which(|o| o.collided),
            captured: which(|o| o.captured),
        }
    }

    fn outcome(self) -> Outcome {
        let orbits = self
            .a0
            .iter()
            .zip(&self.energy)
            .enumerate()
            .map(|(k, (&a0, &energy))| FinalOrbit {
                a0,
                energy: energy.unwrap_or(f64::NAN),
                state: StateVector::zero(),
                collided: self.collided.contains(&k),
                captured: self.captured.contains(&k),
            })
            .collect();
        Outcome {
            orbits,
            planets: Vec::new(),
            halted_chunks: self.halted_chunks,
            star_closest_au: self.star_closest_au,
        }
    }
}

/// 3σ of the difference of two binomial fractions with true value `p`,
/// over `n` (ours) and the paper's 1000 particles.
fn three_sigma(p: f64, n: usize) -> f64 {
    let p = p.max(1.0 / n as f64);
    3.0 * (p * (1.0 - p) * (1.0 / n as f64 + 1.0 / N_PARTICLES_SINGLE as f64)).sqrt()
}

/// The archived flybys: Extended 1 at each of `INCLINATIONS_DEG`, then
/// Compact 1 at 0°.
#[derive(Serialize, Deserialize)]
struct Flybys {
    extended: Vec<Flyby>,
    compact: Flyby,
}

pub fn export() -> Value {
    let (lo, hi) = INNER_OORT_CLOUD_AU;
    let archived: Flybys = archive::result(ARCHIVE);
    assert_eq!(archived.extended.len(), INCLINATIONS_DEG.len());
    let mut extended = Vec::new();
    let mut particles = Vec::new();
    for ((k, &inc), run) in INCLINATIONS_DEG.iter().enumerate().zip(archived.extended) {
        assert_eq!(run.a0.len(), N_EXTENDED);
        let out = run.outcome();
        let f_ej = out.unbound_fraction();
        let published = PUBLISHED_EXTENDED_1_FEJ[k];
        extended.push(json!({
            "inc_deg":inc,"f_ej":f_ej,"published_f_ej":published,
            "tol_3sigma":three_sigma(published, N_EXTENDED),
            "inner_oort":out.bound_fraction_in(lo, hi),
            "published_inner_oort":PUBLISHED_EXTENDED_1_IOC[k].1,
            "star_closest_au":out.star_closest_au
        }));
        if k == 0 {
            // Initial and final semimajor axis of every particle at 0°.
            particles = out
                .orbits
                .iter()
                .map(|o| json!({"a0":o.a0,"a":o.bound().then(|| o.a()),"unbound":o.unbound()}))
                .collect();
        }
    }
    assert_eq!(archived.compact.a0.len(), N_COMPACT);
    let compact = archived.compact.outcome();
    let c_fej = compact.unbound_fraction();
    let c_pub = PUBLISHED_COMPACT_1_FEJ[0];
    json!({
        "n_extended":N_EXTENDED,"n_compact":N_COMPACT,"paper_n":N_PARTICLES_SINGLE,
        "extended_q_au":EXTENDED_1_Q_AU,"extended_disk_au":EXTENDED_1_DISK_AU,
        "compact_q_au":COMPACT_1_Q_AU,"compact_disk_au":COMPACT_DISK_AU,
        "inner_oort_au":INNER_OORT_CLOUD_AU,
        "extended":extended,"particles_0deg":particles,
        "extended_f_ej_0deg":extended[0]["f_ej"],
        "published_extended_f_ej_0deg":PUBLISHED_EXTENDED_1_FEJ[0],
        "extended_tol_3sigma_0deg":extended[0]["tol_3sigma"],
        "compact_f_ej_0deg":c_fej,"published_compact_f_ej_0deg":c_pub,
        "compact_ratio":c_fej / c_pub,
        "compact_tol_3sigma":three_sigma(c_pub, N_COMPACT),
        "compact_captured":compact.captured_fraction(),
        "published_extended_n_ejected":PUBLISHED_EXTENDED_N.ejected,
        "scope":"single flybys with the four giant planets, 400 (Extended) and 300 (Compact) particles; cluster runs not repeated"
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::archive::regenerate::{Spec, check_or_write};
    use p9_2025_oort_structures::PLANET_SEED;
    use p9_2025_oort_structures::flyby::{Disk, Encounter, MAX_THREADS, V_INF_KMS};
    use p9_2025_oort_structures::planet_flyby::run_with_planets;
    use p9_2025_oort_structures::planets::Model;

    /// The crate tests' disk seed.
    const SEED: u64 = 2025;

    fn flyby(model: Model, q_au: f64, inc_deg: f64, edges: (f64, f64), n: usize) -> Outcome {
        let encounter = Encounter {
            mass_msun: 1.0,
            q_au,
            v_inf_kms: V_INF_KMS,
            inc_deg,
        };
        let disk = Disk {
            a_in: edges.0,
            a_out: edges.1,
            n,
            seed: SEED,
        };
        run_with_planets(&encounter, 0.0, &disk, &model.planets(PLANET_SEED))
    }

    #[test]
    fn export_reads_the_archive() {
        assert_eq!(
            export()["particles_0deg"].as_array().map(Vec::len),
            Some(N_EXTENDED)
        );
    }

    /// Rerun the six single flybys and compare them, particle by particle,
    /// with the archive. Particles are integrated in fixed chunks collected
    /// in order, so the comparison is exact.
    #[test]
    #[ignore = "reruns the archived single flybys, about two minutes"]
    fn regenerate_flybys_archive() {
        let spec = Spec {
            paper_crate: "p9-2025-oort-structures",
            file: "single_flybys_400_300.json",
            test: "papers::p9_2025_oort_structures::tests::regenerate_flybys_archive",
            inputs: json!({"call":"planet_flyby::run_with_planets, 1 Msun star at V_INF_KMS, phase 0",
                           "extended":{"q_au":EXTENDED_1_Q_AU,"disk_au":EXTENDED_1_DISK_AU,
                                       "inc_deg":INCLINATIONS_DEG,"n":N_EXTENDED},
                           "compact":{"q_au":COMPACT_1_Q_AU,"disk_au":COMPACT_DISK_AU,
                                      "inc_deg":0.0,"n":N_COMPACT},
                           "disk_seed":SEED,"planet_seed":PLANET_SEED}),
            crate_pool_threads: Some(MAX_THREADS),
            count_tolerance: 0,
        };
        check_or_write(spec, ARCHIVE, || {
            let extended = INCLINATIONS_DEG
                .iter()
                .map(|&inc| {
                    let out = flyby(
                        Model::Extended,
                        EXTENDED_1_Q_AU,
                        inc,
                        EXTENDED_1_DISK_AU,
                        N_EXTENDED,
                    );
                    Flyby::of(&out)
                })
                .collect();
            let compact = flyby(
                Model::Compact,
                COMPACT_1_Q_AU,
                0.0,
                COMPACT_DISK_AU,
                N_COMPACT,
            );
            serde_json::to_value(Flybys {
                extended,
                compact: Flyby::of(&compact),
            })
            .expect("serialises")
        });
    }
}
