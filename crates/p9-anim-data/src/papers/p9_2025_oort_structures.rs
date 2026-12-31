//! Torres (2025), arXiv:2510.23653: single stellar flybys through a disk
//! around the Sun and its four giant planets (the paper's set-up, the
//! crate's `run_with_planets`), at reduced particle counts so the export
//! stays near two minutes: 400 particles per inclination for Extended 1
//! (the paper and the crate's ignored full test use 1000) and 300 for
//! Compact 1 at 0°. The cluster runs ("Extended N", "Compact N") use
//! stand-in encounter histories and cost a quarter to half a core-hour per
//! system; they are not run here and appear only as context.

use p9_2025_oort_structures::flyby::{Disk, Encounter, Outcome, V_INF_KMS};
use p9_2025_oort_structures::planet_flyby::run_with_planets;
use p9_2025_oort_structures::planets::Model;
use p9_2025_oort_structures::{
    COMPACT_1_Q_AU, COMPACT_DISK_AU, EXTENDED_1_DISK_AU, EXTENDED_1_Q_AU, INCLINATIONS_DEG,
    INNER_OORT_CLOUD_AU, N_PARTICLES_SINGLE, PLANET_SEED, PUBLISHED_COMPACT_1_FEJ,
    PUBLISHED_EXTENDED_1_FEJ, PUBLISHED_EXTENDED_1_IOC, PUBLISHED_EXTENDED_N,
};
use serde_json::{Value, json};

/// Particles per Extended 1 inclination and for Compact 1 at 0°.
const N_EXTENDED: usize = 400;
const N_COMPACT: usize = 300;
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

/// 3σ of the difference of two binomial fractions with true value `p`,
/// over `n` (ours) and the paper's 1000 particles.
fn three_sigma(p: f64, n: usize) -> f64 {
    let p = p.max(1.0 / n as f64);
    3.0 * (p * (1.0 - p) * (1.0 / n as f64 + 1.0 / N_PARTICLES_SINGLE as f64)).sqrt()
}

pub fn export() -> Value {
    let (lo, hi) = INNER_OORT_CLOUD_AU;
    let mut extended = Vec::new();
    let mut particles = Vec::new();
    for (k, &inc) in INCLINATIONS_DEG.iter().enumerate() {
        let out = flyby(
            Model::Extended,
            EXTENDED_1_Q_AU,
            inc,
            EXTENDED_1_DISK_AU,
            N_EXTENDED,
        );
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
    let compact = flyby(
        Model::Compact,
        COMPACT_1_Q_AU,
        0.0,
        COMPACT_DISK_AU,
        N_COMPACT,
    );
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
        "compact_f_ej_0deg":c_fej,"published_compact_f_ej_0deg":c_pub,
        "compact_ratio":c_fej / c_pub,
        "compact_tol_3sigma":three_sigma(c_pub, N_COMPACT),
        "compact_captured":compact.captured_fraction(),
        "published_extended_n_ejected":PUBLISHED_EXTENDED_N.ejected,
        "scope":"single flybys with the four giant planets, 400 (Extended) and 300 (Compact) particles; cluster runs not repeated"
    })
}
