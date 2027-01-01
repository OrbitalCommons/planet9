//! Headline numbers of Torres (2025), arXiv:2510.23653.
//!
//! Tolerances. Analytic numbers (Eqs. 6–7) are checked to the rounding of the
//! printed value. Ejected and inner-Oort-cloud fractions are binomial counts
//! over the paper's 1000 (or 2000) particles and ours, so "reproduced" means
//! the difference is within 3σ of two independent samples,
//! `3 √(2 p (1−p) / N)` with `p` the published value. A number that misses is
//! asserted at the value our model gives (within 3σ of our own sample, or
//! exactly where the run is deterministic and paper-scale) and its ratio to
//! the published value is asserted to be outside the reproduced band, so the
//! test fails if the miss ever closes.
//!
//! "No planets" is the restricted three-body model this crate started with
//! (Sun, star, test particles); "planets" adds the four giant planets as the
//! paper does. Paper-scale runs with planets are `#[ignore]`d; each has a
//! reduced version in the default suite.
//!
//! The cluster tests ("Extended N", "Compact N") run on encounter histories
//! drawn from the cluster the paper describes, not on the paper's own
//! histories, which are not published. Their numbers describe that stand-in.

use rand::rngs::StdRng;
use rand::SeedableRng;
use rayon::prelude::*;

use p9_core::constants::YEAR_DAYS;
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::types::MassiveBody;

use p9_2025_oort_structures::cluster::{
    imf_fraction_above, imf_mean_mass, sample_history, Passage, DURATION_MYR,
};
use p9_2025_oort_structures::cluster_run::{
    run_ensemble, run_passages, Ensemble, Fate, Settings, SystemOutcome,
};
use p9_2025_oort_structures::flyby::{worker_pool, Disk, Encounter, Outcome, V_INF_KMS};
use p9_2025_oort_structures::planet_flyby::{run_with_planets, run_with_planets_from, StarOrigin};
use p9_2025_oort_structures::planets::{compact_planets, planet_orbit, Model, COMPACT_PLANET_A_AU};
use p9_2025_oort_structures::size_distribution::SizeDistribution;
use p9_2025_oort_structures::{
    CompactNStatistics, ExtendedNStatistics, APPENDIX_COMPACT_Q_AU, APPENDIX_EXTENDED_Q_AU,
    APPENDIX_MASSES_MSUN, COMPACT_1_Q_AU, COMPACT_DISK_AU, COMPACT_N_REGIONS_AU,
    EXTENDED_1_DISK_AU, EXTENDED_1_Q_AU, EXTENDED_DISK_AU, INCLINATIONS_DEG, INNER_OORT_CLOUD_AU,
    ISO_DISK_MASS_EARTH, N_PARTICLES_APPENDIX, N_PARTICLES_SINGLE, PLANET_SEED,
    PUBLISHED_APPENDIX_COMPACT_FEJ, PUBLISHED_APPENDIX_COMPACT_VINF_KMS,
    PUBLISHED_APPENDIX_EXTENDED_FEJ, PUBLISHED_APPENDIX_EXTENDED_VINF_KMS,
    PUBLISHED_CLUSTER_VINF_KMS, PUBLISHED_COMPACT_1_FAMILIES, PUBLISHED_COMPACT_1_FEJ,
    PUBLISHED_COMPACT_1_VINF_KMS, PUBLISHED_COMPACT_N, PUBLISHED_EXTENDED_1_FEJ,
    PUBLISHED_EXTENDED_1_IOC, PUBLISHED_EXTENDED_N, PUBLISHED_IMF_FRACTION_ABOVE_2,
    PUBLISHED_IMF_FRACTION_ABOVE_8, PUBLISHED_IMF_MEAN_MASS_MSUN, PUBLISHED_ISO_YIELDS,
    PUBLISHED_N_PER_EARTH_MASS,
};

const SEED: u64 = 2025;

fn encounter(mass: f64, q: f64, inc: f64) -> Encounter {
    Encounter {
        mass_msun: mass,
        q_au: q,
        v_inf_kms: V_INF_KMS,
        inc_deg: inc,
    }
}

fn disk(edges: (f64, f64), n: usize) -> Disk {
    Disk {
        a_in: edges.0,
        a_out: edges.1,
        n,
        seed: SEED,
    }
}

/// The reduced model: no planets, star on its exact hyperbola.
fn flyby(mass: f64, q: f64, inc: f64, edges: (f64, f64), n: usize) -> Outcome {
    encounter(mass, q, inc).run(&disk(edges, n))
}

/// The paper's set-up: the model's four planets, star with `ω = 0`.
fn flyby_with_planets(
    model: Model,
    mass: f64,
    q: f64,
    inc: f64,
    edges: (f64, f64),
    n: usize,
) -> Outcome {
    run_with_planets(
        &encounter(mass, q, inc),
        0.0,
        &disk(edges, n),
        &model.planets(PLANET_SEED),
    )
}

/// The N-body integrator with no planets: the reduced model again, at a
/// tenth of the cost of [`flyby`] for the compact disk.
fn flyby_nbody_no_planets(mass: f64, q: f64, inc: f64, edges: (f64, f64), n: usize) -> Outcome {
    run_with_planets(&encounter(mass, q, inc), 0.0, &disk(edges, n), &[])
}

/// 3σ of the difference of two binomial fractions with true value `p`, each
/// over `n` trials (floored at one count so `p = 0` is not a zero band).
fn three_sigma(p: f64, n: usize) -> f64 {
    let p = p.max(1.0 / n as f64);
    3.0 * (2.0 * p * (1.0 - p) / n as f64).sqrt()
}

/// 3σ of one binomial fraction `p` over `n` trials.
fn three_sigma_single(p: f64, n: usize) -> f64 {
    let p = p.max(1.0 / n as f64);
    3.0 * (p * (1.0 - p) / n as f64).sqrt()
}

/// Every planet ends within 5% of its starting semimajor axis and below
/// eccentricity `max_e`.
fn assert_planets_kept(out: &Outcome, start: &[MassiveBody], max_e: f64) {
    assert_planets_within(out, start, 0.05, max_e);
}

fn assert_planets_within(out: &Outcome, start: &[MassiveBody], max_da: f64, max_e: f64) {
    assert_eq!(out.halted_chunks, 0);
    for (end, start) in out.planets.iter().zip(start) {
        let (a0, _) = planet_orbit(start);
        let (a, e) = planet_orbit(end);
        assert!(
            (a / a0 - 1.0).abs() < max_da && e < max_e,
            "{}: a {a0:.2} -> {a:.2}, e {e:.3}",
            end.name
        );
    }
}

// ---------------------------------------------------------------- Sect. 4

#[test]
fn eq6_kilometre_bodies_per_earth_mass() {
    // Printed to three significant figures: 0.5% covers the rounding.
    let ours = SizeDistribution::torres_2025().number_per_earth_mass(1.0e3);
    let ratio = ours / PUBLISHED_N_PER_EARTH_MASS;
    assert!((ratio - 1.0).abs() < 5e-3, "N(>1 km)/M_⊕ = {ours:.4e}");
}

#[test]
fn eq7_iso_yields_for_a_20_earth_mass_disk() {
    // Printed to two significant figures (1.1e11 rounds anything within
    // ±4.5%): 5% tolerance.
    let sd = SizeDistribution::torres_2025();
    for (f_ej, published) in PUBLISHED_ISO_YIELDS {
        let ours = sd.iso_yield(ISO_DISK_MASS_EARTH, 1.0e3, f_ej);
        assert!(
            (ours / published - 1.0).abs() < 0.05,
            "f_ej {f_ej}: N_ISO {ours:.3e} vs {published:.1e}"
        );
    }
}

// ------------------------------------------- Sect. 3.1.1, Extended 1 (q = 300 au)

/// Extended 1 with planets at paper scale (measured by
/// `extended_1_with_planets_full`): unbound and inner-Oort-cloud fractions at
/// 0°, 30°, 60°, 90°.
const EXT1_FEJ: [f64; 4] = [0.207, 0.195, 0.092, 0.0];
const EXT1_IOC: [f64; 4] = [0.072, 0.062, 0.105, 0.122];
/// The same with the star's pericentre 90° from the node, at 30°, 60°, 90°
/// (measured by `extended_1_orientation_and_disk_edge_sensitivity`).
const EXT1_FEJ_W90: [f64; 3] = [0.190, 0.078, 0.0];
/// The same (ω = 0) for a 40–160 au disk, at 0°, 30°, 60°.
const EXT1_FEJ_160: [f64; 3] = [0.102, 0.074, 0.016];

#[test]
fn extended_1_without_planets() {
    // The reduced model at paper scale (1000 particles per inclination).
    // Unbound: ours 20.5%, 18.6%, 9.0%, 0.0% vs 20.2%, 18.4%, 9.4%, 0%.
    // Inner Oort cloud (200 < a < 10^4 au): ours 5.6%, 5.5%, 9.9%, 10.5%
    // vs 6.4%, 5.2%, 9.4%, 12%. All eight within 3σ.
    let (lo, hi) = INNER_OORT_CLOUD_AU;
    for (k, inc) in INCLINATIONS_DEG.iter().enumerate() {
        let out = flyby(
            1.0,
            EXTENDED_1_Q_AU,
            *inc,
            EXTENDED_1_DISK_AU,
            N_PARTICLES_SINGLE,
        );
        let ours = out.unbound_fraction();
        let ioc = out.bound_fraction_in(lo, hi);
        println!("Extended 1 without planets, i = {inc}°: f_ej {ours:.3}, inner OC {ioc:.3}");
        let published = PUBLISHED_EXTENDED_1_FEJ[k];
        if published == 0.0 {
            assert_eq!(ours, 0.0, "i = {inc}°: polar flyby unbinds nothing");
        } else {
            let tol = three_sigma(published, N_PARTICLES_SINGLE);
            assert!(
                (ours - published).abs() < tol,
                "i = {inc}°: f_ej {ours:.3} vs {published} (tol {tol:.3})"
            );
        }
        let published = PUBLISHED_EXTENDED_1_IOC[k].1;
        let tol = three_sigma(published, N_PARTICLES_SINGLE);
        assert!(
            (ioc - published).abs() < tol,
            "i = {inc}°: inner OC {ioc:.3} vs {published} (tol {tol:.3})"
        );
    }
}

/// Extended 1 with the four planets at `i = 0°`, reduced to 80 particles.
#[test]
fn extended_1_with_planets_reduced() {
    // Published 20.2% unbound; with planets at paper scale we get 20.7%
    // (see the ignored test). 80 particles: 3σ of an 80-particle sample is
    // 0.13, widened by a tenth for the published sample's own scatter.
    let n = 80;
    let planets = giant_planets_j2000();
    let out = flyby_with_planets(
        Model::Extended,
        1.0,
        EXTENDED_1_Q_AU,
        0.0,
        EXTENDED_1_DISK_AU,
        n,
    );
    let ours = out.unbound_fraction();
    let tol = three_sigma_single(PUBLISHED_EXTENDED_1_FEJ[0], n) * 1.1;
    assert!(
        (ours - PUBLISHED_EXTENDED_1_FEJ[0]).abs() < tol,
        "f_ej {ours:.3} (tol {tol:.3})"
    );
    // "the planets remain in stable orbits" (Sect. 3.3).
    assert_planets_kept(&out, &planets, 0.1);
}

/// Extended 1 with the four planets, all four inclinations at 1000 particles
/// (7 minutes on 6 threads of a busy machine).
#[test]
#[ignore]
fn extended_1_with_planets_full() {
    // f_ej   published 20.2%, 18.4%, 9.4%, 0%
    //        no planets 20.5%, 18.6%, 9.0%, 0.0%
    //        planets   EXT1_FEJ below: all four within 3σ.
    // inner Oort cloud (200 < a < 10^4 au)
    //        published 6.4%, 5.2%, 9.4%, 12%
    //        no planets 5.6%, 5.5%, 9.9%, 10.5%
    //        planets   EXT1_IOC below: all four within 3σ.
    let planets = giant_planets_j2000();
    let (lo, hi) = INNER_OORT_CLOUD_AU;
    for (k, inc) in INCLINATIONS_DEG.iter().enumerate() {
        let out = flyby_with_planets(
            Model::Extended,
            1.0,
            EXTENDED_1_Q_AU,
            *inc,
            EXTENDED_1_DISK_AU,
            N_PARTICLES_SINGLE,
        );
        let f_ej = out.unbound_fraction();
        let ioc = out.bound_fraction_in(lo, hi);
        println!(
            "Extended 1 i = {inc}°: f_ej {f_ej:.3} (published {}), inner OC {ioc:.3} (published {}), v_inf {:?} km/s, captured {:.3}, collided {:.3}",
            PUBLISHED_EXTENDED_1_FEJ[k],
            PUBLISHED_EXTENDED_1_IOC[k].1,
            out.median_v_inf_kms(),
            out.captured_fraction(),
            out.collided_fraction()
        );
        assert!(
            (f_ej - EXT1_FEJ[k]).abs() < 0.01,
            "i = {inc}°: f_ej {f_ej:.3}"
        );
        assert!(
            (ioc - EXT1_IOC[k]).abs() < 0.01,
            "i = {inc}°: inner OC {ioc:.3}"
        );
        let published = PUBLISHED_EXTENDED_1_FEJ[k];
        assert!(
            (f_ej - published).abs() < three_sigma(published, N_PARTICLES_SINGLE),
            "i = {inc}°: f_ej {f_ej:.3} vs {published}"
        );
        let published = PUBLISHED_EXTENDED_1_IOC[k].1;
        assert!(
            (ioc - published).abs() < three_sigma(published, N_PARTICLES_SINGLE),
            "i = {inc}°: inner OC {ioc:.3} vs {published}"
        );
        assert_planets_kept(&out, &planets, 0.1);
    }
}

/// What the Extended 1 match depends on (8 minutes on 6 threads).
#[test]
#[ignore]
fn extended_1_orientation_and_disk_edge_sensitivity() {
    // (a) Orientation. The paper gives only the inclination. We put the
    // star's pericentre on the line of nodes (ω = 0, REBOUND's default);
    // with pericentre 90° from the node the unbound fractions are
    // EXT1_FEJ_W90 (19.0%, 7.8%, 0% against 18.4%, 9.4%, 0%), still within
    // 3σ: the match does not depend on that choice.
    let planets = giant_planets_j2000();
    for (k, inc) in [30.0, 60.0, 90.0].into_iter().enumerate() {
        let out = run_with_planets(
            &encounter(1.0, EXTENDED_1_Q_AU, inc),
            90.0,
            &disk(EXTENDED_1_DISK_AU, N_PARTICLES_SINGLE),
            &planets,
        );
        let f_ej = out.unbound_fraction();
        println!(
            "Extended 1, ω = 90°, i = {inc}°: f_ej {f_ej:.3} (published {}), inner OC {:.3}",
            PUBLISHED_EXTENDED_1_FEJ[k + 1],
            out.bound_fraction_in(INNER_OORT_CLOUD_AU.0, INNER_OORT_CLOUD_AU.1)
        );
        assert!(
            (f_ej - EXT1_FEJ_W90[k]).abs() < 0.01,
            "ω = 90°, i = {inc}°: {f_ej:.3}"
        );
        let published = PUBLISHED_EXTENDED_1_FEJ[k + 1];
        assert!(
            (f_ej - published).abs() < three_sigma(published, N_PARTICLES_SINGLE),
            "ω = 90°, i = {inc}°: f_ej {f_ej:.3} vs {published}"
        );
    }
    // (b) Disk edge. Sect. 3.3 says the Extended 1 disk extends "up to
    // 200 au"; the dotted initial CDF of Fig. 2 stops at −1/a ≈ −0.0062
    // (160 au). With 40–160 au the unbound fractions fall to EXT1_FEJ_160
    // against 20.2%, 18.4%, 9.4%: only the 200 au edge reproduces.
    for (k, inc) in [0.0, 30.0, 60.0].into_iter().enumerate() {
        let out = flyby_with_planets(
            Model::Extended,
            1.0,
            EXTENDED_1_Q_AU,
            inc,
            (EXTENDED_1_DISK_AU.0, 160.0),
            N_PARTICLES_SINGLE,
        );
        let f_ej = out.unbound_fraction();
        println!(
            "Extended 1, disk 40-160 au, i = {inc}°: f_ej {f_ej:.3} (published {})",
            PUBLISHED_EXTENDED_1_FEJ[k]
        );
        assert!(
            (f_ej - EXT1_FEJ_160[k]).abs() < 0.01,
            "160 au, i = {inc}°: {f_ej:.3}"
        );
        let published = PUBLISHED_EXTENDED_1_FEJ[k];
        assert!(
            published - f_ej > three_sigma(published, N_PARTICLES_SINGLE),
            "160 au edge now reproduces at i = {inc}°?"
        );
    }
}

// --------------------------------------------- Sect. 3.2.1, Compact 1 (q = 75 au)

/// Compact 1 at `i = 0°` without planets, 400 particles.
#[test]
fn compact_1_without_planets_reduced() {
    // NOT reproduced: 9.3% of 400 (9.5% of 1000) vs 2.4%, ratio 3.9.
    // Every unbound particle ends in orbit around the star.
    let n = 400;
    let out = flyby_nbody_no_planets(1.0, COMPACT_1_Q_AU, 0.0, COMPACT_DISK_AU, n);
    let ours = out.unbound_fraction();
    assert!(
        (ours - 0.095).abs() < three_sigma_single(0.095, n),
        "f_ej {ours:.3}"
    );
    assert!(ours / PUBLISHED_COMPACT_1_FEJ[0] > 2.0, "now within reach?");
    assert_eq!(out.captured_fraction(), ours);
}

/// Compact 1 at `i = 0°` with the Nice-model planets, 120 particles.
#[test]
fn compact_1_with_planets_reduced() {
    // NOT reproduced: 11.3% at paper scale (ignored test) vs 2.4%, ratio
    // 4.7. Asserted at the paper-scale value within 3σ of a 120-particle
    // sample (0.087), and above the published value by more than the 3σ of
    // a published-size sample.
    let n = 120;
    let planets = compact_planets(PLANET_SEED);
    let out = flyby_with_planets(Model::Compact, 1.0, COMPACT_1_Q_AU, 0.0, COMPACT_DISK_AU, n);
    let ours = out.unbound_fraction();
    assert!(
        (ours - COMPACT1_FEJ[0]).abs() < three_sigma_single(COMPACT1_FEJ[0], n),
        "f_ej {ours:.3}"
    );
    assert!(
        ours - PUBLISHED_COMPACT_1_FEJ[0] > three_sigma_single(PUBLISHED_COMPACT_1_FEJ[0], n),
        "f_ej {ours:.3}: now within reach?"
    );
    // The planets are excited but stay (Sect. 3.3: "a close encounter
    // triggers the migration and excitation of the planets").
    assert_planets_kept(&out, &planets, 0.1);
}

/// Compact 1 with planets at paper scale (measured by
/// `compact_1_with_planets_full`): unbound fractions at 0°, 30°, 60°, 90°,
/// the median heliocentric `v∞` of the unbound at 0° [km/s] and the
/// Tisserand families `[T_U < 2.5, 2.5–3, > 3]` at 0°, 60°, 90°.
const COMPACT1_FEJ: [f64; 4] = [0.113, 0.061, 0.0, 0.0];
const COMPACT1_VINF_KMS: f64 = 4.67;
/// Unbound fraction at 0° against pericentre distance [au], and at 75 au
/// for a second draw of the planets' angles (measured by
/// `compact_1_pericentre_sensitivity`).
const COMPACT1_FEJ_VS_Q: [(f64, f64); 4] =
    [(60.0, 0.270), (85.0, 0.049), (90.0, 0.018), (100.0, 0.001)];
const COMPACT1_FEJ_SEED7: f64 = 0.104;
/// `(planet seed, closest approach [au], unbound fraction)` at 0° and a
/// nominal 75 au when the star's hyperbola is drawn about the Sun.
const COMPACT1_SUN_ORIGIN: [(u64, f64, f64); 2] = [(PLANET_SEED, 78.6, 0.062), (7, 62.7, 0.202)];
const COMPACT1_FAMILIES: [[f64; 3]; 3] = [
    [0.045, 0.209, 0.746],
    [0.035, 0.076, 0.889],
    [0.0, 0.003, 0.997],
];

/// Compact 1, all four inclinations at 1000 particles, without and with
/// planets (5 minutes on 6 threads).
#[test]
#[ignore]
fn compact_1_with_planets_full() {
    // f_ej   published  2.4%, 0.5%, 0%, 0%
    //        no planets 9.5%, 5.6%, 0%, 0%      (ratios 4.0, 11)
    //        planets    COMPACT1_FEJ            (ratios 4.7, 12)
    // The 60° and 90° zeros reproduce; 0° and 30° do not, and adding the
    // planets moves them slightly further away.
    let before_ref = [0.095, 0.056, 0.0, 0.0];
    let planets = compact_planets(PLANET_SEED);
    for (k, inc) in INCLINATIONS_DEG.iter().enumerate() {
        let before = flyby_nbody_no_planets(
            1.0,
            COMPACT_1_Q_AU,
            *inc,
            COMPACT_DISK_AU,
            N_PARTICLES_SINGLE,
        );
        let after = flyby_with_planets(
            Model::Compact,
            1.0,
            COMPACT_1_Q_AU,
            *inc,
            COMPACT_DISK_AU,
            N_PARTICLES_SINGLE,
        );
        let families = after.tisserand_families(COMPACT_PLANET_A_AU[3]);
        println!(
            "Compact 1 i = {inc}°: f_ej published {} / no planets {:.3} / planets {:.3}; v_inf {:?} km/s; captured {:.3}; collided {:.3}; T_U families {families:.3?}",
            PUBLISHED_COMPACT_1_FEJ[k],
            before.unbound_fraction(),
            after.unbound_fraction(),
            after.median_v_inf_kms(),
            after.captured_fraction(),
            after.collided_fraction()
        );
        let published = PUBLISHED_COMPACT_1_FEJ[k];
        if published == 0.0 {
            assert_eq!(before.unbound_fraction(), 0.0, "i = {inc}°");
            assert_eq!(after.unbound_fraction(), 0.0, "i = {inc}°");
        } else {
            assert!((before.unbound_fraction() - before_ref[k]).abs() < 0.01);
            let ours = after.unbound_fraction();
            assert!(
                (ours - COMPACT1_FEJ[k]).abs() < 0.01,
                "i = {inc}°: {ours:.3}"
            );
            assert!(
                ours - published > three_sigma(published, N_PARTICLES_SINGLE),
                "i = {inc}°: now within reach?"
            );
        }
        if k == 0 {
            // v∞ ≃ 2.5 km/s published (Sect. 4): ours is 1.9 times that.
            // Nine in ten of our unbound particles are in orbit around the
            // star, so this "v∞" is mostly their orbital speed about it.
            let v = after.median_v_inf_kms().expect("ejecta");
            assert!((v - COMPACT1_VINF_KMS).abs() < 0.2, "v∞ {v:.2}");
            assert!(v / PUBLISHED_COMPACT_1_VINF_KMS > 1.5);
            assert!(after.captured_fraction() > 0.8 * after.unbound_fraction());
        }
        // Tisserand families (published at 0°, 60°, 90°).
        if let Some(j) = PUBLISHED_COMPACT_1_FAMILIES
            .iter()
            .position(|(i, _)| i == inc)
        {
            for (ours, reference) in families.iter().zip(COMPACT1_FAMILIES[j]) {
                assert!(
                    (ours - reference).abs() < 0.015,
                    "i = {inc}°: {families:.3?}"
                );
            }
        }
        assert_planets_kept(&after, &planets, 0.1);
    }
    // Families against the paper (fractions of the bound particles):
    //   0°  published 6%, 5.5%, 88.5%   ours 4.5%, 20.9%, 74.6%
    //   60° published 1.7%, 6.3%, 92%   ours 3.5%, 7.6%, 88.9%
    //   90° published 0%, 3%, 97%       ours 0%, 0.3%, 99.7%
    // The 0° scattered tail (2.5 ≤ T_U < 3) is 3.8 times the published one:
    // our flyby stirs the disk harder at 0°, like the unbound fraction says.
    let tail_ratio = COMPACT1_FAMILIES[0][1] / PUBLISHED_COMPACT_1_FAMILIES[0].1[1];
    assert!(tail_ratio > 3.0);
}

/// How steeply the Compact 1 result depends on the pericentre distance
/// (4 to 6 minutes on 6 threads).
#[test]
#[ignore]
fn compact_1_pericentre_sensitivity() {
    // The paper calls q⋆ ≃ 75 au "the minimum pericenter distance at which
    // the SSA ... begins to produce ISOs" and quotes 2.4% there and "only
    // ∼90 particles" at 60 au (Appendix A.1; 9% of 1000, 4.5% of 2000).
    // With planets we get COMPACT1_FEJ_VS_Q: 27% at 60 au, 11.3% at 75 au,
    // 4.9% at 85 au, 1.8% at 90 au and one particle in 1000 at 100 au. The
    // published 2.4% is what a pericentre near 88 au gives here, and our
    // onset of ISO production is at 100 au, not 75 au.
    for (q, reference) in COMPACT1_FEJ_VS_Q {
        let out = flyby_with_planets(
            Model::Compact,
            1.0,
            q,
            0.0,
            COMPACT_DISK_AU,
            N_PARTICLES_SINGLE,
        );
        let ours = out.unbound_fraction();
        println!("Compact 1, i = 0°, q = {q} au: f_ej {ours:.3}");
        assert!((ours - reference).abs() < 0.01, "q = {q}: f_ej {ours:.3}");
    }
    // A second draw of the planets' orbital angles changes little: the
    // result does not hinge on where the planets are during the flyby.
    let out = run_with_planets(
        &encounter(1.0, COMPACT_1_Q_AU, 0.0),
        0.0,
        &disk(COMPACT_DISK_AU, N_PARTICLES_SINGLE),
        &compact_planets(7),
    );
    let ours = out.unbound_fraction();
    println!("Compact 1, i = 0°, q = 75 au, planet seed 7: f_ej {ours:.3}");
    assert!(
        (ours - COMPACT1_FEJ_SEED7).abs() < 0.01,
        "seed 7: f_ej {ours:.3}"
    );
    assert!((out.star_closest_au - COMPACT_1_Q_AU).abs() < 0.1);
}

/// Compact 1 at 0° with the star's hyperbola set up about the Sun instead
/// of the barycentre (2 minutes on 6 threads).
#[test]
#[ignore]
fn compact_1_star_placed_about_the_sun() {
    // Jupiter's phase at the start then decides how close the star really
    // comes (COMPACT1_SUN_ORIGIN: closest approach [au] and unbound
    // fraction for two draws of the planets' angles), and the unbound
    // fraction follows. The paper does not say how the star was placed; a
    // set-up like this makes a nominal "q⋆ ≃ 75 au" run behave like a
    // closer or a wider one.
    let measured: Vec<(f64, f64)> = COMPACT1_SUN_ORIGIN
        .iter()
        .map(|&(seed, _, _)| {
            let out = run_with_planets_from(
                &encounter(1.0, COMPACT_1_Q_AU, 0.0),
                0.0,
                &disk(COMPACT_DISK_AU, N_PARTICLES_SINGLE),
                &compact_planets(seed),
                StarOrigin::Sun,
            );
            let ours = out.unbound_fraction();
            println!(
                "Compact 1, i = 0°, star about the Sun, planet seed {seed}: closest approach {:.1} au, f_ej {ours:.3}",
                out.star_closest_au
            );
            (out.star_closest_au, ours)
        })
        .collect();
    for ((q, f_ej), (seed, q_ref, f_ref)) in measured.into_iter().zip(COMPACT1_SUN_ORIGIN) {
        assert!((q - q_ref).abs() < 0.5, "seed {seed}: closest {q:.1} au");
        assert!((f_ej - f_ref).abs() < 0.01, "seed {seed}: f_ej {f_ej:.3}");
    }
}

// ------------------------------------------------------------- Appendix A

/// Appendix A.1 heaviest perturber without planets, 400 particles.
#[test]
fn appendix_a1_b9_star_without_planets_reduced() {
    // f_ej: ours ~49% vs 40.9%, ratio 1.2 (NOT within 3σ at 2000
    // particles). v∞ ours ~10 km/s vs 9.3 (reproduced; the published value
    // is a characteristic speed, 15% tolerance).
    let n = 400;
    let out = flyby_nbody_no_planets(9.0, APPENDIX_COMPACT_Q_AU, 0.0, COMPACT_DISK_AU, n);
    let ratio = out.unbound_fraction() / PUBLISHED_APPENDIX_COMPACT_FEJ[2];
    assert!((1.05..1.35).contains(&ratio), "f_ej ratio {ratio:.3}");
    let v = out.median_v_inf_kms().expect("ejecta");
    let v_ratio = v / PUBLISHED_APPENDIX_COMPACT_VINF_KMS[2];
    assert!((v_ratio - 1.0).abs() < 0.15, "v∞ {v:.2} km/s");
}

/// Appendix A.1 with planets at paper scale (measured by
/// `appendix_a1_with_planets_full`): unbound fractions and median `v∞`
/// [km/s] for 2, 5, 9 M_⊙.
const A1_FEJ: [f64; 3] = [0.107, 0.346, 0.543];
const A1_VINF_KMS: [f64; 3] = [6.01, 7.34, 9.81];

/// Appendix A.1, 2/5/9 M_⊙ at 90 au on the compact disk, 2000 particles,
/// without and with planets (6 minutes on 6 threads).
#[test]
#[ignore]
fn appendix_a1_with_planets_full() {
    // f_ej   published  2.5%, 20.1%, 40.9%
    //        no planets 8.1%, 31.3%, 49.1%   (ratios 3.2, 1.56, 1.20)
    //        planets    A1_FEJ               (ratios 4.3, 1.72, 1.33)
    // v∞     published  5, 7, 9.3 km/s
    //        no planets 5.6, 7.7, 10.0       (ratios 1.13, 1.10, 1.07)
    //        planets    A1_VINF_KMS          (ratios 1.20, 1.05, 1.05)
    // f_ej is NOT reproduced; v∞ is within 15% for 5 and 9 M_⊙ and 20%
    // high for 2 M_⊙.
    let before_ref = [0.081, 0.313, 0.491];
    let planets = compact_planets(PLANET_SEED);
    for (k, mass) in APPENDIX_MASSES_MSUN.iter().enumerate() {
        let before = flyby_nbody_no_planets(
            *mass,
            APPENDIX_COMPACT_Q_AU,
            0.0,
            COMPACT_DISK_AU,
            N_PARTICLES_APPENDIX,
        );
        let after = flyby_with_planets(
            Model::Compact,
            *mass,
            APPENDIX_COMPACT_Q_AU,
            0.0,
            COMPACT_DISK_AU,
            N_PARTICLES_APPENDIX,
        );
        let ours = after.unbound_fraction();
        let v = after.median_v_inf_kms().expect("ejecta");
        let planet_line: Vec<String> = after
            .planets
            .iter()
            .map(|b| format!("{} e {:.3}", b.name, planet_orbit(b).1))
            .collect();
        println!(
            "Appendix A.1 {mass} M_sun: f_ej published {} / no planets {:.3} / planets {ours:.3}; v_inf {v:.2} km/s (published {}); captured {:.3}; collided {:.3}; {planet_line:?}",
            PUBLISHED_APPENDIX_COMPACT_FEJ[k],
            before.unbound_fraction(),
            PUBLISHED_APPENDIX_COMPACT_VINF_KMS[k],
            after.captured_fraction(),
            after.collided_fraction()
        );
        assert!((before.unbound_fraction() - before_ref[k]).abs() < 0.01);
        assert!(
            (ours - A1_FEJ[k]).abs() < 0.01,
            "{mass} M_⊙: f_ej {ours:.3}"
        );
        let published = PUBLISHED_APPENDIX_COMPACT_FEJ[k];
        assert!(
            ours - published > three_sigma(published, N_PARTICLES_APPENDIX),
            "{mass} M_⊙: now within reach?"
        );
        assert!((v - A1_VINF_KMS[k]).abs() < 0.3, "{mass} M_⊙: v∞ {v:.2}");
        let v_ratio = v / PUBLISHED_APPENDIX_COMPACT_VINF_KMS[k];
        assert!((v_ratio - 1.0).abs() < 0.25, "{mass} M_⊙: v∞ {v:.2} km/s");
        // "all four giant planets remain bound and nearly circular": they
        // do, though the 9 M_⊙ star moves Uranus from 14.2 to 13.4 au
        // (e 0.09) and Neptune from 11.5 to 11.9 au (e 0.05).
        assert_planets_within(&after, &planets, 0.08, 0.12);
    }
}

#[test]
fn appendix_a2_extended_disk_without_planets() {
    // Paper scale (2000 particles, ~1.3 s per mass).
    // NOT within 3σ: ours 66.3%, 80.4%, 87.2% vs 61%, 72%, 76%
    // (ratios 1.09, 1.12, 1.15). The excess grows with perturber mass; we
    // assert the 1.0–1.2 ratio band our model gives. v∞ medians 2.0, 2.4,
    // 2.8 km/s against the paper's "≃ 2–3 km/s": the range is approximate,
    // so allow 10% beyond each edge.
    let (lo, hi) = PUBLISHED_APPENDIX_EXTENDED_VINF_KMS;
    for (mass, published) in APPENDIX_MASSES_MSUN
        .iter()
        .zip(PUBLISHED_APPENDIX_EXTENDED_FEJ)
    {
        let out = flyby(
            *mass,
            APPENDIX_EXTENDED_Q_AU,
            0.0,
            EXTENDED_DISK_AU,
            N_PARTICLES_APPENDIX,
        );
        let ratio = out.unbound_fraction() / published;
        assert!(
            (1.0..1.2).contains(&ratio),
            "{mass} M_⊙: f_ej ratio {ratio:.3}"
        );
        let v = out.median_v_inf_kms().expect("ejecta");
        assert!(
            (0.9 * lo..1.1 * hi).contains(&v),
            "{mass} M_⊙: v∞ {v:.2} km/s"
        );
    }
}

/// Appendix A.2 with planets at paper scale (measured by
/// `appendix_a2_with_planets_full`).
const A2_FEJ: [f64; 3] = [0.655, 0.801, 0.8775];
const A2_VINF_KMS: [f64; 3] = [2.00, 2.46, 2.75];

/// Appendix A.2, 2/5/9 M_⊙ at 300 au on the 40–1000 au disk with planets,
/// 2000 particles (5 minutes on 6 threads).
#[test]
#[ignore]
fn appendix_a2_with_planets_full() {
    // f_ej   published  61%, 72%, 76%
    //        no planets 66.3%, 80.4%, 87.2%   (ratios 1.09, 1.12, 1.15)
    //        planets    65.5%, 80.1%, 87.8%   (ratios 1.07, 1.11, 1.15)
    // v∞     published "≃ 2–3 km/s"; planets 2.00, 2.46, 2.75 km/s.
    // f_ej is NOT within 3σ with or without planets; v∞ is in range.
    let planets = giant_planets_j2000();
    let (lo, hi) = PUBLISHED_APPENDIX_EXTENDED_VINF_KMS;
    for (k, mass) in APPENDIX_MASSES_MSUN.iter().enumerate() {
        let out = flyby_with_planets(
            Model::Extended,
            *mass,
            APPENDIX_EXTENDED_Q_AU,
            0.0,
            EXTENDED_DISK_AU,
            N_PARTICLES_APPENDIX,
        );
        let ours = out.unbound_fraction();
        let v = out.median_v_inf_kms().expect("ejecta");
        println!(
            "Appendix A.2 {mass} M_sun: f_ej {ours:.3} (published {}), v_inf {v:.2} km/s, captured {:.3}, collided {:.3}",
            PUBLISHED_APPENDIX_EXTENDED_FEJ[k],
            out.captured_fraction(),
            out.collided_fraction()
        );
        assert!(
            (ours - A2_FEJ[k]).abs() < 0.01,
            "{mass} M_⊙: f_ej {ours:.3}"
        );
        assert!((v - A2_VINF_KMS[k]).abs() < 0.2, "{mass} M_⊙: v∞ {v:.2}");
        let ratio = ours / PUBLISHED_APPENDIX_EXTENDED_FEJ[k];
        assert!(
            (1.0..1.2).contains(&ratio),
            "{mass} M_⊙: f_ej ratio {ratio:.3}"
        );
        assert!(
            (0.9 * lo..1.1 * hi).contains(&v),
            "{mass} M_⊙: v∞ {v:.2} km/s"
        );
        assert_planets_kept(&out, &planets, 0.15);
    }
}

// ------------------------------------- Sect. 2.2, 3.1.2, 3.2.2: the cluster runs

/// Measured by `extended_n_stand_in_ensemble` (12 systems of 8 particles;
/// 71 of the 96 are ejected and 25 stay bound).
const EXTENDED_N_OURS: ExtendedNStatistics = ExtendedNStatistics {
    ejected: 0.7396,
    inner_oort_cloud: 0.0,
    inner_oort_cloud_au: PUBLISHED_EXTENDED_N.inner_oort_cloud_au,
    e_above_0p8: 0.0,
    outer_oort_cloud: 0.0,
};
/// Planets lost, of 48.
const EXTENDED_N_PLANETS_LOST: usize = 12;
const EXTENDED_N_HALTED: usize = 0;
/// Number of Extended N systems with no passage inside 300 au and their
/// ejected fraction (2 of 24 particles).
const EXTENDED_N_QUIET: (usize, f64) = (3, 0.0833);
/// Measured by `compact_n_stand_in_ensemble` (6 systems of 16 particles; 67
/// of the 96 are ejected and 29 stay bound).
const COMPACT_N_OURS: CompactNStatistics = CompactNStatistics {
    ejected: 0.6979,
    kuiper_belt: 0.0,
    scattered_disk: 0.0,
    sednoids: 0.0,
    oort_cloud: 0.0,
    e_0p1_to_0p7: 0.1354,
};
/// Planets lost, of 24.
const COMPACT_N_PLANETS_LOST: usize = 15;
/// Systems halted because a planet ended up inside about 2 au.
const COMPACT_N_HALTED: usize = 1;
/// Particles `hybrid_step` dropped in a close encounter with a planet that
/// its Bulirsch–Stoer integration could not resolve.
const COMPACT_N_UNRESOLVED: usize = 0;
/// Measured by `extended_n_described_systems`: mean and largest ejected
/// fraction over the orientations, for systems 100, 86, 157.
const DESCRIBED_OURS: [(f64, f64); 3] = [(0.069, 0.312), (0.179, 0.312), (0.293, 0.438)];

#[test]
fn imf_statements_of_sect_2_2() {
    // "an average stellar mass of only ⟨M⟩ ≃ 0.5–0.6 M_⊙": 0.509, reproduced.
    let mean = imf_mean_mass();
    let (lo, hi) = PUBLISHED_IMF_MEAN_MASS_MSUN;
    assert!((lo..hi).contains(&mean), "mean mass {mean:.3}");
    // "fewer than ∼2% of stars exceed 2 M_⊙ and only ∼0.1% exceed 8 M_⊙":
    // a Kroupa (2001) IMF between 0.08 and 20 M_⊙ gives 3.76% and 0.454%
    // (ratios 1.9 and 4.5). NOT reproduced; these are integrals of the
    // stated IMF, so the paper's cluster must differ from its description
    // (for instance after stellar evolution has removed the massive stars).
    let above_2 = imf_fraction_above(2.0);
    let above_8 = imf_fraction_above(8.0);
    assert!((above_2 - 0.0376).abs() < 2e-4, "{above_2}");
    assert!((above_8 - 0.00454).abs() < 2e-5, "{above_8}");
    assert!(above_2 / PUBLISHED_IMF_FRACTION_ABOVE_2 > 1.5);
    assert!(above_8 / PUBLISHED_IMF_FRACTION_ABOVE_8 > 3.0);
}

#[test]
fn stand_in_histories_are_closer_than_the_papers() {
    // The paper describes five of its 200 systems. The "most strongly
    // perturbed" two had closest passages at 488 au and 336 au, the
    // moderate one at ∼300 au, and the quiet one saw nothing inside
    // 1000 au (Sect. 3.1.2). In the stand-in (the stated Plummer cluster,
    // held at its initial density for 100 Myr) the median system has a
    // passage inside ∼220 au and more than half have one inside 300 au. The
    // stand-in is therefore a much harsher environment than the paper's
    // N-body cluster, and the population statistics below inherit that.
    let mut rng = StdRng::seed_from_u64(SEED);
    let n = 2000;
    let mut closest: Vec<f64> = (0..n)
        .map(|_| {
            let (_, passages) = sample_history(&mut rng, DURATION_MYR);
            passages
                .iter()
                .map(|p| p.q_au)
                .fold(f64::INFINITY, f64::min)
        })
        .collect();
    closest.sort_by(f64::total_cmp);
    let median = closest[n / 2];
    let inside_300 = closest.iter().filter(|q| **q < 300.0).count() as f64 / n as f64;
    let none_inside_1000 = closest.iter().filter(|q| **q > 1000.0).count() as f64 / n as f64;
    println!("stand-in: median closest passage {median:.0} au, {inside_300:.3} of systems have one inside 300 au, {none_inside_1000:.3} none inside 1000 au");
    assert!((150.0..300.0).contains(&median), "median {median:.0} au");
    assert!((0.5..0.65).contains(&inside_300), "{inside_300:.3}");
    assert!(
        (0.17..0.29).contains(&none_inside_1000),
        "{none_inside_1000:.3}"
    );
}

/// Two systems of each model for 1 Myr: the machinery of the cluster runs.
#[test]
fn cluster_run_reduced() {
    let settings = Settings {
        duration_myr: 1.0,
        ..Settings::paper()
    };
    for model in [Model::Extended, Model::Compact] {
        let ens = run_ensemble(model, 2, 6, SEED, &settings);
        assert_eq!(ens.n_particles(), 12);
        assert_eq!(ens.unresolved(), 0, "{model:?}");
        assert_eq!(ens.planets_lost(), 0, "{model:?}");
        let accounted =
            ens.ejected_fraction() + ens.collided_fraction() + ens.bound_fraction(|_| true);
        assert!((accounted - 1.0).abs() < 1e-12);
        if model == Model::Compact {
            // No passage inside 1000 au in either history: the compact disk
            // is untouched after 1 Myr.
            assert!(ens.systems.iter().all(|s| s.closest_passage_au() > 1000.0));
            let (a_in, a_out) = COMPACT_DISK_AU;
            let in_disk = ens.bound_fraction(|e| e.a > 0.95 * a_in && e.a < 1.05 * a_out);
            assert_eq!(in_disk, 1.0);
        }
    }
}

fn print_ensemble(label: &str, ens: &Ensemble) {
    for (i, s) in ens.systems.iter().enumerate() {
        println!(
            "{label} system {i:>2}: r = {:.2} pc, {} passages, closest {:.0} au, ejected {:.3}, planets lost {}, max planet e {:.3}, planets forced a shorter step from {:?} Myr, halted at {:?} Myr, unresolved {}",
            s.r_cluster_pc,
            s.passages.len(),
            s.closest_passage_au(),
            s.ejected_fraction(),
            s.planets_lost(),
            s.max_planet_eccentricity(),
            s.evolved.first_planet_substep_myr,
            s.evolved.halted_myr,
            s.evolved
                .fates
                .iter()
                .filter(|f| matches!(f, Fate::Unresolved))
                .count()
        );
    }
    let v = ens.ejection_speeds_kms();
    println!(
        "{label}: ejected {:.4} ± {:.4} (between systems), collided {:.4}, planets lost {}/{}, systems substepped {}, halted {}, particles dropped in unresolved encounters {}, v_inf median {:?} km/s (16–84% {:?}–{:?}, max {:?}; published: typically {PUBLISHED_CLUSTER_VINF_KMS:?})",
        ens.ejected_fraction(),
        ens.ejected_fraction_stderr(),
        ens.collided_fraction(),
        ens.planets_lost(),
        4 * ens.systems.len(),
        ens.substepped(),
        ens.halted(),
        ens.unresolved(),
        v.get(v.len() / 2),
        v.get(v.len() * 16 / 100),
        v.get(v.len() * 84 / 100),
        v.last()
    );
}

/// The systems of `ens` whose closest passage stayed outside `q_au`: the
/// range the paper's described systems span (its strongest had 336 au).
fn quiet_systems(ens: &Ensemble, q_au: f64) -> Ensemble {
    Ensemble {
        systems: ens
            .systems
            .iter()
            .filter(|s| s.closest_passage_au() > q_au)
            .cloned()
            .collect(),
    }
}

/// Extended N stand-in at 100 Myr: [`EXTENDED_N_SYSTEMS`] systems of
/// [`EXTENDED_N_PARTICLES`] particles (the paper: 200 systems of 200).
const EXTENDED_N_SYSTEMS: usize = 12;
const EXTENDED_N_PARTICLES: usize = 8;

/// Reduced "Extended N": 100 Myr of stand-in encounter histories applied to
/// the present-day planets and the 40–1000 au disk (22 to 28 minutes on 6
/// threads). The pinned values are those of one build on one machine; the
/// systems are chaotic, so another compiler or CPU may move them.
#[test]
#[ignore]
fn extended_n_stand_in_ensemble() {
    let ens = run_ensemble(
        Model::Extended,
        EXTENDED_N_SYSTEMS,
        EXTENDED_N_PARTICLES,
        SEED,
        &Settings::paper(),
    );
    print_ensemble("Extended N", &ens);
    let p = PUBLISHED_EXTENDED_N;
    let (lo, hi) = p.inner_oort_cloud_au;
    let ejected = ens.ejected_fraction();
    let ioc = ens.bound_fraction(|e| e.a > lo && e.a < hi);
    let e_high = ens.bound_fraction(|e| e.e > 0.8);
    let ooc = ens.bound_fraction(|e| e.a > hi);
    println!(
        "Extended N: ejected {ejected:.4} (published {}), inner OC {ioc:.4} ({}), e > 0.8 {e_high:.4} ({}), outer OC {ooc:.4} ({})",
        p.ejected, p.inner_oort_cloud, p.e_above_0p8, p.outer_oort_cloud
    );
    assert_eq!(ens.unresolved(), 0);
    assert!(
        (ejected - EXTENDED_N_OURS.ejected).abs() < 0.01,
        "{ejected}"
    );
    assert!(
        (ioc - EXTENDED_N_OURS.inner_oort_cloud).abs() < 0.01,
        "{ioc}"
    );
    assert!(
        (e_high - EXTENDED_N_OURS.e_above_0p8).abs() < 0.01,
        "{e_high}"
    );
    assert!(
        (ooc - EXTENDED_N_OURS.outer_oort_cloud).abs() < 0.01,
        "{ooc}"
    );
    assert_eq!(ens.planets_lost(), EXTENDED_N_PLANETS_LOST);
    assert_eq!(ens.halted(), EXTENDED_N_HALTED);
    // NOT reproduced, and not expected to be: the stand-in is the stated
    // cluster frozen at its initial density, and it is far harsher than the
    // paper's evolving one.
    //   ejected            74% ± 12%  vs 36%
    //   inner Oort cloud   0 of 96    vs 7.5%
    //   e > 0.8            0 of 96    vs 18%
    //   outer Oort cloud   0 of 96    vs 0.02%
    //   planets lost       12 of 48   vs none ("the planets remain in
    //                                 stable orbits", Sect. 3.3)
    // Nine of the twelve systems have a passage inside 150 au and six of
    // those lose planets; the five systems nearest the core each see 1500
    // to 2700 passages inside 10^4 au and keep at most one particle. Of the 25
    // survivors, 22 are in the three systems that were left alone, which
    // is why no bound particle has been lifted to the Oort cloud or to
    // e > 0.8.
    assert!(ejected - p.ejected > 3.0 * ens.ejected_fraction_stderr());
    // The systems whose histories look like the paper's (no passage inside
    // 300 au; its strongest described system had 336 au): 3 of 12, with 2
    // of their 24 particles ejected and all planets in place.
    let quiet = quiet_systems(&ens, 300.0);
    println!(
        "Extended N, {} systems with no passage inside 300 au: ejected {:.4}, inner OC {:.4}, e > 0.8 {:.4}, planets lost {}",
        quiet.systems.len(),
        quiet.ejected_fraction(),
        quiet.bound_fraction(|e| e.a > lo && e.a < hi),
        quiet.bound_fraction(|e| e.e > 0.8),
        quiet.planets_lost()
    );
    assert_eq!(quiet.systems.len(), EXTENDED_N_QUIET.0);
    assert!((quiet.ejected_fraction() - EXTENDED_N_QUIET.1).abs() < 0.01);
    assert_eq!(quiet.planets_lost(), 0);
}

/// Compact N stand-in at 100 Myr: [`COMPACT_N_SYSTEMS`] systems of
/// [`COMPACT_N_PARTICLES`] particles.
const COMPACT_N_SYSTEMS: usize = 6;
const COMPACT_N_PARTICLES: usize = 16;

/// Reduced "Compact N": 100 Myr of stand-in encounter histories applied to
/// the Nice-model planets and the 16–35 au disk (30 minutes on 6 threads;
/// the same caveat on the pinned values as for Extended N).
#[test]
#[ignore]
fn compact_n_stand_in_ensemble() {
    let ens = run_ensemble(
        Model::Compact,
        COMPACT_N_SYSTEMS,
        COMPACT_N_PARTICLES,
        SEED,
        &Settings::paper(),
    );
    print_ensemble("Compact N", &ens);
    let p = PUBLISHED_COMPACT_N;
    let [kb, sd, sed] = COMPACT_N_REGIONS_AU;
    let ejected = ens.ejected_fraction();
    let in_kb = ens.bound_fraction(|e| e.a > kb.0 && e.a < kb.1);
    let in_sd = ens.bound_fraction(|e| e.a > sd.0 && e.a < sd.1);
    let in_sed = ens.bound_fraction(|e| e.a > sed.0 && e.a < sed.1);
    let in_oc = ens.bound_fraction(|e| e.a > sed.1);
    let e_mid = ens.bound_fraction(|e| e.e > 0.1 && e.e < 0.7);
    println!(
        "Compact N: ejected {ejected:.4} (published {}), KB {in_kb:.4} ({}), SD {in_sd:.4} ({}), Sednoids {in_sed:.4} ({}), OC {in_oc:.4} ({}), 0.1 < e < 0.7 {e_mid:.4} ({})",
        p.ejected, p.kuiper_belt, p.scattered_disk, p.sednoids, p.oort_cloud, p.e_0p1_to_0p7
    );
    // NOT reproduced, and not expected to be (see the Extended N test; the
    // six histories are the first six of that ensemble).
    //   ejected          70% ± 19%  vs 7%
    //   Kuiper belt      0 of 96    vs 0.8%
    //   scattered disk   0 of 96    vs 0.45%
    //   Sednoids         0 of 96    vs 0.40%
    //   Oort cloud       0 of 96    vs none
    //   0.1 < e < 0.7    13.5%      vs 12.5%
    //   planets lost     15 of 24   vs none
    // Four of the six systems have a passage inside 40 au; each of those
    // loses three or four planets and its whole disk, and one is halted at
    // 79 Myr with a planet inside 2 au. The other two (closest passages 67
    // and 137 au) keep their planets and lose 2 and 1 of 16 particles. The
    // agreement of the 0.1 < e < 0.7 fraction is a coincidence of 13
    // particles.
    assert_eq!(ens.unresolved(), COMPACT_N_UNRESOLVED);
    assert!(ejected - p.ejected > 3.0 * ens.ejected_fraction_stderr());
    assert!((ejected - COMPACT_N_OURS.ejected).abs() < 0.01, "{ejected}");
    assert!(
        (e_mid - COMPACT_N_OURS.e_0p1_to_0p7).abs() < 0.01,
        "{e_mid}"
    );
    assert!((in_kb - COMPACT_N_OURS.kuiper_belt).abs() < 0.01, "{in_kb}");
    assert!(
        (in_sd - COMPACT_N_OURS.scattered_disk).abs() < 0.01,
        "{in_sd}"
    );
    assert!((in_sed - COMPACT_N_OURS.sednoids).abs() < 0.01, "{in_sed}");
    assert!((in_oc - COMPACT_N_OURS.oort_cloud).abs() < 0.01, "{in_oc}");
    assert_eq!(ens.planets_lost(), COMPACT_N_PLANETS_LOST);
    assert_eq!(ens.halted(), COMPACT_N_HALTED);
}

/// One of the Extended N systems the paper describes (Sect. 3.1.2).
struct Described {
    label: &'static str,
    /// `(mass [M_⊙], pericentre [au])` of the stated passages; mass 0 marks
    /// an unused slot.
    stated: [(f64, f64); 2],
    /// Published ejected fraction.
    published: f64,
}

const DESCRIBED_SYSTEMS: [Described; 3] = [
    // "a very close encounter (∼ 300 au) with a low-mass star (∼ 0.2 M_⊙)".
    Described {
        label: "100",
        stated: [(0.2, 300.0), (0.0, 0.0)],
        published: 0.17,
    },
    // "a red dwarf star (0.5 M_⊙) at a distance of 488 au, followed later by
    // an encounter with a brown dwarf (0.08 M_⊙) at 899 au".
    Described {
        label: "86",
        stated: [(0.5, 488.0), (0.08, 899.0)],
        published: 0.134,
    },
    // "impact parameters of 336 au and 507 au ... masses of 0.5 M_⊙ and
    // 0.1 M_⊙".
    Described {
        label: "157",
        stated: [(0.5, 336.0), (0.1, 507.0)],
        published: 0.575,
    },
];
const DESCRIBED_REALISATIONS: usize = 12;
const DESCRIBED_PARTICLES: usize = 48;

/// The passages the paper states for systems 100, 86 and 157, applied to the
/// Extended system with orientations we have to draw (2 minutes on 6
/// threads).
#[test]
#[ignore]
fn extended_n_described_systems() {
    // The paper gives each close passage's mass and distance but not its
    // speed or orientation, and each system also felt more distant stars.
    // We apply the stated passages at v∞ = 1 km/s with isotropic
    // orientations, twelve draws each, 0.2 Myr apart.
    let settings = Settings {
        duration_myr: 0.5,
        ..Settings::paper()
    };
    let myr = 1.0e6 * YEAR_DAYS;
    let mut measured = Vec::new();
    for (j, system) in DESCRIBED_SYSTEMS.iter().enumerate() {
        let Described {
            label,
            stated,
            published,
        } = system;
        let runs: Vec<SystemOutcome> = worker_pool().install(|| {
            (0..DESCRIBED_REALISATIONS)
                .into_par_iter()
                .map(|r| {
                    let seed = SEED + 100 * j as u64 + r as u64;
                    let mut rng = StdRng::seed_from_u64(seed);
                    let passages: Vec<Passage> = stated
                        .iter()
                        .enumerate()
                        .filter(|(_, (mass, _))| *mass > 0.0)
                        .map(|(k, &(mass, q))| {
                            let t_peri = (0.1 + 0.2 * k as f64) * myr;
                            Passage::isotropic(&mut rng, mass, q, V_INF_KMS, t_peri)
                        })
                        .collect();
                    run_passages(
                        Model::Extended,
                        DESCRIBED_PARTICLES,
                        seed,
                        passages,
                        &settings,
                    )
                })
                .collect()
        });
        let mut per: Vec<f64> = runs.iter().map(SystemOutcome::ejected_fraction).collect();
        per.sort_by(f64::total_cmp);
        let ens = Ensemble { systems: runs };
        let mean = ens.ejected_fraction();
        let coplanar = ens
            .systems
            .iter()
            .filter(|s| s.passages[0].inc_deg < 45.0)
            .map(SystemOutcome::ejected_fraction)
            .fold(0.0, f64::max);
        let largest = per[per.len() - 1];
        println!(
            "system {label}: ejected mean {mean:.3}, range {:.3}–{largest:.3} over {DESCRIBED_REALISATIONS} orientations, largest among prograde first passages within 45° of the disk {coplanar:.3}; published {published}; planets lost {}; removed at the Sun {:.3}",
            per[0],
            ens.planets_lost(),
            ens.collided_fraction()
        );
        measured.push((mean, largest, ens.planets_lost()));
    }
    for (j, (mean, largest, planets_lost)) in measured.into_iter().enumerate() {
        let label = DESCRIBED_SYSTEMS[j].label;
        let (mean_ref, max_ref) = DESCRIBED_OURS[j];
        assert!(
            (mean - mean_ref).abs() < 0.01,
            "system {label}: mean {mean:.3}"
        );
        assert!(
            (largest - max_ref).abs() < 0.01,
            "system {label}: max {largest:.3}"
        );
        assert_eq!(planets_lost, 0, "system {label}");
    }
    // Ejected fraction, published against ours (mean and largest of twelve
    // orientations):
    //   system 100  17%    ours  6.9%, up to 31%
    //   system 86   13.4%  ours 17.9%, up to 31%
    //   system 157  57.5%  ours 29.3%, up to 44%
    // The first two published values are inside the spread that the
    // unknown orientation alone produces. The third is not: no orientation
    // of the two stated passages at 1 km/s strips 57.5% of the 40–1000 au
    // disk here, so that system's history held more than the two passages
    // the paper lists (or slower ones).
    for (system, (_, max_ref)) in DESCRIBED_SYSTEMS.iter().zip(DESCRIBED_OURS) {
        assert_eq!(
            system.published < max_ref,
            system.label != "157",
            "system {}",
            system.label
        );
    }
}
