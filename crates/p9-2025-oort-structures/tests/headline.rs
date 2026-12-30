//! Headline numbers of Torres (2025), arXiv:2510.23653.
//!
//! Tolerances. Analytic numbers (Eqs. 6–7) are checked to the rounding of the
//! printed value. Ejected and inner-Oort-cloud fractions are binomial counts
//! over the paper's 1000 (or 2000) particles and ours, so "reproduced" means
//! the difference is within 3σ of two independent samples,
//! `3 √(2 p (1−p) / N)` with `p` the published value. Numbers that miss are
//! asserted at the value our model gives (3σ of our own sample) and the ratio
//! ours/published is recorded next to the assertion.

use p9_2025_oort_structures::flyby::{Disk, Encounter, Outcome, V_INF_KMS};
use p9_2025_oort_structures::size_distribution::SizeDistribution;
use p9_2025_oort_structures::{
    APPENDIX_COMPACT_Q_AU, APPENDIX_EXTENDED_Q_AU, APPENDIX_MASSES_MSUN, COMPACT_1_Q_AU,
    COMPACT_DISK_AU, EXTENDED_1_DISK_AU, EXTENDED_1_Q_AU, EXTENDED_DISK_AU, INCLINATIONS_DEG,
    ISO_DISK_MASS_EARTH, N_PARTICLES_APPENDIX, N_PARTICLES_SINGLE, PUBLISHED_APPENDIX_COMPACT_FEJ,
    PUBLISHED_APPENDIX_COMPACT_VINF_KMS, PUBLISHED_APPENDIX_EXTENDED_FEJ,
    PUBLISHED_APPENDIX_EXTENDED_VINF_KMS, PUBLISHED_COMPACT_1_FEJ, PUBLISHED_COMPACT_1_VINF_KMS,
    PUBLISHED_EXTENDED_1_FEJ, PUBLISHED_EXTENDED_1_IOC, PUBLISHED_ISO_YIELDS,
    PUBLISHED_N_PER_EARTH_MASS,
};

const SEED: u64 = 2025;

fn flyby(mass: f64, q: f64, inc: f64, disk: (f64, f64), n: usize) -> Outcome {
    Encounter {
        mass_msun: mass,
        q_au: q,
        v_inf_kms: V_INF_KMS,
        inc_deg: inc,
    }
    .run(&Disk {
        a_in: disk.0,
        a_out: disk.1,
        n,
        seed: SEED,
    })
}

/// 3σ of the difference of two binomial fractions with true value `p`, each
/// over `n` trials (floored at one count so `p = 0` is not a zero band).
fn three_sigma(p: f64, n: usize) -> f64 {
    let p = p.max(1.0 / n as f64);
    3.0 * (2.0 * p * (1.0 - p) / n as f64).sqrt()
}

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

#[test]
fn extended_1_unbound_fraction_vs_inclination() {
    // Paper scale (1000 particles per inclination, ~1 s each).
    // Ours (seed 2025): 21.1%, 18.6%, 9.0%, 0.0% vs 20.2%, 18.4%, 9.4%, 0%.
    for (inc, published) in INCLINATIONS_DEG.iter().zip(PUBLISHED_EXTENDED_1_FEJ) {
        let out = flyby(
            1.0,
            EXTENDED_1_Q_AU,
            *inc,
            EXTENDED_1_DISK_AU,
            N_PARTICLES_SINGLE,
        );
        let ours = out.unbound_fraction();
        if published == 0.0 {
            assert_eq!(ours, 0.0, "i = {inc}°: polar flyby unbinds nothing");
        } else {
            let tol = three_sigma(published, N_PARTICLES_SINGLE);
            assert!(
                (ours - published).abs() < tol,
                "i = {inc}°: f_ej {ours:.3} vs {published} (tol {tol:.3})"
            );
        }
    }
}

#[test]
fn extended_1_inner_oort_cloud_fraction() {
    // Ours: 5.6% (0°), 5.5% (30°), 10.5% (90°) vs 6.4%, 5.2%, 12%.
    for (inc, published) in PUBLISHED_EXTENDED_1_IOC {
        let out = flyby(
            1.0,
            EXTENDED_1_Q_AU,
            inc,
            EXTENDED_1_DISK_AU,
            N_PARTICLES_SINGLE,
        );
        let ours = out.bound_fraction_in(200.0, 10_000.0);
        let tol = three_sigma(published, N_PARTICLES_SINGLE);
        assert!(
            (ours - published).abs() < tol,
            "i = {inc}°: inner OC {ours:.3} vs {published} (tol {tol:.3})"
        );
    }
}

#[test]
fn appendix_a2_extended_disk_massive_perturbers() {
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

/// Compact 1 at `i = 0°`, reduced to 250 particles (~6 s).
#[test]
fn compact_1_coplanar_ejection_reduced() {
    // NOT reproduced: ours ~9.6% vs 2.4% (ratio 4.0; 9.5% at the paper's
    // 1000 particles). Median v∞ 3.75 km/s vs ≃ 2.5 km/s (ratio 1.5).
    // Asserted at our 1000-particle value, 9.5%, within 3σ of one
    // 250-particle sample (3 √(p(1−p)/250) = 0.056).
    let n = 250;
    let out = flyby(1.0, COMPACT_1_Q_AU, 0.0, COMPACT_DISK_AU, n);
    let ours = out.unbound_fraction();
    assert!((ours - 0.095).abs() < 0.056, "f_ej {ours:.3}");
    assert!(ours / PUBLISHED_COMPACT_1_FEJ[0] > 2.5, "now within reach?");
    let v = out.median_v_inf_kms().expect("ejecta");
    assert!(
        (1.3..1.7).contains(&(v / PUBLISHED_COMPACT_1_VINF_KMS)),
        "v∞ {v:.2} km/s"
    );
}

/// Compact 1 at all four inclinations, 1000 particles (~80 s on 20 cores).
#[test]
#[ignore]
fn compact_1_ejection_vs_inclination_full() {
    // Ours 9.5%, 5.6%, 0%, 0% vs 2.4%, 0.5%, 0%, 0%: the 60° and 90° zeros
    // reproduce; 0° and 30° do not (ratios 4.0 and 11).
    let ours_ref = [0.095, 0.056, 0.0, 0.0];
    for ((inc, published), reference) in INCLINATIONS_DEG
        .iter()
        .zip(PUBLISHED_COMPACT_1_FEJ)
        .zip(ours_ref)
    {
        let out = flyby(
            1.0,
            COMPACT_1_Q_AU,
            *inc,
            COMPACT_DISK_AU,
            N_PARTICLES_SINGLE,
        );
        let ours = out.unbound_fraction();
        if published == 0.0 {
            assert_eq!(ours, 0.0, "i = {inc}°");
        } else {
            assert!(
                (ours - reference).abs() < 0.01,
                "i = {inc}°: f_ej {ours:.3} (published {published})"
            );
        }
    }
}

/// Appendix A.1 heaviest perturber, reduced to 250 particles (~8 s).
#[test]
fn appendix_a1_b9_star_reduced() {
    // f_ej: ours ~49% vs 40.9%, ratio 1.19 (NOT within 3σ at 2000
    // particles; at 250 particles 3σ = 0.13 so it would pass trivially,
    // hence the ratio band). v∞ ours 9.5 km/s vs 9.3 (reproduced; the
    // published value is a characteristic speed, 15% tolerance).
    let n = 250;
    let out = flyby(9.0, APPENDIX_COMPACT_Q_AU, 0.0, COMPACT_DISK_AU, n);
    let ratio = out.unbound_fraction() / PUBLISHED_APPENDIX_COMPACT_FEJ[2];
    assert!((1.05..1.35).contains(&ratio), "f_ej ratio {ratio:.3}");
    let v = out.median_v_inf_kms().expect("ejecta");
    let v_ratio = v / PUBLISHED_APPENDIX_COMPACT_VINF_KMS[2];
    assert!((v_ratio - 1.0).abs() < 0.15, "v∞ {v:.2} km/s");
}

/// Appendix A.1, all three masses at 2000 particles (~150 s on 20 cores).
#[test]
#[ignore]
fn appendix_a1_compact_disk_massive_perturbers_full() {
    // f_ej ours 8.1%, 31.3%, 49.1% vs 2.5%, 20.1%, 40.9%: NOT reproduced
    // (ratios 3.2, 1.56, 1.20). v∞ ours 5.6, 7.7, 10.0 km/s vs 5, 7, 9.3:
    // reproduced within 15% (ratios 1.13, 1.10, 1.07).
    let ours_ref = [0.081, 0.313, 0.491];
    for (k, mass) in APPENDIX_MASSES_MSUN.iter().enumerate() {
        let out = flyby(
            *mass,
            APPENDIX_COMPACT_Q_AU,
            0.0,
            COMPACT_DISK_AU,
            N_PARTICLES_APPENDIX,
        );
        let ours = out.unbound_fraction();
        assert!(
            (ours - ours_ref[k]).abs() < 0.01,
            "{mass} M_⊙: f_ej {ours:.3} (published {})",
            PUBLISHED_APPENDIX_COMPACT_FEJ[k]
        );
        let v = out.median_v_inf_kms().expect("ejecta");
        let v_ratio = v / PUBLISHED_APPENDIX_COMPACT_VINF_KMS[k];
        assert!((v_ratio - 1.0).abs() < 0.15, "{mass} M_⊙: v∞ {v:.2} km/s");
    }
}
