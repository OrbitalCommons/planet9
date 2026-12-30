//! Headline checks for Emel'yanenko (2022), arXiv:2205.12297.
//!
//! Model outputs: Kuiper thresholds (asymptotic series), finite-n tail of the
//! observed λ (Monte Carlo), perihelion lift and rise time of the secular
//! resonance (Gauss-ring secular integration). Bookkeeping: the massive
//! planetesimal mass range.

use p9_2022_selfgrav_disk::kuiper::{critical_lambda, finite_n_tail};
use p9_2022_selfgrav_disk::published::{
    KUIPER_THRESHOLDS, LAMBDA_OMEGA_OBS, LAMBDA_VARPI_OBS, MASSIVE_PLANETESIMAL_RANGE_EARTH,
    MD_FIDUCIAL_EARTH, N_OBSERVED, Q_AFTER_AU, Q_BEFORE_AU,
};
use p9_2022_selfgrav_disk::resonance::{
    mass_for_lift, scan_phases, PhaseScan, ResonanceConfig, SOFTENING_FRAC,
};
use p9_2022_selfgrav_disk::setup::{massive_planetesimal_mass, massive_planetesimal_range};

/// Fiducial massive planetesimal orbit (au). The paper gives no elements for
/// the Fig. D.2 perturbers beyond a* > 150 au.
const A_P: f64 = 250.0;
const Q_P: f64 = 50.0;
const N_PHASES: usize = 16;

fn fiducial() -> ResonanceConfig {
    ResonanceConfig::co_precessing(
        massive_planetesimal_mass(MD_FIDUCIAL_EARTH),
        A_P,
        Q_P,
        Q_BEFORE_AU,
        0.0,
    )
}

fn fiducial_scan() -> PhaseScan {
    scan_phases(&fiducial(), N_PHASES)
}

/// §3.3: λ = 2.00, 1.74, 1.62 at p = 0.99, 0.95, 0.9. Tolerance 0.01: the
/// paper prints two decimals and its 1.74 is the truncation of 1.747.
#[test]
fn kuiper_rejection_thresholds() {
    for (p, published) in KUIPER_THRESHOLDS {
        let ours = critical_lambda(p);
        assert!(
            (ours - published).abs() <= 0.01,
            "p = {p}: ours {ours:.4}, published {published}"
        );
    }
}

/// §3.3: the observed λ_ϖ = 1.83 and λ_ω = 1.76 (n = 18) both exceed the
/// asymptotic p = 0.95 line. The finite-n Monte Carlo tail (seeded, 1e5
/// draws, binomial error ≈ 0.0005) agrees that both reject uniformity at the
/// 95% level; ours ≈ 0.016 and ≈ 0.026.
#[test]
fn observed_lambdas_reject_uniformity_at_n18() {
    for lambda in [LAMBDA_VARPI_OBS, LAMBDA_OMEGA_OBS] {
        let tail = finite_n_tail(lambda, N_OBSERVED, 100_000, 2022);
        assert!(tail < 0.05, "λ = {lambda}: P = {tail:.4}");
        assert!(tail > 0.005, "λ = {lambda}: P = {tail:.4}");
    }
}

/// §4: massive planetesimals of 0.03–0.24 M_E. Bookkeeping: M_d/170 for
/// M_d = 5…40 M_E; tolerance 0.005 is the two-decimal rounding.
#[test]
fn massive_planetesimal_mass_range() {
    let (lo, hi) = massive_planetesimal_range();
    assert!(
        (lo - MASSIVE_PLANETESIMAL_RANGE_EARTH.0).abs() <= 0.005,
        "lo {lo}"
    );
    assert!(
        (hi - MASSIVE_PLANETESIMAL_RANGE_EARTH.1).abs() <= 0.005,
        "hi {hi}"
    );
}

/// Appendix D, Fig. D.2: q* raised from 35 au to 116 au by a secular
/// resonance. NOT reproduced by one massive planetesimal: ours ≈ 54.5 au,
/// ratio ≈ 0.47. The band [0.40, 0.55] pins the model; the gap is the
/// resonance width ∝ √m of a single 0.24 M_E perturber (see the mass test).
#[test]
fn resonant_perihelion_lift_single_planetesimal() {
    let scan = fiducial_scan();
    let ratio = scan.q_max / Q_AFTER_AU;
    assert!(
        scan.q_max - Q_BEFORE_AU > 10.0,
        "lift {:.1} au",
        scan.q_max - Q_BEFORE_AU
    );
    assert!(
        (0.40..=0.55).contains(&ratio),
        "q_max {:.1} au, ratio {ratio:.3}",
        scan.q_max
    );
}

/// §4: the secular change "appears after several hundred million years".
/// Ours: 90% of the lift is reached at ≈ 700 Myr; accepted band 100–1000 Myr.
#[test]
fn resonant_lift_takes_several_hundred_myr() {
    let t = fiducial_scan().t_rise_myr;
    assert!((100.0..=1000.0).contains(&t), "t_rise {t} Myr");
}

/// Appendix D says the lift comes from apsidal locking ("the rates of
/// changes of π for these objects are almost the same"). Across the massless
/// body's semi-major axis, the lift is large where Δϖ librates and small
/// where it circulates. Ours (16 phases, 4 Gyr):
/// a = 0.6 a_res ≈ 224 au: librates, q_max ≈ 111 au (ratio 0.96 to 116 au);
/// a = a_res ≈ 373 au: librates, q_max ≈ 54.5 au;
/// a = 1.5 a_res ≈ 559 au: circulates, q_max ≈ 41 au.
/// The 224 au case is the single-planetesimal best case; it involves
/// near-coincident crossing orbits and moves by 6 au between softenings
/// 0.025 and 0.1 a_p, so it is not taken as the headline.
#[test]
fn lift_needs_apsidal_locking() {
    let res = fiducial();
    let at = |f: f64| {
        scan_phases(
            &ResonanceConfig {
                a: f * res.a,
                ..res
            },
            N_PHASES,
        )
    };
    let (inner, mid, outer) = (at(0.6), at(1.0), at(1.5));
    assert!(inner.librates && mid.librates && !outer.librates);
    assert!(inner.q_max > mid.q_max && mid.q_max > outer.q_max);
    assert!(
        (0.85..=1.0).contains(&(inner.q_max / Q_AFTER_AU)),
        "inner q_max {:.1}",
        inner.q_max
    );
    assert!(outer.q_max - Q_BEFORE_AU < 10.0, "outer {:.1}", outer.q_max);
}

/// The softening stands in for mutual inclination; doubling it moves the
/// lift by less than 3 au.
#[test]
fn lift_insensitive_to_softening() {
    let base = fiducial_scan().q_max;
    let soft = ResonanceConfig {
        softening_frac: 2.0 * SOFTENING_FRAC,
        ..fiducial()
    };
    let doubled = scan_phases(&soft, N_PHASES).q_max;
    assert!((base - doubled).abs() < 3.0, "{base:.2} vs {doubled:.2}");
}

/// Reduced default: a 1 M_E co-precessing perturber (four massive
/// planetesimals) lifts q to ≈ 99 au, well past the single-planetesimal
/// 54.5 au: the lift grows with the perturber mass. Band [85, 115] au.
#[test]
fn lift_grows_with_perturber_mass() {
    let scan = scan_phases(
        &ResonanceConfig::co_precessing(1.0, A_P, Q_P, Q_BEFORE_AU, 0.0),
        N_PHASES,
    );
    assert!(
        (85.0..=115.0).contains(&scan.q_max),
        "q_max {:.1}",
        scan.q_max
    );
}

/// Model output with no published counterpart: the co-precessing mass that
/// lifts q from 35 to 116 au is ≈ 1.3 M_E, i.e. about 6 of the M_d = 40 M_E
/// run's massive planetesimals acting coherently. Band [1.0, 1.7] M_E.
/// About 45 s in release.
#[test]
#[ignore]
fn mass_needed_for_published_lift() {
    let m = mass_for_lift(A_P, Q_P, Q_BEFORE_AU, Q_AFTER_AU, N_PHASES, (0.1, 20.0));
    assert!((1.0..=1.7).contains(&m), "m = {m:.3} M_E");
    assert!(m > massive_planetesimal_mass(MD_FIDUCIAL_EARTH));
}
