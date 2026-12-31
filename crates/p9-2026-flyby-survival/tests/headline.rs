//! Headline numbers of Dahlen, Edelman & Martin (2026), arXiv:2611.41595.
//!
//! Every simulated number comes from our flyby ensemble (see the crate
//! docs): Planet 9 a tracer through the exact Sun–star hyperbola, the known
//! planets integrated with their mutual gravity whenever Planet 9 is
//! ejected. The headline population is [`Population::PAPER`] (Rayleigh
//! σ = 21 km/s and Salpeter as stated, upper mass limit 1 M☉);
//! [`Population::STATED`] (upper limit 10 M☉) is kept to document the
//! reduced model's 2.8× miss.
//!
//! Each published number is compared with OUR PAPER-SCALE value (1,050,040
//! flybys, seed 20261130, the `#[ignore]`d `paper_scale_*` tests, 27 min
//! and 57 min at 3 threads) with a 3σ tolerance that combines the binomial
//! (counting) errors of the paper's sample and ours. Where that fails, the
//! test asserts what the model gives and the doc says why. Separately, the
//! default 20,000-flyby sample (~1 min) is checked against our
//! paper-scale value within its own 3σ, so the default suite exercises the
//! same code.

use std::sync::OnceLock;

use p9_2026_flyby_survival::analytic::{
    cross_section_rate_per_yr, expected_flybys_within, geometric_flybys_within, implied_speed_kms,
    p_at_least_one,
};
use p9_2026_flyby_survival::sampling::Population;
use p9_2026_flyby_survival::simulation::{run_ensemble, EnsembleSummary};
use p9_2026_flyby_survival::{AGE_YR, ANALYTIC_A_AU, B_MAX_AU, PAPER_N_RUNS};

const SEED: u64 = 20_261_130;
const N_DEFAULT: usize = 20_000;
const N_FULL: f64 = PAPER_N_RUNS as f64;

// Published counts (Sect. 3.1, Tables 2 and 3), out of 1,050,040 flybys.
const PUB_EJECTED: f64 = 2756.0;
const PUB_CLEAN: f64 = 1848.0;
const PUB_MESSY: f64 = 908.0;
const PUB_P9: f64 = 1097.0;
const PUB_SOLAR: f64 = 596.0;
const PUB_HYBRID: f64 = 155.0;
const PUB_CROSS_NO_IMPACT: f64 = 3830.0;

// Our paper-scale counts, `Population::PAPER` (`paper_scale_ensemble`).
const OURS_EJECTED: f64 = 3325.0;
const OURS_CLEAN: f64 = 2170.0;
const OURS_MESSY: f64 = 1155.0;
const OURS_P9: f64 = 1656.0;
const OURS_SOLAR: f64 = 457.0;
const OURS_HYBRID: f64 = 57.0;
const OURS_CROSS_NO_IMPACT: f64 = 5570.0;
const OURS_MESSY_SUNWARD: f64 = 1135.0;
const OURS_MESSY_BEYOND_200: f64 = 997.0;
const OURS_CLEAN_BOTH: f64 = 699.0;
const OURS_CLEAN_RESONANCE_BROKEN: f64 = 223.0;
const OURS_LABEL_CHANGED: f64 = 190.0;
const OURS_MESSY_SUN_ONLY: f64 = 1151.0;

// Our paper-scale counts, `Population::STATED` (`paper_scale_stated_population`).
const STATED_EJECTED: f64 = 7582.0;
const STATED_CLEAN: f64 = 5538.0;

fn ensemble() -> &'static EnsembleSummary {
    static E: OnceLock<EnsembleSummary> = OnceLock::new();
    E.get_or_init(|| run_ensemble(N_DEFAULT, SEED, &Population::PAPER))
}

fn stated_ensemble() -> &'static EnsembleSummary {
    static E: OnceLock<EnsembleSummary> = OnceLock::new();
    E.get_or_init(|| run_ensemble(N_DEFAULT, SEED, &Population::STATED))
}

/// Binomial 1σ of a fraction `p` estimated from `n` trials.
fn sigma(p: f64, n: f64) -> f64 {
    (p * (1.0 - p) / n).sqrt()
}

/// 3σ tolerance on the difference of two fractions `k1/n1` and `k2/n2`.
fn tol3(k1: f64, n1: f64, k2: f64, n2: f64) -> f64 {
    3.0 * (sigma(k1 / n1, n1).powi(2) + sigma(k2 / n2, n2).powi(2)).sqrt()
}

/// Whether our paper-scale fraction `k/n` reproduces the published `kp/np`.
fn reproduces(k: f64, n: f64, kp: f64, np: f64) -> bool {
    (k / n - kp / np).abs() < tol3(k, n, kp, np)
}

/// The default-sample fraction `x` (from `n` trials) agrees with our
/// paper-scale value `full` within 3σ.
fn assert_matches_full(name: &str, x: f64, full: f64, n: usize) {
    let tol = 3.0 * sigma(full, n as f64);
    assert!(
        (x - full).abs() < tol,
        "{name}: {x:.5} vs paper-scale {full:.5} (±{tol:.5}, n = {n})"
    );
}

// ---------------------------------------------------------------- Table 1

/// Table 1: expected flybys within d = 50, 500, 1000, 5000 AU over 4.5 Gyr
/// (published 0.00423, 0.423, 1.69, 42.3). NOT reproduced: N = n⋆⟨σv⟩t
/// over the Eq. 3 Rayleigh (σ = 21 km/s, ⟨v⟩ = 26.3 km/s) is 0.52–0.57 ×
/// published at every d. The published column scales exactly as d² (no
/// focusing) and implies a single speed of 50.6 km/s; no standard reading
/// of σ = 21 km/s gives that (Maxwellian ⟨v⟩ 33.5, flux-weighted Maxwellian
/// 39.5, three Rayleigh components 49.4 km/s). The paper does not say
/// which speed it used in Eqs. 1–2. Tolerance 2% on the ratio (closed form).
#[test]
fn table1_expected_flybys() {
    for (d, published, ratio) in [
        (50.0, 0.00423, 0.571),
        (500.0, 0.423, 0.525),
        (1000.0, 1.69, 0.523),
        (5000.0, 42.3, 0.520),
    ] {
        let r = expected_flybys_within(d, &Population::PAPER) / published;
        assert!(
            (r / ratio - 1.0).abs() < 0.02,
            "d = {d} AU: ratio {r:.3}, expected {ratio}"
        );
    }
    // The implied speed, and the Rayleigh σ that has it as its mean.
    let v = implied_speed_kms(1000.0, 1.69);
    assert!((v - 50.6).abs() < 0.05, "implied v = {v}");
    assert!((Population::TABLE1_SPEED.speed_moment(1) / v - 1.0).abs() < 1e-3);
    for (d, published) in [(50.0, 0.00423), (500.0, 0.423), (5000.0, 42.3)] {
        let n = geometric_flybys_within(d, v);
        assert!((n / published - 1.0).abs() < 0.003, "d = {d}: {n}");
    }
}

/// Table 1, P(d) column: 0.42%, 34.5%, 81.6%, >99.9%. Our N gives
/// P(1000 AU) = 58.7% (ratio 0.72). The bookkeeping check — Eq. 9 on the
/// paper's own N column returns its P column to 0.1 percentage point — is
/// asserted separately so the two are not confused.
#[test]
fn table1_probability_within_1000_au() {
    let p = p_at_least_one(expected_flybys_within(1000.0, &Population::PAPER));
    assert!((p - 0.587).abs() < 0.005, "P(<1 kAU) = {p}");
    for (n, p_pub) in [(0.00423, 0.0042), (0.423, 0.345), (1.69, 0.816)] {
        assert!((p_at_least_one(n) - p_pub).abs() < 1e-3, "bookkeeping {n}");
    }
    assert!(p_at_least_one(42.3) > 0.999);
}

// --------------------------------------------------------- Eqs. 7 and 10

/// Sect. 3.2: Γ ≈ 6.12e-13 yr⁻¹ for the Eq. 7 cross section at a = 500 AU,
/// P(ejection) ≈ 0.275% (Eq. 10). NOT reproduced: σv ∝ M⋆²/v, so Γ is
/// π(2G/((√2−1)v_orb))² n⋆ ⟨M⋆²⟩⟨1/v⟩; the published value needs
/// ⟨M⋆²⟩⟨1/v⟩ = 7.97e-3 (km/s)⁻¹. Ours: 3.45e-13 (ratio 0.56) for
/// [`Population::PAPER`], 1.81e-12 (2.95) for [`Population::STATED`]. A
/// single speed of 50.6 km/s (Table 1's) with the 0.1–10 M☉ Salpeter gives
/// 5.97e-13 (0.98), which suggests the paper evaluated Eqs. 1–10 at one
/// representative speed; it does not say so. Tolerance 1% (closed form).
#[test]
fn eq10_cross_section_rate() {
    for (pop, ratio) in [(Population::PAPER, 0.564), (Population::STATED, 2.953)] {
        let gamma = cross_section_rate_per_yr(ANALYTIC_A_AU, &pop);
        assert!(
            (gamma / 6.12e-13 / ratio - 1.0).abs() < 0.01,
            "Γ = {gamma:e} for {pop:?}"
        );
    }
    let p = p_at_least_one(cross_section_rate_per_yr(ANALYTIC_A_AU, &Population::PAPER) * AGE_YR);
    assert!((p - 0.00155).abs() < 0.00002, "P = {p}");
    // Bookkeeping: Eq. 9 with the paper's own Γ returns its 0.275%.
    assert!((p_at_least_one(6.12e-13 * AGE_YR) - 0.00275).abs() < 1e-5);
}

// ------------------------------------------------- Sect. 3.1 simulation

/// Sect. 3.1: ejection rate 0.262% (2,756 of 1,050,040 flybys within
/// 1 kAU). Ours 0.317% (3,325), ratio 1.21; the 3σ counting tolerance is
/// ±7.7%, so NOT reproduced, but the 2.8× miss of the stated 0.1–10 M☉
/// population (next test) is gone. The rate rests on the unstated IMF
/// limits: with the floor at 0.08 instead of 0.1 M☉ the same model gives
/// 0.21% (60,000-flyby run, `main 60000 21 2 0.08 1`), so the published
/// rate lies between the two usual floors.
#[test]
fn ejection_rate() {
    assert!(!reproduces(OURS_EJECTED, N_FULL, PUB_EJECTED, N_FULL));
    let ratio = OURS_EJECTED / PUB_EJECTED;
    assert!((ratio - 1.206).abs() < 0.001, "ratio {ratio}");
    let s = ensemble();
    assert_matches_full(
        "ejection rate",
        s.ejection_rate(),
        OURS_EJECTED / N_FULL,
        s.n_runs,
    );
}

/// The reduced model's population (Salpeter to 10 M☉), now with N-body
/// planets: 7,582 ejections (0.722%, ratio 2.75) and 5,538 clean (0.527%,
/// ratio 3.00), as before the planets were made massive (7,648 / 5,562).
/// Stars above 1 M☉ (4% of draws) cause most of those ejections; Table 2's
/// cross-section fraction (1.39% of flybys against the published 0.47%)
/// and every bin of Fig. 3
/// are also 2.5–3× high, so this is the population, not the dynamics.
#[test]
fn stated_population_overshoots() {
    let ratio = STATED_EJECTED / PUB_EJECTED;
    assert!(ratio > 2.6 && ratio < 3.0, "ratio {ratio}");
    let ratio_clean = STATED_CLEAN / PUB_CLEAN;
    assert!(
        ratio_clean > 2.8 && ratio_clean < 3.2,
        "ratio {ratio_clean}"
    );
    let s = stated_ensemble();
    assert_matches_full(
        "stated ejection rate",
        s.ejection_rate(),
        STATED_EJECTED / N_FULL,
        s.n_runs,
    );
}

/// Sect. 3.1: clean ejection rate 0.176% (1,848). Ours 0.207% (2,170),
/// ratio 1.17, outside the ±9.5% 3σ tolerance: NOT reproduced (same cause
/// as the ejection rate).
#[test]
fn clean_ejection_rate() {
    assert!(!reproduces(OURS_CLEAN, N_FULL, PUB_CLEAN, N_FULL));
    assert!((OURS_CLEAN / PUB_CLEAN - 1.174).abs() < 0.001);
    let s = ensemble();
    assert_matches_full("clean rate", s.clean_rate(), OURS_CLEAN / N_FULL, s.n_runs);
}

/// Abstract / Sect. 3.1: messy ejections are 32.9% of all ejections (908
/// of 2,756). Ours 34.7% (1,155 of 3,325): REPRODUCED within the 3σ
/// tolerance (±3.7 points). With the planets as mutually interacting
/// bodies 190 of 3,325 labels change relative to Sun-only tracers, in both
/// directions, so the share barely moves (Sun-only: 1,151 messy).
#[test]
fn messy_share() {
    assert!(reproduces(OURS_MESSY, OURS_EJECTED, PUB_MESSY, PUB_EJECTED));
    assert!((OURS_MESSY_SUN_ONLY - OURS_MESSY).abs() < 10.0);
    assert!((OURS_LABEL_CHANGED / OURS_EJECTED - 0.057).abs() < 0.001);
    let s = ensemble();
    assert_matches_full(
        "messy share",
        s.messy_fraction(),
        OURS_MESSY / OURS_EJECTED,
        s.n_ejected(),
    );
}

/// Sect. 3.1: "There were no messy ejections in which the Pluto–Neptune
/// resonance was broken without at least one body sustaining at least a
/// 0.05 change to its eccentricity." NOT reproduced: with Neptune and
/// Pluto integrated together, 223 of our 2,170 clean ejections (10%) leave
/// the 3:2 resonant argument circulating. A kick that changes Pluto's e by
/// ~0.01 changes its a by ~0.4 AU, more than the resonance width, so
/// circulation without |Δe| ≥ 0.05 is expected. These runs are kept clean
/// (as the paper's counts effectively do) and reported separately.
#[test]
fn resonance_breaking_without_large_de() {
    let f = OURS_CLEAN_RESONANCE_BROKEN / OURS_CLEAN;
    assert!((f - 0.103).abs() < 0.001, "{f}");
    let s = ensemble();
    let x = s.n_clean_resonance_broken as f64 / s.n_clean as f64;
    assert_matches_full("resonance broken", x, f, s.n_clean);
}

/// Sect. 3.2: 98.5% of messy ejections passed closer to the Sun than to
/// Planet 9 (REPRODUCED: ours 98.3%, 3σ ±1.7 points), and 91.5% never came
/// within 200 AU of it (ours 86.3%, 3σ ±4.1 points: NOT reproduced, a
/// 3.8σ difference). Messy ejections are solar-side encounters in both.
#[test]
fn messy_ejections_are_sunward() {
    assert!(reproduces(
        OURS_MESSY_SUNWARD,
        OURS_MESSY,
        0.985 * PUB_MESSY,
        PUB_MESSY
    ));
    assert!(!reproduces(
        OURS_MESSY_BEYOND_200,
        OURS_MESSY,
        0.915 * PUB_MESSY,
        PUB_MESSY
    ));
    let s = ensemble();
    let n = s.n_messy;
    let closer = s.n_messy_closer_to_sun as f64 / n as f64;
    let beyond = s.n_messy_beyond_200 as f64 / n as f64;
    assert_matches_full(
        "messy closer to Sun",
        closer,
        OURS_MESSY_SUNWARD / OURS_MESSY,
        n,
    );
    assert_matches_full(
        "messy beyond 200 AU",
        beyond,
        OURS_MESSY_BEYOND_200 / OURS_MESSY,
        n,
    );
}

/// Sect. 3.2: 31.9% of clean ejections were both sunward and beyond 200 AU
/// of Planet 9. Ours 32.2% (699 of 2,170): REPRODUCED (3σ ±4.4 points).
/// The 0.1–10 M☉ population gives 43%.
#[test]
fn clean_ejections_sunward_and_far() {
    assert!(reproduces(
        OURS_CLEAN_BOTH,
        OURS_CLEAN,
        0.319 * PUB_CLEAN,
        PUB_CLEAN
    ));
    let s = ensemble();
    let f = s.n_clean_sunward_and_beyond_200 as f64 / s.n_clean as f64;
    assert_matches_full(
        "clean sunward & far",
        f,
        OURS_CLEAN_BOTH / OURS_CLEAN,
        s.n_clean,
    );
}

/// Table 2: 22.3% of non-messy flybys through the danger cross section
/// ended in a clean ejection (1,097 of 4,927). Ours 22.9% (1,656 of
/// 7,226): REPRODUCED (3σ ±2.3 points). But the number of flybys through
/// the cross section is NOT: 0.69% of all flybys against the published
/// 0.47% (ratio 1.47). The paper does not say which speeds Eq. 6 takes
/// (star speed at 5,000 AU or at closest approach; Planet 9's circular,
/// mean or instantaneous speed), and the class sizes move with that.
#[test]
fn table2_cross_section() {
    let ours_n = OURS_P9 + OURS_CROSS_NO_IMPACT;
    let pub_n = PUB_P9 + PUB_CROSS_NO_IMPACT;
    assert!(reproduces(OURS_P9, ours_n, PUB_P9, pub_n));
    assert!(!reproduces(ours_n, N_FULL, pub_n, N_FULL));
    assert!((ours_n / pub_n - 1.467).abs() < 0.001);
    let s = ensemble();
    assert_matches_full(
        "cross-section success",
        s.cross_section_success(),
        OURS_P9 / ours_n,
        s.n_p9 + s.n_cross_no_impact,
    );
}

/// Table 3: clean ejections split P9 59.4%, Solar 32.3%, Hybrid 8.4%.
/// NOT reproduced: ours 76.3 / 21.1 / 2.6% (ratios 1.28, 0.65, 0.31), same
/// ordering. The split hangs on the Eq. 6 cross section (Table 2 above):
/// the paper's Hybrid class sits within ~350 AU of Planet 9 (Fig. 5),
/// i.e. close passages that its cross section excluded and ours includes.
#[test]
fn table3_clean_subtypes() {
    for (k, kp) in [
        (OURS_P9, PUB_P9),
        (OURS_SOLAR, PUB_SOLAR),
        (OURS_HYBRID, PUB_HYBRID),
    ] {
        assert!(!reproduces(k, OURS_CLEAN, kp, PUB_CLEAN));
    }
    let s = ensemble();
    let (p9, solar, hybrid) = s.subtype_fractions();
    assert!(p9 > solar && solar > hybrid, "published ordering");
    let n = s.n_clean;
    assert_matches_full("P9 subtype", p9, OURS_P9 / OURS_CLEAN, n);
    assert_matches_full("Solar subtype", solar, OURS_SOLAR / OURS_CLEAN, n);
    assert_matches_full("Hybrid subtype", hybrid, OURS_HYBRID / OURS_CLEAN, n);
}

/// Eq. 4 and abstract: P(clean ejection over 4.5 Gyr) = 1.69 × 0.176% =
/// 0.297%, and 0.444% for any ejection. With the paper's N(<1 kAU) = 1.69
/// and our rates: 0.349% and 0.535% (ratios 1.17, 1.21, NOT reproduced,
/// as the rates). With our own N = 0.88 as well: 0.183% and 0.280%. The
/// conclusion — well under 1% — holds either way.
#[test]
fn eq4_lifetime_ejection_probability() {
    let clean = 1.69 * OURS_CLEAN / N_FULL;
    let any = 1.69 * OURS_EJECTED / N_FULL;
    assert!((clean - 0.00349).abs() < 1e-5, "clean {clean}");
    assert!((any - 0.00535).abs() < 1e-5, "any {any}");
    let n1000 = expected_flybys_within(B_MAX_AU, &Population::PAPER);
    assert!((n1000 * OURS_CLEAN / N_FULL - 0.00183).abs() < 1e-5);
    assert!(n1000 * OURS_EJECTED / N_FULL < 0.01 && any < 0.01);
}

// ------------------------------------------------------- paper scale

/// Paper scale, [`Population::PAPER`]: 1,050,040 flybys (27 min at 3
/// threads). The draws are seeded per run index, so the counts are
/// reproducible; they are the OURS_* constants above, to ±3 counts
/// because a separately compiled binary (`main`) flipped two borderline
/// runs (P9 ↔ Solar, and two Sun-only labels) at the last-bit level. Also prints the
/// Fig. 3 curve: the published one (read off the figure) falls from ~1.7%
/// at 100–200 AU to ~0.4% at 400–500 AU and ~0.12% at 900–1000 AU; ours
/// is 2.1, 0.34 and 0.10%.
#[test]
#[ignore]
fn paper_scale_ensemble() {
    let s = run_ensemble(PAPER_N_RUNS, SEED, &Population::PAPER);
    let curve = s.fig3_curve(20);
    println!(
        "ejected {} clean {} messy {} P9 {} Solar {} Hybrid {} cross-no-impact {} \
         messy-sunward {} messy-beyond-200 {} clean-both {} clean-resonance-broken {} \
         Sun-only-messy {} label-changed {}",
        s.n_ejected(),
        s.n_clean,
        s.n_messy,
        s.n_p9,
        s.n_solar,
        s.n_hybrid,
        s.n_cross_no_impact,
        s.n_messy_closer_to_sun,
        s.n_messy_beyond_200,
        s.n_clean_sunward_and_beyond_200,
        s.n_clean_resonance_broken,
        s.n_messy_sun_only,
        s.n_label_changed
    );
    println!("Fig. 3 (100 AU bins): {curve:?}");
    let counts = [
        (s.n_ejected(), OURS_EJECTED),
        (s.n_clean, OURS_CLEAN),
        (s.n_messy, OURS_MESSY),
        (s.n_p9, OURS_P9),
        (s.n_solar, OURS_SOLAR),
        (s.n_hybrid, OURS_HYBRID),
        (s.n_cross_no_impact, OURS_CROSS_NO_IMPACT),
        (s.n_messy_closer_to_sun, OURS_MESSY_SUNWARD),
        (s.n_messy_beyond_200, OURS_MESSY_BEYOND_200),
        (s.n_clean_sunward_and_beyond_200, OURS_CLEAN_BOTH),
        (s.n_clean_resonance_broken, OURS_CLEAN_RESONANCE_BROKEN),
        (s.n_messy_sun_only, OURS_MESSY_SUN_ONLY),
        (s.n_label_changed, OURS_LABEL_CHANGED),
    ];
    for (k, (got, want)) in counts.iter().enumerate() {
        assert!(
            (*got as f64 - want).abs() <= 3.0,
            "count {k}: {got} vs {want}"
        );
    }
    for (bin, published) in [(1, 1.7), (4, 0.4), (9, 0.12)] {
        let ours = curve[bin].1;
        assert!(
            ours / published > 0.67 && ours / published < 1.5,
            "Fig. 3 bin {bin}: {ours} vs ~{published}"
        );
    }
}

/// Paper scale, [`Population::STATED`] (57 min at 3 threads): the
/// STATED_* constants above.
#[test]
#[ignore]
fn paper_scale_stated_population() {
    let s = run_ensemble(PAPER_N_RUNS, SEED, &Population::STATED);
    println!(
        "ejected {} clean {} messy {} cross {:.4}%",
        s.n_ejected(),
        s.n_clean,
        s.n_messy,
        100.0 * s.clean_cross_fraction()
    );
    assert!((s.n_ejected() as f64 - STATED_EJECTED).abs() <= 3.0);
    assert!((s.n_clean as f64 - STATED_CLEAN).abs() <= 3.0);
}
