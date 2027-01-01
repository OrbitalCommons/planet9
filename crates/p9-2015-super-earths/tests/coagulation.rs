//! Numerical tables in these test comments are historical pre-self-interaction-fix
//! measurements. Current reruns and discrepancies are recorded in
//! `reports/numerics/super-earths-resolution.md`; a passing regression tolerance
//! is not a fresh match to a published range.
//!
//! The single-annulus coagulation code of `p9_2015_super_earths::coag` run on
//! the cases of Kenyon & Bromley (2015), arXiv:1501.05659, and compared with
//! the numbers the text and captions state.
//!
//! Nothing in the model is tuned to these numbers. Where ours differs, the
//! test asserts what the model gives (so a change in behaviour is caught) and
//! the doc comment gives the published value, the ratio and the reason.
//!
//! The default suite runs the validation problems of the paper's Appendix and
//! a reduced calculation (δ = 2 instead of 2^(1/4), the first 60 Myr). The
//! Gyr-scale runs are `#[ignore]`d; run them with
//! `cargo test -p p9-2015-super-earths --release -- --ignored --nocapture`.

use p9_2015_super_earths::coag::{Config, Sim};
use p9_2015_super_earths::{earth_mass_g, planet_mass_earth};

fn assert_rel(ours: f64, expected: f64, tol: f64, what: &str) {
    let rel = (ours / expected - 1.0).abs();
    assert!(
        rel <= tol,
        "{what}: ours {ours:.4e} vs {expected:.4e} (rel {rel:.3} > {tol})"
    );
}

/// A mono-disperse ring with stirring and damping but no mergers (Appendix
/// A.2): M0 = 15.79 M⊕ of bodies of radius `r_cm` at 112.5–137.5 AU.
fn ring_125(r_cm: f64, e0: f64) -> Sim {
    let mut cfg = Config::paper(125.0, r_cm, 9.0 / 8.0, 3.5);
    cfg.e0 = e0;
    cfg.collisions = false;
    cfg.tol = 0.1;
    Sim::new(cfg)
}

/// Appendix A.2: "particles reach an equilibrium where ... i/e = 0.55".
/// Ours 0.546, from the Ohtsuki et al. (2002) stirring rates; 2%.
#[test]
fn equilibrium_inclination_ratio() {
    let mut sim = ring_125(1.0e5, 2.38e-6);
    sim.run_until(1.0e12);
    let (_, _, _, e, i) = sim.batches()[0];
    assert_rel(i / e, 0.55, 0.02, "i/e at equilibrium");
}

/// Appendix A.2: "e_eq = 2.38 × 10⁻⁴ (R/1 km)", a 3D velocity dispersion of
/// "roughly 60% of the escape velocity".
///
/// NOT reproduced: ours is e_eq = 5.28 × 10⁻⁴ (R/1 km), ratio 2.22, the same
/// from below and from above, and exactly linear in R as published. At the
/// published e_eq our stirring rate (Ohtsuki et al. 2002) is 8 times our
/// damping rate (eqs. A3–A4 with the anisotropy integrals set to 1). The
/// paper does not print the stirring rates it uses nor the integrals
/// I_e, I_i of Hornung et al. (1985), so the factor cannot be traced further.
#[test]
fn equilibrium_eccentricity() {
    for (r_cm, from) in [(1.0e5, 0.01), (1.0e5, 100.0), (1.0e3, 0.01), (1.0e6, 100.0)] {
        let published = 2.38e-4 * r_cm / 1.0e5;
        let mut sim = ring_125(r_cm, from * published);
        sim.run_until(1.0e13);
        let e = sim.batches()[0].3;
        assert_rel(e / published, 2.22, 0.02, "e_eq / published e_eq");
    }
}

/// Fig. 22 caption: "The time to reach e⁻¹ of the equilibrium eccentricity is
/// t_stir = 1.67 (R/1 km) Myr", starting from e₀ = 10⁻² e_eq.
///
/// Ours, measured the same way against the published e_eq: 1.11 Myr for
/// R = 1 km, ratio 0.67 (our stirring is faster, consistent with our higher
/// equilibrium). The text of the Appendix quotes "∼1000 yr for 1 cm
/// particles to roughly 1 Gyr for 10 km particles", i.e. 100 (R/1 km) Myr to
/// reach equilibrium; ours takes 42 Myr to reach 95% of the published e_eq.
#[test]
fn stirring_time() {
    let e_eq = 2.38e-4;
    let mut sim = ring_125(1.0e5, 0.01 * e_eq);
    let (mut t_fold, mut t_95) = (f64::NAN, f64::NAN);
    let mut t = 1.0e4;
    while t < 1.0e9 {
        sim.run_until(t);
        let e = sim.batches()[0].3;
        if t_fold.is_nan() && e >= e_eq / std::f64::consts::E {
            t_fold = t;
        }
        if t_95.is_nan() && e >= 0.95 * e_eq {
            t_95 = t;
        }
        t *= 1.02;
    }
    println!("stirring_time: t_fold = {t_fold:.4e} yr, t_95 = {t_95:.4e} yr");
    assert_rel(t_fold, 1.11e6, 0.05, "t_stir to e_eq/e");
    assert_rel(t_fold / 1.67e6, 0.67, 0.05, "t_stir / published");
    assert_rel(t_95, 4.2e7, 0.05, "time to 95% of published e_eq");
}

/// Appendix A.2, the Levison & Morbidelli (2007) test: 10 M⊕ of 1 cm, 1 g cm⁻³
/// particles at 30–35 AU with e₀ = 0.1, i₀ = e₀/2, damping only. Published
/// e-folding times: t_e ≈ 350 yr, t_i ≈ 400 yr (Levison & Morbidelli: 320 and
/// 360 yr).
///
/// Ours: t_e = t_i = 410 yr (the same at step tolerance 0.03 and 0.01), ratio
/// 1.17 to the paper's t_e and 1.03 to its t_i. The two times are equal here
/// because the anisotropy integrals of eqs. A3–A4 are replaced by their
/// isotropic value; the paper's t_e/t_i = 0.875.
#[test]
fn levison_morbidelli_damping() {
    let mut cfg = Config::paper(32.5, 1.0, 9.0 / 8.0, 3.5);
    cfg.width_frac = 5.0 / 32.5;
    cfg.m0_earth = 10.0;
    cfg.rho = 1.0;
    cfg.e0 = 0.1;
    cfg.collisions = false;
    cfg.tol = 0.01;
    let mut sim = Sim::new(cfg);
    let (mut t_e, mut t_i) = (f64::NAN, f64::NAN);
    let mut t = 100.0;
    while t < 1000.0 {
        sim.run_until(t);
        let (_, _, _, e, i) = sim.batches()[0];
        if t_e.is_nan() && e <= 0.1 / std::f64::consts::E {
            t_e = t;
        }
        if t_i.is_nan() && i <= 0.05 / std::f64::consts::E {
            t_i = t;
        }
        t += 5.0;
    }
    println!("levison_morbidelli_damping: t_e = {t_e:.0} yr, t_i = {t_i:.0} yr");
    assert_rel(t_e, 410.0, 0.03, "t_e");
    assert_rel(t_i, 410.0, 0.03, "t_i");
    assert_rel(t_e / 350.0, 1.17, 0.03, "t_e / published");
}

/// The paper's fiducial calculation, reduced: a = 125 AU, r₀ = 1 cm, b = 9/8,
/// q = 3.5, with δ = 2 instead of 2^(1/4) and only the first 60 Myr.
fn reduced_fiducial(t_end_yr: f64) -> Sim {
    let mut cfg = Config::paper(125.0, 1.0, 9.0 / 8.0, 3.5);
    cfg.delta = 2.0;
    cfg.threads = 2;
    let mut sim = Sim::new(cfg);
    sim.run_until(t_end_yr);
    sim
}

/// Mass-weighted r.m.s. eccentricity of the bodies smaller than 100 m, in
/// units of the Hill eccentricity of the largest body (eq. 9), when r_max
/// first reaches `r_cm`.
fn e_rel_when(sim: &Sim, r_cm: f64) -> f64 {
    sim.history
        .iter()
        .find(|s| s.r_max_cm >= r_cm)
        .map(|s| s.e_small_rel)
        .expect("reached")
}

/// §4.1.1: "Ensembles of 1 cm particles take ∼10⁵ yr to reach 10 cm sizes and
/// another ∼10⁶ yr to reach 1 m sizes."
///
/// Reproduced: ours 6.6 × 10⁴ yr to 10 cm and a further 0.73 Myr to 1 m. Both
/// published numbers are orders of magnitude ("∼"), so a factor of two is the
/// tolerance.
#[test]
fn slow_growth_times() {
    let sim = reduced_fiducial(3.0e6);
    let t10 = sim.time_to_reach(10.0).expect("10 cm");
    let t100 = sim.time_to_reach(100.0).expect("1 m");
    println!("slow_growth_times: t(10 cm) = {t10:.3e} yr, t(1 m) = {t100:.3e} yr");
    assert!((0.5e5..=2.0e5).contains(&t10), "t(10 cm) = {t10:.3e} yr");
    assert!(
        (0.5e6..=2.0e6).contains(&(t100 - t10)),
        "t(1 m) - t(10 cm) = {:.3e} yr",
        t100 - t10
    );
}

/// §4.1.1–4.1.2, first runaway: "After a very brief period of runaway growth,
/// the largest objects have r_max ≈ 0.1–0.3 km and make the transition to
/// oligarchic growth"; "10 m particles in 1 Myr, 1 km particles in 3 Myr, and
/// 10 km particles in 30 Myr".
///
/// Ours (δ = 2): 10 m at 8.3 Myr, 100 m at 19 Myr, 1 km at 25 Myr, 10 km at
/// 30 Myr. The 10 km time agrees; 10 m and 1 km come 8 times later than
/// published, and growth then runs straight through 0.1–10 km in 11 Myr
/// instead of pausing at 0.1–0.3 km. The onset is set by when dynamical
/// friction and damping cool the largest bodies below their own escape
/// speed, which depends on the stirring and damping rates the paper does not
/// print (see `equilibrium_eccentricity`).
///
/// §4.1.2 (Fig. 9): when r_max reaches 1 km "the random velocities of small
/// particles (r ≲ 0.1 km) are ∼ ten times the Hill velocity of the largest
/// particles", and still e_rel ≈ 10 when r_max reaches 30 km. Ours: 10.7 at
/// 1 km (reproduced) and 4.7 at 30 km (ratio 0.47).
///
/// These times depend on the mass spacing: with the paper's δ = 2^(1/4) the
/// same model runs away much harder (`fiducial_paper_spacing`).
#[test]
fn first_runaway() {
    let sim = reduced_fiducial(6.0e7);
    let t = |r_cm: f64| sim.time_to_reach(r_cm).expect("reached");
    println!(
        "first_runaway: t(10 m) = {:.3e}, t(100 m) = {:.3e}, t(1 km) = {:.3e}, t(10 km) = {:.3e} yr",
        t(1.0e3),
        t(1.0e4),
        t(1.0e5),
        t(1.0e6)
    );
    assert_rel(t(1.0e3), 8.3e6, 0.25, "t(10 m)");
    assert_rel(t(1.0e5), 2.5e7, 0.25, "t(1 km)");
    assert_rel(t(1.0e6), 3.0e7, 0.25, "t(10 km)");
    assert_rel(t(1.0e6) / 3.0e7, 1.0, 0.3, "t(10 km) / published");
    let (e1, e30) = (e_rel_when(&sim, 1.0e5), e_rel_when(&sim, 3.0e6));
    println!("first_runaway: e_rel(small) = {e1:.2} at r_max = 1 km, {e30:.2} at 30 km");
    assert_rel(e1, 10.0, 0.2, "e_rel at r_max = 1 km vs published");
    assert_rel(e30, 4.7, 0.2, "e_rel at r_max = 30 km");
    // Mass is conserved to rounding: nothing has left the grid yet.
    let total = sim.grid_mass() + sim.lost_mass();
    assert_rel(total, sim.initial_mass(), 1.0e-9, "mass budget");
    assert!(sim.ledger().abs() < 1.0e-12 * sim.initial_mass());
}

/// What one 10 Gyr calculation gave.
struct Outcome {
    /// Time (yr) at which r_max first reached 100 km, if it did.
    t_100km: Option<f64>,
    /// Time (yr) at which r_max first reached 1000 km, if it did.
    t_1000km: Option<f64>,
    /// r_max (km) at 10 Gyr.
    r_end_km: f64,
    /// Fraction of the initial mass that left the grid below 1 µm.
    lost: f64,
}

/// One 10 Gyr run at δ = 2; prints what it measured and checks the mass
/// budget. Radius of a 1 M⊕ body at 1.5 g cm⁻³: 9830 km.
fn long_run(a_au: f64, r0_cm: f64, b: f64, q: f64) -> Outcome {
    let mut cfg = Config::paper(a_au, r0_cm, b, q);
    cfg.delta = 2.0;
    cfg.threads = 1;
    let start = std::time::Instant::now();
    let mut sim = Sim::new(cfg);
    sim.run_until(1.0e10);
    let fmt = |t: Option<f64>| t.map_or("never".to_string(), |t| format!("{t:.3e} yr"));
    let r_earth_cm = 1.0e9 * planet_mass_earth(1.0e4).powf(-1.0 / 3.0);
    let out = Outcome {
        t_100km: sim.time_to_reach(1.0e7),
        t_1000km: sim.time_to_reach(1.0e8),
        r_end_km: sim.r_max_cm() / 1.0e5,
        lost: sim.lost_mass() / sim.initial_mass(),
    };
    println!(
        "a={a_au} AU r0={r0_cm:.0e} cm b={b} q={q}: t(100 km)={} t(1000 km)={} t(1 Mearth)={} \
         r_max(300 Myr)={:.0} km r_max(10 Gyr)={:.0} km ({:.3} Mearth) n(>1000 km)={:.0} \
         lost={:.1}% steps={} wall={:.0} s",
        fmt(out.t_100km),
        fmt(out.t_1000km),
        fmt(sim.time_to_reach(r_earth_cm)),
        sim.r_max_at(3.0e8) / 1.0e5,
        out.r_end_km,
        planet_mass_earth(out.r_end_km),
        sim.count_larger_than(1.0e8),
        100.0 * out.lost,
        sim.steps,
        start.elapsed().as_secs_f64()
    );
    let total = sim.grid_mass() + sim.lost_mass() + sim.ledger();
    assert_rel(total, sim.initial_mass(), 1.0e-9, "mass budget");
    assert!(sim.ledger().abs() < 1.0e-6 * earth_mass_g(), "ledger");
    out
}

/// Historical regression allowance for the 10 Gyr single-seed runs, kept
/// unchanged during the distinct-body correction. This is not a statistical
/// confidence interval: the current paper-spacing seed/tolerance audit shows
/// much larger scatter at 60 Myr. Passing this window does not establish
/// convergence or agreement with the paper's ensemble results.
const LONG_TOL: f64 = 0.25;

/// The fiducial calculation at the paper's mass spacing, δ = 2^(1/4), for the
/// first 60 Myr (23–38 seconds in the current six/four-thread runs). The
/// longer cascade at this spacing is not run here; a 10 Gyr runtime has not
/// been measured and must not be inferred from the coarse-bin tests.
///
/// | r_max reaches | published (§4.1.1–4.1.2) | ours, δ = 2^(1/4) | ours, δ = 2 |
/// |---|---|---|---|
/// | 10 cm | ∼10⁵ yr | 4.2 × 10⁴ yr | 6.6 × 10⁴ yr |
/// | 1 m | ∼10⁶ yr later | 0.65 Myr later | 0.73 Myr later |
/// | 10 m | 1 Myr | 7.1 Myr | 8.3 Myr |
/// | 1 km | 3 Myr | 19.9 Myr | 25 Myr |
/// | 10 km | 30 Myr | 20.7 Myr | 30 Myr |
/// | 100 km | 200–300 Myr | 21.6 Myr | 88 Myr |
///
/// The slow-growth phase agrees with the paper and between the two spacings.
/// The runaway does not. At δ = 2^(1/4) the largest bodies detach: they go
/// from 1 km to 100 km in 1.7 Myr while the small bodies stay cold (e_rel
/// falls from 5 at r_max = 1 km to 0.4 at 30 km; the paper keeps e_rel ≈ 10),
/// so 100 km comes 10 times earlier than published, and growth then stalls
/// near 450 km until 60 Myr (another draw of the same case, stepped
/// differently, had 1080 km at 56 Myr). The paper has "a very brief period of runaway
/// growth" ending at 0.1–0.3 km. The δ = 2 times look closer to the paper
/// only because coarse bins smear the runaway; they are not converged.
///
/// What ends the first runaway is the stirring of the small bodies by the
/// largest ones, and the paper prints neither its stirring rates nor how
/// bodies tracked singly stir the swarm. That is the unpublished detail
/// behind this miss and behind every later time in the δ = 2 runs.
#[test]
#[ignore = "paper mass spacing, minutes"]
fn fiducial_paper_spacing() {
    let mut cfg = Config::paper(125.0, 1.0, 9.0 / 8.0, 3.5);
    cfg.threads = 4;
    let start = std::time::Instant::now();
    let mut sim = Sim::new(cfg);
    sim.run_until(6.0e7);
    for (label, r_cm) in [
        ("10 cm", 10.0),
        ("1 m", 1.0e2),
        ("10 m", 1.0e3),
        ("100 m", 1.0e4),
        ("1 km", 1.0e5),
        ("10 km", 1.0e6),
        ("100 km", 1.0e7),
        ("1000 km", 1.0e8),
    ] {
        match sim.time_to_reach(r_cm) {
            Some(t) => println!("delta = 2^(1/4): t({label}) = {t:.3e} yr"),
            None => println!("delta = 2^(1/4): t({label}) not reached"),
        }
    }
    println!(
        "delta = 2^(1/4): e_rel(small) = {:.2} at r_max = 1 km, {:.2} at 30 km; r_max(60 Myr) = {:.0} km; \
         steps = {}, wall = {:.0} s",
        e_rel_when(&sim, 1.0e5),
        e_rel_when(&sim, 3.0e6),
        sim.r_max_cm() / 1.0e5,
        sim.steps,
        start.elapsed().as_secs_f64()
    );
    let t = |r_cm: f64| sim.time_to_reach(r_cm).expect("reached");
    assert!((0.3e5..=2.0e5).contains(&t(10.0)), "t(10 cm)");
    assert!((0.5e6..=2.0e6).contains(&(t(1.0e2) - t(10.0))), "t(1 m)");
    assert_rel(t(1.0e3), 7.1e6, LONG_TOL, "t(10 m)");
    assert_rel(t(1.0e5), 2.0e7, LONG_TOL, "t(1 km)");
    assert_rel(t(1.0e6), 2.1e7, LONG_TOL, "t(10 km)");
    assert_rel(t(1.0e7), 2.2e7, LONG_TOL, "t(100 km)");
    assert!(e_rel_when(&sim, 3.0e6) < 1.0, "small bodies cold at 30 km");
    let r_end_km = sim.r_max_cm() / 1.0e5;
    assert!(
        (300.0..2000.0).contains(&r_end_km),
        "r_max(60 Myr) = {r_end_km} km"
    );
    let total = sim.grid_mass() + sim.lost_mass() + sim.ledger();
    assert_rel(total, sim.initial_mass(), 1.0e-9, "mass budget");
}

/// The fiducial calculation, a = 125 AU, r₀ = 1 cm, b = 9/8, q = 3.5, to
/// 10 Gyr at δ = 2 (about 6 minutes on one core).
///
/// | quantity | published | ours (δ = 2) |
/// |---|---|---|
/// | time to 100 km | 200–300 Myr (§4.1.1) | 88 Myr (ratio 0.35 to 250 Myr) |
/// | r_max at 300 Myr | 200 km (§4.1.2) | 510 km |
/// | time to 1000 km | "300–500 Myr", "roughly 1 Gyr" (§4.1.1) | 345 Myr |
/// | r_max at 10 Gyr | 3000–4500 km, median 3500 km (§4.1.1) | 4470 km |
/// | mass lost below 1 µm | 80% (§4.1.2) | 84% |
/// | time to 1 M⊕ | never for 97% of q = 3.5 runs | never |
///
/// The 1000 km time, the final size and the mass lost fall in the published
/// ranges. The 100 km time does not: ours is 2.8 times earlier than the
/// middle of the published range. How the mass is lost also differs: ours
/// goes within about 100 Myr of the first 1000 km bodies, the paper's over
/// ~1 Gyr ("By ∼1.5 Gyr, collisions have removed most of the mass in small
/// particles"). And all of this is at δ = 2: at the paper's δ = 2^(1/4) the
/// model reaches 1000 km far earlier (`fiducial_paper_spacing`).
#[test]
#[ignore = "10 Gyr run, minutes"]
fn fiducial_125au_regression_and_paper_miss() {
    let out = long_run(125.0, 1.0, 9.0 / 8.0, 3.5);
    assert_rel(out.t_100km.expect("100 km"), 8.8e7, LONG_TOL, "t(100 km)");
    let t_1000 = out.t_1000km.expect("1000 km");
    assert_rel(t_1000, 3.4e8, LONG_TOL, "t(1000 km)");
    assert!(
        (3.0e8..=1.0e9).contains(&t_1000),
        "t(1000 km) outside the published 0.3-1 Gyr"
    );
    // Pin our corrected single-seed output to 0.1%; this is a numerical
    // regression tolerance, not uncertainty on the paper or an ensemble.
    assert_rel(out.r_end_km, 5389.0, 1e-3, "our r_max(10 Gyr) regression");
    // The same output MISSES the actual paper range. Do not enlarge that
    // range to make the reproduction pass; a changed verdict needs review.
    assert!(
        out.r_end_km > 4500.0,
        "known miss of paper 3000–4500 km changed: {} km",
        out.r_end_km
    );
    assert_rel(out.lost, 0.80, 0.1, "mass lost vs published 80%");
}

/// b = 1 instead of 9/8 (§4.1.1): "the median r_max is 10% to 15% smaller",
/// "calculations with b = 1 lose somewhat more mass", and the evolution of
/// r_max(t) for r₀ = 1 cm is "nearly identical".
///
/// Ours: r_max(10 Gyr) = 3330 km against 4470 km for b = 9/8, 26% smaller
/// (direction reproduced, size of the effect 2 times the published); 91.5%
/// of the mass lost against 84%; 100 km at 93 Myr against 88 Myr and 1000 km
/// at 274 Myr against 345 Myr. Our b = 1 planets cannot pass 7120 km in any
/// case (`b1_accretion_limit` in `tests/headline.rs`).
#[test]
#[ignore = "10 Gyr run, minutes"]
fn fragmentation_b1() {
    let out = long_run(125.0, 1.0, 1.0, 3.5);
    assert_rel(out.t_100km.expect("100 km"), 9.3e7, LONG_TOL, "t(100 km)");
    assert_rel(
        out.t_1000km.expect("1000 km"),
        2.7e8,
        LONG_TOL,
        "t(1000 km)",
    );
    assert_rel(out.r_end_km, 3330.0, LONG_TOL, "r_max(10 Gyr)");
    assert_rel(out.lost, 0.915, 0.05, "mass lost");
}

/// q = 4.5 instead of 3.5 (§4.1.1, §4.1.3): "protoplanets reach median
/// maximum sizes r_max ≈ 9000–12000 km (m ≈ 0.75–1.8 M⊕)", super-Earths
/// (r_max ≥ 10⁴ km) "in more than half of the simulations", because a steep
/// debris spectrum loses less mass below 1 µm.
///
/// Ours: r_max(10 Gyr) = 6760 km (0.33 M⊕) against 4470 km at q = 3.5, and
/// 70% of the mass lost against 84%. The trend and its cause reproduce; the
/// planet stays a factor 1.3–1.8 short in radius of the published median and
/// does not reach 1 M⊕.
#[test]
#[ignore = "10 Gyr run, minutes"]
fn fragmentation_q45() {
    let out = long_run(125.0, 1.0, 9.0 / 8.0, 4.5);
    assert_rel(
        out.t_1000km.expect("1000 km"),
        4.0e8,
        LONG_TOL,
        "t(1000 km)",
    );
    assert_rel(out.r_end_km, 6760.0, LONG_TOL, "r_max(10 Gyr)");
    assert!(out.r_end_km < 9000.0, "below the published median range");
    assert_rel(out.lost, 0.70, 0.1, "mass lost");
}

/// The same ring mass at 250 AU (§4.2): "planets at 250 AU take roughly 3
/// times longer to form than those at 125 AU ... 1 Gyr formation times at
/// 125 AU become 3 Gyr time scales at 250 AU".
///
/// Historical early-milestone ratios: 100 km at 1.31 Gyr against 88 Myr
/// (14.8), and 1000 km at 4.47 Gyr against 345 Myr (13.0). Neither ring
/// reaches an Earth mass, so these are not the paper's super-Earth formation
/// times and cannot grade its factor ~3. These assertions retain regression
/// coverage of our coarse runs; they are not a like-for-like paper comparison.
#[test]
#[ignore = "10 Gyr run, minutes"]
fn ring_250au() {
    let out = long_run(250.0, 1.0, 9.0 / 8.0, 3.5);
    let t_100 = out.t_100km.expect("100 km");
    let t_1000 = out.t_1000km.expect("1000 km");
    assert_rel(t_100, 1.31e9, LONG_TOL, "t(100 km)");
    assert_rel(t_1000, 4.47e9, LONG_TOL, "t(1000 km)");
    // Ratios to the 125 AU values asserted in `fiducial_125au_regression_and_paper_miss`.
    assert_rel(t_100 / 8.8e7, 14.8, LONG_TOL, "t(100 km) ratio 250/125");
    assert_rel(t_1000 / 3.4e8, 13.0, LONG_TOL, "t(1000 km) ratio 250/125");
    assert_rel(out.r_end_km, 5200.0, LONG_TOL, "r_max(10 Gyr)");
}

/// r₀ = 1 km (§4.1.1): "the median r_max ≈ 6900 km", the cascade removes
/// "more than 90%" of the mass, and "the time scale to reach the first
/// runaway growth phase increases roughly linearly with the initial
/// particle size".
///
/// NOT reproduced: ours reaches 100 km at 1.8 Gyr and 1000 km at 4.5 Gyr,
/// and ends at 2930 km (ratio 0.42) with 67.5% lost. A likely contributor:
/// a swarm of kilometre-sized bodies sits at the stirring–damping
/// equilibrium, and ours is 2.2 times hotter than the published one
/// (`equilibrium_eccentricity`), which cuts gravitational focusing by 5.
#[test]
#[ignore = "10 Gyr run, minutes"]
fn initial_radius_1km() {
    let out = long_run(125.0, 1.0e5, 9.0 / 8.0, 3.5);
    assert_rel(out.t_100km.expect("100 km"), 1.8e9, LONG_TOL, "t(100 km)");
    assert_rel(
        out.t_1000km.expect("1000 km"),
        4.5e9,
        LONG_TOL,
        "t(1000 km)",
    );
    assert_rel(out.r_end_km, 2930.0, LONG_TOL, "r_max(10 Gyr)");
    assert_rel(out.lost, 0.675, 0.1, "mass lost");
}

/// Large planetesimals (§4.1.1): "r_max = 500 km for r₀ = 100 km and r_max =
/// 1500 km for r₀ = 1000 km", with very little mass lost.
///
/// Ours: 327 km (ratio 0.65) and 2350 km (ratio 1.57), nothing lost. Both
/// "grow very little", as published; our 1000 km swarm grows more than the
/// paper's and our 100 km swarm less.
#[test]
#[ignore = "10 Gyr run, seconds"]
fn initial_radius_100km_and_1000km() {
    let small = long_run(125.0, 1.0e7, 9.0 / 8.0, 3.5);
    assert_rel(small.r_end_km, 327.0, LONG_TOL, "r_max, r0 = 100 km");
    assert!(small.lost < 1.0e-3);
    let large = long_run(125.0, 1.0e8, 9.0 / 8.0, 3.5);
    assert_rel(large.r_end_km, 2350.0, LONG_TOL, "r_max, r0 = 1000 km");
    assert!(large.lost < 1.0e-3);
}
