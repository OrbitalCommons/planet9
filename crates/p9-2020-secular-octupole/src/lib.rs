//! Köhne & Batygin (2020), "On the Dynamical Origins of Retrograde Jupiter
//! Trojans and their Connection to High-Inclination TNOs".
//! arXiv:2008.11242
//!
//! # A correction to this crate's history
//!
//! Until December 2026 this crate claimed to reproduce "Kohne & Batygin
//! (2020), 'Secular dynamics of distant Kuiper belt objects under Planet
//! Nine'", an octupole-order secular theory. We can find no such paper: an
//! arXiv author search for Köhne and Batygin returns one paper,
//! arXiv:2008.11242, whose title is above; an arXiv title search for the old
//! title returns nothing, and neither does Crossref. The real paper contains
//! no secular theory. It is three N-body
//! experiments, which the modules listed under "The paper's experiments" now
//! reproduce. The octupole modules that used to be presented as the paper's
//! result are kept as this workspace's own supporting analysis (last section).
//!
//! # The paper's experiments
//!
//! All use Mercury6's hybrid integrator (accuracy 1e-12, 100-day step,
//! ejection at 1e4 AU, the four outer planets, 10 ka output). [`sim`] binds
//! those settings to `p9_core::integrator::hybrid`.
//!
//! - **S1** (Section 2.1, [`backward`], [`clones`]): 6200 clones of the
//!   retrograde Jupiter co-orbital 514107 Ka'epaoka'awela (2015 BZ509,
//!   Table 1) integrated 100 Ma backward. No Planet Nine. Sub-simulations
//!   that fall below a quarter of their particles are refilled with replicas
//!   of survivors at a >= 100 AU.
//! - **S2** (Section 2.2, [`injection`]): 2000 particles sampled from 119
//!   Batygin et al. (2019) trajectories in the "polar corridor"
//!   (a < 1000 AU, q < 30.1 AU, 70-110 deg) integrated 1 Ga forward with
//!   Planet Nine, with replacement; counts of trajectories whose semi-major
//!   axis comes within 3 Hill radii of each planet's.
//! - **S3** (Section 2.2, [`capture`]): 350 clones of the one retrograde S2
//!   particle that reached Jupiter, 10 ka with yearly output; the fraction
//!   that librate in the 1:-1 resonance for at least 500 years.
//! - The Lyapunov time of the Table 1 orbit (footnote 3, [`lyapunov`]).
//!
//! # Published against ours
//!
//! The paper has one table (the orbit). Its results are sentences in the text
//! and the scatter plots of Fig. 1. Where the text gives no number, the
//! "published" column is our measurement of the published figure: the
//! fraction of the test-particle ink of each Fig. 1 panel that falls in a
//! region (method and caveats in [`published`]; good to about 0.1 in a
//! fraction). `tests/headline.rs` asserts each row; the binary prints the
//! reduced versions.
//!
//! "Ours" for S1 is the long run: 4 of the paper's 62 sub-simulations (400
//! clones), the paper's settings, the full 100 Ma. For S2 it is 100 of the
//! paper's 2000 slots for 80 Ma of its 1 Ga, on a stand-in source population.
//!
//! | Quantity (where stated) | Published | Ours | |
//! |---|---|---|---|
//! | Lyapunov time (Sec. 2.1, fn. 3) | ~7 ka | 3.5 ka (1 Ma, forward and backward, 10-day step); 5.1 ka over 50 ka | 0.50x |
//! | S1, 10 ka: inclination quartiles (Fig. 1a ink) | 152.9 / 159.3 / 166.0 deg | 157.1 / 163.1 / 168.1 deg | reproduced, at the paper's step only |
//! | S1, 1 Ma: fraction at 90-135 deg (Sec. 2.1; Fig. 1b ink) | 0.63 | 0.64 | reproduced |
//! | S1, 1 Ma: fraction above 135 deg (Fig. 1b ink) | 0.34 | 0.32 | reproduced |
//! | S1, 1 Ma: fraction prograde ("some", Sec. 2.1; ink) | 0.03 | 0.048 | reproduced |
//! | S1, 1 Ma: median inclination (Fig. 1b ink) | 123 deg | 122 deg | reproduced |
//! | S1, 1 Ma: "most clones follow q ~ 5-10 AU" (Sec. 2.1) | "most" | 0.21 | MISS as worded |
//! | S1, 1 Ma: fraction at q 5-10 AU / below 5 AU (Fig. 1b ink) | 0.23 / 0.75 | 0.21 / 0.79 | reproduced |
//! | S1, 100 Ma: fraction at 90-135 deg (abstract; Fig. 1c ink) | 0.86 | 0.73 | 0.84x; within the 0.35 sub-simulation scatter allows |
//! | S1, 100 Ma: median inclination (Fig. 1c ink) | 107 deg | 97 deg | 10 deg low; within the 13 deg that scatter allows |
//! | S1, 100 Ma: fraction at q 5-20 AU (Sec. 2.1; Fig. 1c ink) | 0.90 | 0.97 | within 0.15 |
//! | S1, 100 Ma: fraction beyond Neptune (abstract; Fig. 1c ink) | 0.92 | 0.97 | within 0.15 |
//! | S1, 100 Ma: inside the Batygin & Brown (2016) regions | "overlaps" | 0.061 of survivors | no number to compare |
//! | S1: particles generated (Sec. 2.1) | > 50000 from 6200, > 8.06 per clone | 2909 from 400, 7.27 per clone | 0.90x of the bound |
//! | S1: time spent on polar ice-giant orbits (Fig. 3) | longer than retrograde ones | 3.3 Ma against 0.13 Ma per visitor | reproduced |
//! | S2: mean time per trajectory | 39 Ma (2000 x 1 Ga / 51135) | 33 Ma (241 trajectories in 8e9 particle-years) | 0.85x, stand-in source |
//! | S2: approaches per trajectory, Neptune | 432 / 51135 = 8.4e-3 | 1 of 241 (2.0 expected at the paper's rate) | consistent, not reproduced: 0.4% of the scale |
//! | S2: Uranus | 186 / 51135 = 3.6e-3 | 0 of 241 (0.9 expected) | consistent, not reproduced: 0.4% of the scale |
//! | S2: Saturn | 53 / 51135 = 1.0e-3 | 0 of 241 (0.25 expected) | consistent, not reproduced: 0.4% of the scale |
//! | S2: Jupiter | 2 / 51135 = 3.9e-5 | 0 of 241 (0.01 expected) | consistent, not reproduced: 0.4% of the scale |
//! | S3: capture fraction | 14 / 350 = 4.0% | 53 / 350 = 15.1% | MISS 3.8x, stand-in seeds |
//! | S3: median libration time | 4500 yr | 4026 yr | 0.89x, stand-in seeds |
//!
//! Our own numbers with no published counterpart: the original S1 clones have
//! a median lifetime of 2.42 Ma and none survives 100 Ma. Clones of the
//! Table 1 orbit integrated backward keep the 1:-1 angle librating for a
//! median 4960 yr at the paper's step (10-90%: 2900-13200 yr, 350 clones)
//! and for 9022 yr, all 350 together, at a quarter of that step.
//!
//! # The integration step decides S1
//!
//! S1 is run here at the paper's 100-day step, and at that step it matches
//! the paper's Fig. 1 closely (table above). At 25 days it does not happen:
//! in a 1 Ma test all 100 clones are still retrograde Jupiter co-orbitals
//! (survival 1.00 against 0.76; median inclination 158.5 deg against
//! 124.0 deg), and at 10 ka the cloud has not dispersed at all (inclination
//! quartiles 0.04 deg apart against 9.9 deg). A 50-day step already agrees
//! with 25 and 10 days. The Lyapunov time shows the same threshold: 0.45 ka
//! at 100 days against 4.4-5.1 ka at 25, 10 and 5 days.
//!
//! The paper's own numbers say the same. Its clones start 2e-5 deg apart in
//! inclination; with its ~7 ka Lyapunov time (from IAS15, an accurate
//! integrator) that separation grows about fourfold in 10 ka. Its Fig. 1a
//! shows an interquartile range of 13 deg at 10 ka. The dispersal that starts
//! S1 is therefore not chaotic divergence of the real orbit. In `p9_core`'s
//! hybrid scheme it comes from the fixed 100-day step, during which a
//! retrograde particle moves 1.5 AU relative to Jupiter, more than the
//! 1.07 AU changeover radius. We cannot run Mercury6; that its S1 has the
//! same origin is an inference from our matching Fig. 1a at 100 days and
//! only at 100 days, not a demonstration.
//!
//! # Misses and what blocks them
//!
//! - **Lyapunov time, 0.50x.** The paper gives neither the span nor the
//!   estimator of its REBOUND run. Ours is the two-particle estimate with the
//!   four outer planets; it gives 3.5 ka over 1 Ma in both directions and
//!   4.2-5.1 ka over 40-50 ka.
//! - **"Most clones follow q ~ 5-10 AU" at 1 Ma.** A fifth of our clones are
//!   in that band and four fifths are below 5 AU. The paper's Fig. 1b shows
//!   the same split (0.23 and 0.75 by ink): the band is the outer edge of the
//!   cloud, along Saturn's line of constant perihelion, not where most of it
//!   lies. We reproduce the figure and not the sentence.
//! - **S1 particle count, 0.90x of the paper's lower bound.** Our four
//!   sub-simulations generated 556, 1012, 708 and 633 trajectories against
//!   the paper's mean of more than 806; the shortfall is 0.8 standard errors
//!   of a four-sample mean.
//! - **S1 scale and the 100 Ma inclinations.** The long run is 400 clones,
//!   not 6200; the full run is 15.5 times that, about a week of CPU here.
//!   Its 212 survivors at 100 Ma descend from 33 refills, so they are far
//!   fewer independent orbits than they look. The four sub-simulations have
//!   0.22, 0.71, 0.93 and 1.00 of their survivors at 90-135 deg and medians
//!   of 84, 94, 101 and 116 deg: a standard error of 0.18 and 6.6 deg on the
//!   pooled values. Pooled, 0.73 are at 90-135 deg and 0.27 are prograde,
//!   against 0.86 by ink in Fig. 1c. The same run on the previous `p9_core`
//!   hybrid step (same seed) gave 0.95 and 100 deg. The miss is therefore
//!   not resolved at this scale; the paper's 62 sub-simulations would
//!   resolve it.
//! - **S2 source orbits.** The 119 Batygin et al. (2019) trajectories are
//!   not published, only the box they were selected from, and Planet Nine's
//!   parameters are inherited from that paper rather than stated.
//!   [`injection::draw_corridor_entrant`] samples the box uniformly; every
//!   S2 number is conditional on that.
//! - **S2 scale.** The long run is 100 of the paper's 2000 slots for 80 Ma of
//!   its 1 Ga: 0.4% of its particle-years, in 5.8 CPU-hours. The full run
//!   would take about 60 CPU-days here. At this scale one trajectory
//!   approached Neptune and none the other planets, which is what the paper's
//!   rates predict (2.0, 0.9, 0.25, 0.01) but does not test them; no particle
//!   reached Jupiter, so S3 could not be seeded from our own S2.
//! - **S3 seed orbit.** The paper clones one particle whose orbit is not
//!   published beyond "within 3 Hill radii of Jupiter in semi-major axis,
//!   i ~ 93 deg". [`capture::draw_standin_candidates`] randomises the rest;
//!   the capture fraction of clones of one orbit depends on that orbit, so
//!   15% against 4% is not a test of the paper.
//! - **Not attempted:** the forward validation run from the Batygin & Brown
//!   (2016) synthetic population ("at least 1 in 1000" long-lived polar
//!   particles, Section 2.1) and the S2 run without Planet Nine (footnote 5):
//!   their initial conditions are the same unpublished sets.
//! - **Integrator.** `p9_core`'s hybrid step does not detect collisions with
//!   planets. A close encounter it cannot resolve after the maximum number of
//!   step halvings removes the particle (1 in the long S1 run, against 2693
//!   ejections; none at 25 days); they are counted in every result.
//!
//! # Supporting analysis: octupole secular theory (not from the paper)
//!
//! The paper cites secular Planet Nine dynamics (Batygin & Morbidelli 2017;
//! Li et al. 2018) as what tilts distant orbits into the polar corridor that
//! feeds S2. The remaining modules are this workspace's own coplanar
//! illustration of one piece of that theory. None of it is a result of Köhne
//! & Batygin (2020).
//!
//! - [`octupole`]: the coplanar secular Hamiltonian to quadrupole and octupole
//!   order. The quadrupole piece reuses
//!   `p9_core::analysis::secular::coplanar_quadrupole`; the octupole piece adds
//!   `+C_oct e e_9 cos(dvarpi)` with
//!   `C_oct = K_OCT (GM_9/a_9) alpha^3/(1-e_9^2)^{5/2}`, K_OCT = 1.05
//!   calibrated against `p9_core`'s numerical ring average, which it is
//!   cross-checked against at small `alpha` (within 5%).
//! - [`precession`]: the apsidal precession rate `d(dvarpi)/dt = dH/dGamma`;
//!   uniform at quadrupole order, modulated by the octupole.
//! - [`libration`]: integrates the one-degree-of-freedom secular equations
//!   and classifies the apsidal motion. The same initial orbit circulates
//!   under the quadrupole and librates once the octupole is included.
//!
//! For a = 250 AU and the Batygin & Brown (2016) Planet Nine (700 AU,
//! e = 0.6, 10 Earth masses; [`published`] keeps these as the analysis's
//! inputs) the octupole strength `epsilon_oct = 4 K_OCT alpha e_9/(1-e_9^2)`
//! is ~1.4. Its caveats are unchanged: the multipole expansion diverges at
//! the `alpha ~ 0.3-0.9` relevant to Planet Nine, so only the scalings and
//! the existence of the libration island are asserted there; and the
//! coplanar libration centre is apsidally ALIGNED (dvarpi = 0,
//! e* = epsilon_oct/3), whereas the observed distant objects are
//! anti-aligned, which needs the inclined, resonant dynamics.

pub mod backward;
pub mod capture;
pub mod clones;
pub mod injection;
pub mod libration;
pub mod lyapunov;
pub mod octupole;
pub mod precession;
pub mod published;
pub mod report;
pub mod sim;

#[cfg(test)]
mod integration_tests {
    use crate::libration::{classify_trajectory, ApsidalMotion, Order};
    use crate::octupole::{numerical_octupole_amplitude, octupole_strength_ratio};
    use crate::published;
    use p9_core::constants::{EARTH_MASS_SOLAR, GM_SUN};

    fn p9_gm() -> f64 {
        published::P9_MASS_EARTH * EARTH_MASS_SOLAR * GM_SUN
    }

    #[test]
    fn prototype_octupole_strength_is_order_unity() {
        // The crate's central claim: for the clustered-ETNO prototype the
        // octupole is NOT a small correction. epsilon_oct ~ O(1).
        let eps = octupole_strength_ratio(250.0, published::P9_A_AU, published::P9_E);
        assert!(
            (0.5..2.0).contains(&eps),
            "prototype epsilon_oct = {eps:.3} expected order unity"
        );
    }

    #[test]
    fn octupole_drives_libration_for_prototype_orbit() {
        // End-to-end: a prototype ETNO orbit circulates under quadrupole-only
        // and librates with the octupole on -- the OCTUPOLE_PRODUCES_LIBRATION
        // claim, computed rather than asserted as a constant.
        let gm = p9_gm();
        let (a, a_p, e_p) = (250.0, published::P9_A_AU, published::P9_E);
        let dt = 2.0e6;
        let (quad, _, _) =
            classify_trajectory(Order::Quadrupole, a, 0.3, 0.3, a_p, e_p, gm, dt, 400_000);
        let (oct, _, _) =
            classify_trajectory(Order::Octupole, a, 0.3, 0.3, a_p, e_p, gm, dt, 400_000);
        assert_eq!(quad, ApsidalMotion::Circulation);
        assert_eq!(oct, ApsidalMotion::Libration);
    }

    #[test]
    fn ring_average_apsidal_amplitude_nonzero_for_prototype() {
        // The exact ring average carries a real cos(dvarpi) term for the
        // prototype geometry -- the physical origin of the libration island.
        let gm = p9_gm();
        let a1 = numerical_octupole_amplitude(
            250.0,
            0.2,
            published::P9_A_AU,
            published::P9_E,
            gm,
            128,
            0.01 * published::P9_A_AU,
            48,
        );
        assert!(a1.abs() > 0.0, "expected nonzero apsidal amplitude");
    }
}
