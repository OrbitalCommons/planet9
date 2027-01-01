//! Reproduction of Zeebe (2026), "Disruptions of Planet Nine's Orbit due to
//! Stellar Encounters" (arXiv:2612.02363; R. E. Zeebe, University of Hawaii).
//!
//! # The claim
//!
//! Direct N-body integrations of the outer planets, Pluto and P9 over
//! 4.4 Gyr with random passing field stars (orbitN, Wisdom–Holman in Jacobi
//! coordinates; four sets of 120 runs, one discarded, so N = 119) show P9's
//! a, e and I jumping abruptly at close stellar encounters (CEs). The
//! extreme Δa9 = a9(t) − a9(t0) across all runs are −196 AU and +1,748 AU
//! (Section 4); no P9 ejections occur (Section 4, Discussion). Appendix G
//! (Table 2) counts the CEs whose combined shift
//! δ = |Δa9| + a9|Δe9| + a9|ΔI9| exceeds 10% of the initial a9: 37% (G01,
//! a9 = 500 AU), 75% (G01-700), 49% (H87-700) and 52% (R02-700) per run over
//! 4.4 Gyr, and f*(0.5 Gyr) = 3.4%, 5.9%, 5.9%, 5.9% counting only the most
//! recent 0.5 Gyr. Appendix C finds that a possible HD 7977 flyby
//! (1.07 M☉, 26.8 km/s, b ≈ 3,900 AU) shifts a9 = 700 AU by a few AU, e9 by
//! ≲ 0.02 and I9 by ≲ 0.2°. Appendix D's Eq. (D1) gives Γ ≈ 13 Myr⁻¹
//! (standard model) and ≈ 20 Myr⁻¹ (Bailer-Jones et al. 2018) within 1 pc,
//! Γ ≈ 0.5 Gyr⁻¹ within 1000 AU (~25% chance in 500 Myr) and 0.0047 Gyr⁻¹
//! within 100 AU (~2.5 in 120 × 4.4 Gyr, Section 3.3). Table 1 lists six
//! example CEs with their impulse J = 2Gm/(vb).
//!
//! # What this crate computes
//!
//! * [`population`] — the three stellar tables. G01 is García-Sánchez et
//!   al. (2001) Table 8 as printed (13 types: dispersion, solar motion,
//!   density) with the masses of Rickman et al. (2008). H87 and R02 are the
//!   mass functions of the paper's Fig. E.9, read from its vector graphics
//!   (0.036 M☉ pc⁻³ in main-sequence stars each), plus white dwarfs. Stars
//!   are drawn as in Zeebe & Hernandez (2025), Section 3: type by n·σ,
//!   velocity from the type's dispersion, rescaled to the encounter speed
//!   with the solar motion; rates of 18.5 Myr⁻¹ (G01) and 20.6 Myr⁻¹
//!   (H87, R02) within 1 pc.
//! * [`system`] — Sun, Jupiter, Saturn, Uranus, Neptune and a massive P9
//!   (5 or 10 M⊕) on the paper's two initial orbits, stepped with p9-core's
//!   Wisdom–Holman map at the paper's 192 days while a star passes, and
//!   P9's secular precession under the planets between stars.
//! * [`ensemble`] — the Table 2 experiment: 4.4 Gyr of stars per run, the
//!   δ counting rule, f, f*, ejections, discarded runs and Δa9 extremes.
//! * [`table1`] — the six example encounters, with their unpublished
//!   angles scanned.
//! * [`hd7977`] — Appendix C with the Gaia DR3 astrometry of HD 7977.
//! * [`encounter`] — flyby geometry, and a star-only adaptive integrator
//!   kept as an independent reference for the map.
//!
//! # The giant planets: integrated during passages, averaged between
//!
//! The paper integrates the planets directly for all 4.4 Gyr (8 × 10⁹ steps
//! per run, 480 runs). Here they are integrated directly only while a star
//! with b below a cut is passing; in between, P9 (q ≥ 280 AU) precesses at
//! the planets' orbit-averaged quadrupole rates and keeps a and e. A 2 Myr
//! direct integration (100 Myr in the ignored suite) confirms the rates to
//! 5% and that a9 and e9 do not move. At 1.65 µs per map step a full
//! 4.4 Gyr direct run would take 3.8 hours and the 480 runs 77 CPU-days;
//! the hybrid takes about 0.4 CPU-seconds per run with b < 2,500 AU.
//!
//! # What does not reproduce, and why
//!
//! Table 2: with δ formed from P9's Jacobi elements the model gives
//! f = 0.28, 0.47, 0.36, 0.27 (1,200 runs per set) against the published
//! 0.37, 0.75, 0.49, 0.52. The tests assert the model's values and the
//! size of the miss. Blocking it:
//!
//! * The evaluation of δ. Fig. 4 shows the paper's a9 is a heliocentric
//!   osculating element, oscillating by ±15 AU or more with Jupiter's
//!   period; the paper does not say at which instants or after what
//!   averaging the shift "across the CE" is read. Read from heliocentric
//!   elements at the ends of each passage, the fractions rise to 0.31,
//!   0.57, 0.45, 0.34 for the 12 passages per run inside 2,500 AU, and to
//!   0.40, 0.99, 0.98, 1.66 for the 190 inside 10⁴ AU, because the wobble
//!   alone sometimes exceeds the threshold
//!   ([`ensemble::EnsembleResult::n_ce_heliocentric`]). The published count
//!   therefore depends on the unstated procedure by as much as the miss.
//! * The H87 table (Heisler et al. 1987, Table I), whose dispersions were
//!   not found in any open source; the G01 dispersion of the nearest mass
//!   is used. The white-dwarf share of the published H87 and G01 samples
//!   (Zeebe & Hernandez 2025, Fig. 2) also differs from the one obtained
//!   here.
//! * The mass given to a star of a spectral type. The published sample
//!   masses are continuous; the rule is not printed. Spreading each type
//!   up to the next reproduces the published low-mass histogram and is
//!   the default; fixed type masses give f lower by 14–24%.
//!
//! Table 1: the stellar directions and P9's phase are not printed, so the
//! rows are matched by scanning them; the two wide encounters are
//! recovered to 10 AU in δ, the four that pass P9 inside 140 AU only in
//! range.
//!
//! # Other simplifications
//!
//! * Pluto and general relativity are left out (neither moves P9).
//! * Only stars with b < 2,500 AU are integrated in the default suite and
//!   b < 10⁴ AU in the ignored paper-scale run; see [`ensemble`].
//! * Arrival times are Poisson at the stated mean rates, and P9's mean
//!   anomaly is redrawn at each passage.
//! * The 500 AU set's node and perihelion are not printed; the Fig. 1
//!   angles of the 700 AU orbit are reused.

pub mod encounter;
pub mod ensemble;
pub mod hd7977;
pub mod population;
pub mod system;
pub mod table1;

/// Published numbers, with their location in arXiv:2612.02363.
pub mod reference {
    use crate::table1::Table1Row;

    /// Runs per ensemble set after discarding R107 (Section 3.3, Table 2).
    pub const N_RUNS: usize = 119;
    /// Table 2 n_CE for G01-500, G01-700, H87-700, R02-700.
    pub const N_CE: [usize; 4] = [44, 89, 58, 62];
    /// Table 2 f(4.4 Gyr), same order.
    pub const F_SPAN: [f64; 4] = [0.37, 0.75, 0.49, 0.52];
    /// Table 2 f(0.5 Gyr), same order.
    pub const F_SCALED_RECENT: [f64; 4] = [0.042, 0.085, 0.055, 0.059];
    /// Table 2 f*(0.5 Gyr), same order.
    pub const F_STAR_RECENT: [f64; 4] = [0.034, 0.059, 0.059, 0.059];
    /// Extreme Δa9 over all runs (AU), Section 4.
    pub const DA9_MIN_AU: f64 = -196.0;
    pub const DA9_MAX_AU: f64 = 1748.0;
    /// P9 ejections found (Section 4, Discussion), over 4 × 119 runs.
    pub const N_EJECTED: usize = 0;
    /// Li & Adams (2016) ejection probability for a9 = 700 AU, e9 = 0.6
    /// as quoted in the Discussion.
    pub const P_EJECT_LI_ADAMS: f64 = 0.01;
    /// Appendix C bounds for HD 7977: Δa9 "a few AU" (taken as ≤ 10 AU),
    /// Δe9 ≲ 0.02, ΔI9 ≲ 0.2°.
    pub const HD7977_DA_AU: f64 = 10.0;
    pub const HD7977_DE: f64 = 0.02;
    pub const HD7977_DI_DEG: f64 = 0.2;
    /// Appendix D: Γ within 1 pc from Bailer-Jones et al. (2018) (Myr⁻¹),
    /// Γ within 1000 AU (Gyr⁻¹), chance in 500 Myr, Γ within 100 AU (Gyr⁻¹),
    /// expected count in 120 × 4.4 Gyr (Section 3.3).
    pub const GAMMA_1PC_BJ18_PER_MYR: f64 = 20.0;
    pub const GAMMA_1000AU_PER_GYR: f64 = 0.5;
    pub const P_1000AU_500MYR: f64 = 0.25;
    pub const GAMMA_100AU_PER_GYR: f64 = 0.0047;
    pub const N_100AU_ENSEMBLE: f64 = 2.5;
    /// Standard-model rate within 1 pc for the H87 table (Myr⁻¹): Eq. (5) of
    /// Zeebe & Hernandez (2025); Section 3.3 rounds it to 13.
    pub const GAMMA_1PC_H87_STANDARD_PER_MYR: f64 = 13.15;
    /// Flybys within 100 AU in the paper's 120 × 4.4 Gyr, and how many of
    /// them disrupted the planets and were discarded (Section 3.3).
    pub const N_100AU_FOUND: usize = 2;
    pub const N_RUNS_DISCARDED: usize = 1;
    /// Table 1 (initial a9 = 700 AU).
    pub const TABLE1: [Table1Row; 6] = [
        row(
            "H87 R006", 0.47, 873.0, 740.0, 18.2, 62.6, 39.8, 37.0, -0.04, -0.1,
        ),
        row(
            "H87 R046", 0.65, 106.0, 589.0, 96.1, 20.4, -57.1, 148.0, -0.05, -0.1,
        ),
        row(
            "H87 R048", 0.11, 98.0, 500.0, 15.0, 27.2, 29.3, 74.0, -0.01, -0.3,
        ),
        row(
            "G01 R048", 0.26, 63.0, 498.0, 14.6, 63.4, 34.6, 1343.0, 0.07, -6.0,
        ),
        row(
            "G01 R049", 0.63, 137.0, 1016.0, 27.4, 39.8, 36.9, 194.0, -0.22, 2.6,
        ),
        row(
            "G01 R110", 0.46, 575.0, 317.0, 20.1, 127.9, 74.0, 181.0, 0.04, -1.7,
        ),
    ];

    #[allow(clippy::too_many_arguments)]
    const fn row(
        run: &'static str,
        mass_solar: f64,
        d9_au: f64,
        b_au: f64,
        v_kms: f64,
        impulse_ms: f64,
        theta_deg: f64,
        da_au: f64,
        de: f64,
        di_deg: f64,
    ) -> Table1Row {
        Table1Row {
            run,
            mass_solar,
            d9_au,
            b_au,
            v_kms,
            impulse_ms,
            theta_deg,
            da_au,
            de,
            di_deg,
        }
    }
}
