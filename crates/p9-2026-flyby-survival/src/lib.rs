//! Reproduction of Dahlen, Edelman & Martin (2026), "On The Survival Of
//! Planet 9 Against Stellar Flybys" (arXiv:2611.41595).
//!
//! # The paper
//!
//! The authors run 1,050,040 rebound/IAS15 simulations of a single field
//! star (Salpeter mass, Rayleigh speed with σ = 21 km/s, Eq. 3) launched
//! from 5,000 AU on a trajectory passing within 1 kAU of the Sun, through a
//! Solar System of Jupiter–Pluto plus a Planet 9 drawn from the Brown &
//! Batygin (2016) mass–a–e relations (Sect. 2.2). An ejection (P9 e > 1 at
//! 60 kyr) is *messy* if any known body changes e by ≥ 0.05 or the
//! Pluto–Neptune resonance breaks, otherwise *clean*. They scale the
//! per-flyby rates by the expected number of flybys within 1 kAU over
//! 4.5 Gyr (Table 1, from Γ = n⋆⟨σv⟩, Eqs. 1–2, n⋆ = 1.12e-17 AU⁻³) and
//! compare with an analytic ejection cross section (Eqs. 5–10).
//!
//! The text does not give the Salpeter mass limits, any truncation of the
//! speeds, how a trajectory "within 1 kAU" is drawn, or Planet 9's node.
//!
//! # Source of the unstated choices: the first author's repository
//!
//! The first author's simulation code is public at
//! <https://github.com/NickDahlen/Astro_Research>. We read the snapshot at
//! commit `5a153eaf42007fcebeff092405dd6ffc9e548055` (committed and last
//! pushed 2026-09-29, two months before the paper's 2026-11-30 arXiv
//! date): `p9Functions.py`, `p9MassRun.py`, `orbitDownload.py`,
//! `scriptRunner`, `runP9MassRun.sh`, `README.md` and the outputs stored
//! in `dataParser.ipynb`. The repository has no licence file, so it was
//! READ for parameters and method only: no code is copied here, and every
//! function in this crate is our own.
//!
//! Taken from it (file `p9Functions.py` unless noted, with line numbers):
//! - Masses: Salpeter on 0.1–3 M☉, tabulated on 10,000 points and
//!   inverse-CDF sampled (171–176).
//! - Speeds: the Rayleigh σ = 21 km/s law on 10–140 km/s only (180–183),
//!   which drops the slowest 10.7% of the stated law. The speed is given
//!   to the star at 5,000 AU (260).
//! - Trajectory: a start point uniform on the 5,000 AU sphere (198–199,
//!   250) and a velocity uniform in solid angle inside a cone of
//!   half-angle atan(1000/5000) = 11.31° about the direction to the Sun
//!   (213, 255; `p9MassRun.py` 70, 104–105). The largest straight-line
//!   impact parameter is therefore 980.6 AU, with no allowance for
//!   gravitational focusing.
//! - Planet 9: when e₉ < 0 only a₉ is redrawn, the mass is kept (58–63);
//!   the node is left at rebound's default 0 (79); the uniformly drawn
//!   angle is the true longitude (75). Mass, a₉, e₉, inclination and ω as
//!   in the paper.
//! - The star is generated a quarter of the way through the run (349), one
//!   star per run (356); ejection is e > 1 at the end of the run (427).
//!
//! Where the repository and the paper's text DISAGREE, the paper's value
//! is our default and the repository's a labelled variant:
//! - Run length: the launcher passes 15,000 yr (`scriptRunner` 14), which
//!   puts the star at 3,750 yr; the paper says 60,000 yr with the star at
//!   15,000 yr ([`Schedule`]).
//! - Perturbed planets: a final eccentricity more than 10% above or below
//!   the unperturbed run's (430), with rebound's default (Jacobi)
//!   elements; the paper says |Δe| ≥ 0.05
//!   ([`simulation::MessyCriterion`]).
//! - Resonance: |φ| and the Pluto/Neptune period ratio within 5% of the
//!   unperturbed run's at outputs 3501–3999 (87–102), which with the
//!   launcher's 10,000 outputs is 1,500–2,250 yr after the star appears
//!   (a 10 km/s star needs 2,370 yr to reach the Sun); the paper says
//!   "librates or circulates". (The earlier search note called this window "the last
//!   eighth of the run"; that holds only for 4,000 outputs.)
//! - Classes: the repository files a run under "known planets perturbed"
//!   or "off resonance" before asking whether Planet 9 was ejected
//!   (`p9MassRun.py` 110–151); the paper's messy class contains ejections
//!   only.
//! - Frame: the repository recentres on the centre of mass at every output
//!   (309, 394); the paper says the Sun starts at rest at the origin.
//! - Results: the notebook tallies 1,024,985 runs — 850 clean ejections,
//!   25,669 off resonance, 40,428 with known planets perturbed or ejected,
//!   958,038 with no effect; the paper reports 1,848 clean and 908 messy
//!   ejections in 1,050,040.
//!
//! NOT in the repository, so still our own choices: the Eq. 6
//! cross-section test (which v_orb, v∞ and closest approach), the Sun's
//! final velocity (Table 3), Table 1 and Γ (Eq. 10). The repository
//! measures closest approaches once per output rather than continuously.
//! A units slip offsets its start point by under 1 AU (249–251); we do not
//! reproduce it. Its planets come from Horizons at 2020-01-01 as
//! heliocentric elements re-added as Jacobi elements; ours are J2000
//! states (statistically equivalent, except for the libration phase).
//!
//! # Headline numbers
//!
//! The headline is [`simulation::Setup::AUTHOR_CODE`]: the repository's
//! sampling with the paper's stated schedule and criterion. It is the
//! headline because of its PROVENANCE — it is the only documented source
//! of the choices the paper leaves out, by the paper's own first author —
//! and not because of how close it comes; the choice was made before its
//! full-scale numbers were run. It remains a reading of a snapshot that
//! predates the paper.
//!
//! Published → ours, 1,050,040 flybys (our seed). "Reproduced" means
//! within the 3σ counting tolerance of the two samples.
//! - Ejection rate 0.262% (2,756; Sect. 3.1) → 0.255% (2,680), ratio 0.97,
//!   1.0σ. Reproduced.
//! - Clean ejection rate 0.176% (1,848) → 0.169% (1,770), ratio 0.96,
//!   1.3σ. Reproduced.
//! - Messy share 32.9% (908; abstract) → 34.0% (910), 0.8σ. Reproduced.
//! - Messy closer to the Sun than to P9 98.5% → 98.2%; beyond 200 AU of P9
//!   91.5% → 92.4% (Sect. 3.2). Both reproduced.
//! - Clean, both sunward and beyond 200 AU 31.9% → 29.5%, 1.6σ. Reproduced.
//! - Eq. 4 with the paper's N(<1 kAU) = 1.69: 0.297% / 0.444% → 0.285% /
//!   0.431%. Reproduced (it is the rates again).
//! - Fig. 3 at 100–200 / 400–500 / 900–1000 AU (read off: ~1.7 / 0.4 /
//!   0.12%) → 1.59 / 0.28 / 0.11%.
//! - Table 2: cross-section flybys ending in clean ejection 22.3% → 29.2%;
//!   flybys through the cross section 0.47% → 0.41% of all. Miss (7σ);
//!   the Eq. 6 test is not in the repository.
//! - Table 3: P9 / Solar / Hybrid 59.4 / 32.3 / 8.4% → 70.2 / 27.6 / 2.1%.
//!   Miss (Solar at 3.0σ); same unknowns, plus the Sun's final velocity.
//! - Resonance: the paper found no ejection whose only damage was a broken
//!   Pluto–Neptune 3:2 resonance; by our circulation test 281 of the 1,770
//!   clean ejections (15.9%) break it. Miss.
//!
//! Closed form, over the same population:
//! - Table 1, N within 50 / 500 / 1000 / 5000 AU: 0.00423 / 0.423 / 1.69 /
//!   42.3 → 0.0026 / 0.241 / 0.961 / 24.0 (ratio 0.57–0.60). Miss; the
//!   column is reproduced to 0.3% by N = n⋆ π d² v t at v = 50.6 km/s,
//!   which no reading of σ = 21 km/s gives. With our own N, Eq. 4 is
//!   0.162% / 0.245%.
//! - Γ = 6.12e-13 yr⁻¹, P = 0.275% (Eq. 10) → 5.54e-13 yr⁻¹ (0.91),
//!   0.249%. Miss by 9%. INFERRED, not stated: Eq. 7 at the single speed
//!   v∞ = σ = 21 km/s with this IMF gives 6.23e-13 (1.02).
//!
//! Bookkeeping checks (the paper's own arithmetic, asserted separately):
//! Eq. 9 on Table 1's N column returns its P column, and on Γ = 6.12e-13
//! returns 0.275%.
//!
//! So the paper's simulated rates and shares do reproduce from the first
//! author's sampling choices together with the paper's stated schedule and
//! criterion; its cross-section tables, its resonance statement, Table 1
//! and Γ do not. The conclusion — a post-cluster flyby is very unlikely to
//! have ejected Planet 9 — holds.
//!
//! # Does the repository snapshot reproduce the paper?
//!
//! Not as it stands. [`simulation::Setup::AUTHOR_CODE_SNAPSHOT`] (15,000 yr
//! runs, the 10% criterion, the repository's resonance test) over the
//! notebook's 1,024,985 runs gives 2,204 ejections, of which 889 perturb
//! no known planet and 805 also pass the resonance test:
//! - against the NOTEBOOK's 850 clean ejections: 805, ratio 0.95, 1.1σ.
//!   Our implementation reproduces the snapshot's own output;
//! - against the PAPER's 1,848 in 1,050,040: 0.45× the clean rate, and
//!   0.82× the ejection rate. The snapshot is not what made the paper.
//!
//! The two disagreements account for it, one at a time (the other at the
//! paper's value): the 10% criterion on the paper's schedule leaves 1,113
//! clean ejections (0.60× published; messy share 58.5%); the 15,000 yr
//! schedule with the 0.05 criterion leaves 1,354 of 2,204 (0.75×). With
//! both at the paper's values the counts are the headline's 1,770 of
//! 2,680. The paper's text and its numbers agree with each other; the
//! snapshot differs from both in the run length and the criterion.
//!
//! The notebook's other classes count all runs, so the known planets must
//! be integrated in every run; over 50,000 flybys we find known planets
//! perturbed in 4.17% (notebook 3.94%, 2.4σ, reproduced narrowly) and off
//! resonance in 3.60% (notebook 2.50%, 1.44×, not reproduced; the test is
//! sensitive to the libration phase and to how osculating elements are
//! taken, and we have not isolated which).
//!
//! # Alternatives kept for comparison
//!
//! - ASSUMED, the former headline: [`sampling::Population::STATED`],
//!   Rayleigh σ = 21 km/s untruncated and Salpeter on 0.1–10 M☉ (our
//!   assumption; the paper gives no limits), with an aim point uniform in
//!   area within 1 kAU. Ejection rate 0.722% (2.75×), clean 0.527% (3.00×),
//!   messy share 27.0%, Table 2 30.9% / 1.39%, Table 3 81.8 / 17.3 / 1.0%,
//!   655 clean ejections with the resonance broken, N(<1 kAU) = 0.884,
//!   Γ = 1.81e-12 yr⁻¹ (2.95×). Its values are unchanged.
//! - INFERRED from those misses, before the repository was found:
//!   [`sampling::Population::CAPPED_1MSUN`], the same with the IMF cut at
//!   1 M☉. Rates 0.317% / 0.207% (1.21× / 1.17×), messy share 34.7%,
//!   Γ = 3.45e-13 (0.56×). The inference had the direction right — less
//!   M⋆/v than 0.1–10 M☉ — and the mechanism wrong: the repository cuts
//!   the IMF at 3 M☉ and removes the slow stars instead.
//! - [`sampling::Population::TABLE1_SPEED`]: the assumed population with
//!   the Rayleigh rescaled to Table 1's implied 50.6 km/s mean; ejection
//!   rate 0.278% (200,000 flybys) but it contradicts the stated σ.
//!
//! # Model and simplifications
//!
//! - Planet 9 ([`simulation`]) is a massless heliocentric tracer: exact
//!   Kepler drift plus the star's direct and indirect kick, adaptive step,
//!   through the exact Sun–star hyperbola. Planet 9's mass only enters
//!   through its a–e draw. Classifications are unchanged between step
//!   fractions 0.03 and 0.003.
//! - The known planets ([`planets`]) are integrated, whenever Planet 9 is
//!   ejected, as massive bodies with their mutual gravity (p9-core
//!   Wisdom–Holman map, 100 d step, refined near the star), from the DE440
//!   J2000 giants and the Horizons J2000 Pluto barycentre, and compared at
//!   the end of the run with the unperturbed run, as in the paper's
//!   rebound runs. Against Sun-only tracers this changes 5.7–8.0% of the
//!   clean/messy labels, in both directions; it is what makes the
//!   resonance test possible. Planet 9 does not act on the planets
//!   (5–20 M⊕ at hundreds of AU).
//! - The resonance is called broken when φ = 3λ_P − 2λ_N − ϖ_P comes within
//!   10° of 0° in the last 20 kyr. Because the paper reports no such
//!   cases, they are counted separately and kept clean, so the classes
//!   stay comparable with the published counts.
//! - The repository's tabulated mass and speed laws are drawn from their
//!   continuous forms; its once-per-output closest approaches are replaced
//!   by the true minima.
//! - The Eq. 6 cross section uses v_orb = √(GM☉/a₉) and v∞ = the sampled
//!   star speed; the Sun's final speed (Table 3 Solar/Hybrid split) is
//!   M⋆/(1+M⋆) |Δv_rel| in the Sun's initial rest frame.

pub mod analytic;
pub mod planets;
pub mod sampling;
pub mod simulation;

/// Local stellar number density n⋆ (AU⁻³), Sect. 2.1.
pub const N_STAR_AU3: f64 = 1.12e-17;
/// Age of the Solar System used for the rates (yr), Sect. 3.2 (t = 4.5 × 10⁹ yr).
pub const AGE_YR: f64 = 4.5e9;
/// Rayleigh parameter of the flyby speeds (km/s), Eq. 3 ("we take to be 21").
pub const RAYLEIGH_SIGMA_KMS: f64 = 21.0;
/// Salpeter (1955) IMF slope, dN/dM ∝ M^-2.35.
pub const SALPETER_SLOPE: f64 = 2.35;
/// IMF lower mass limit (M☉). Not stated in the paper; the repository uses
/// the same 0.1 (`p9Functions.py` line 171).
pub const IMF_M_MIN: f64 = 0.1;
/// IMF upper mass limit (M☉) of [`sampling::Population::STATED`]. The
/// paper names a Salpeter IMF without limits; 10 M☉ was our assumption.
pub const IMF_M_MAX_WIDE: f64 = 10.0;
/// IMF upper mass limit (M☉) of [`sampling::Population::CAPPED_1MSUN`].
/// INFERRED, not stated by the paper, and chosen after seeing the
/// statistics: a Salpeter IMF cut at ~1 M☉ would come close to the
/// published rates.
pub const IMF_M_MAX_CAPPED: f64 = 1.0;
/// Rayleigh σ (km/s) whose mean, σ√(π/2), is the 50.6 km/s that Table 1's
/// column implies through N = n⋆ π d² ⟨v⟩ t
/// ([`analytic::implied_speed_kms`]).
pub const TABLE1_RAYLEIGH_SIGMA_KMS: f64 = 40.37;
/// IMF upper mass limit (M☉) of [`sampling::Population::AUTHOR_CODE`]:
/// `np.linspace(0.1, 3, 10000)`, `p9Functions.py` line 171 of the first
/// author's repository (see the crate docs for the snapshot).
pub const IMF_M_MAX_AUTHOR_CODE: f64 = 3.0;
/// Lower and upper truncation of the Rayleigh speeds (km/s) of
/// [`sampling::Population::AUTHOR_CODE`]: `np.linspace(10, 140, 10000)`,
/// `p9Functions.py` line 180. The paper does not mention a truncation.
pub const SPEED_RANGE_AUTHOR_CODE_KMS: (f64, f64) = (10.0, 140.0);
/// Flybys are aimed within this distance of the Sun (AU), Sect. 2.2 step 3.
pub const B_MAX_AU: f64 = 1000.0;
/// The star is generated this far from the Sun (AU), Sect. 2.2 step 3.
pub const START_DISTANCE_AU: f64 = 5000.0;
/// Planet 9 coasts this long before the star appears (yr), step 3.
pub const P9_SETTLE_YR: f64 = 15_000.0;
/// The star is followed from 15 kyr to the 60 kyr end of the run (yr), steps 3–4.
pub const FLYBY_DURATION_YR: f64 = 45_000.0;
/// Run length (yr) passed by the repository's launcher (`scriptRunner`
/// line 14, `-t 15000`); the paper says 60,000 yr.
pub const SNAPSHOT_RUN_YR: f64 = 15_000.0;
/// The repository generates the star this fraction of the way through a
/// run (`p9Functions.py` line 349). With the paper's 60,000 yr this is the
/// paper's 15,000 yr; with the launcher's 15,000 yr it is 3,750 yr.
pub const STAR_SPAWN_FRACTION: f64 = 0.25;
/// Number of outputs per run passed by the repository's launcher
/// (`scriptRunner` line 14, `-ts 10000`).
pub const SNAPSHOT_OUTPUTS: usize = 10_000;
/// The repository's resonance test looks at these output indices
/// (`range(3501, 4000)`, `p9Functions.py` line 91), whatever the number of
/// outputs: with the launcher's 10,000 that is 35–40% of the way through
/// the run, 1,500–2,250 yr after the star appears.
pub const SNAPSHOT_RESONANCE_OUTPUTS: (usize, usize) = (3501, 4000);
/// The repository's resonance test fails when |φ| or the Pluto/Neptune
/// period ratio differs from the unperturbed run's by more than this
/// fraction at any of those outputs (`p9Functions.py` lines 92 and 95).
pub const SNAPSHOT_RESONANCE_TOLERANCE: f64 = 0.05;
/// Eccentricity change that makes an ejection messy, Sect. 2.2 / Table 3.
pub const DE_MESSY: f64 = 0.05;
/// The repository's criterion instead: a known planet is perturbed when
/// its final eccentricity is more than this fraction above or below the
/// unperturbed run's (`p9Functions.py` line 430).
pub const DE_RELATIVE_SNAPSHOT: f64 = 0.10;
/// Sun final speed separating Solar from Hybrid ejections (m/s), Table 3.
pub const SUN_KICK_MS: f64 = 200.0;
/// Semi-major axis used for the analytic cross section (AU), Sect. 3.2.
pub const ANALYTIC_A_AU: f64 = 500.0;
/// √2 − 1, the fractional speed increase that unbinds a circular orbit (Eq. 6).
pub const ROOT_TWO_MINUS_ONE: f64 = std::f64::consts::SQRT_2 - 1.0;
/// Pluto system barycentre at J2000 (JD 2451545.0 TDB), heliocentric,
/// ecliptic and equinox J2000, [x, y, z (AU), vx, vy, vz (AU/day)], from
/// JPL Horizons (target 9, centre 500@10, source DE441), the service the
/// paper took its initial conditions from. An osculating state is needed
/// for the 3:2 resonance test: Pluto placed from its J2000 *mean* elements
/// librates with ~150° amplitude instead of the true ~80°.
pub const PLUTO_J2000: [f64; 6] = [
    -9.875_352_229_923_58,
    -27.958_796_626_190_4,
    5.850_445_916_486_54,
    3.028_750_846_014_27e-3,
    -1.537_786_167_300_82e-3,
    -7.122_026_507_444_65e-4,
];

/// Number of random flybys in the paper's ensemble (Sect. 3.1).
pub const PAPER_N_RUNS: usize = 1_050_040;
/// Number of runs tallied in the repository's notebook (`dataParser.ipynb`,
/// cell 10 output): 850 clean ejections, 25,669 off resonance, 40,428 with
/// known planets perturbed or ejected, 958,038 with no effect.
pub const SNAPSHOT_N_RUNS: usize = 1_024_985;

/// When the star appears and when the run ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Schedule {
    /// The paper, Sect. 2.2 steps 3–4: the star is generated at 15,000 yr
    /// and the run ends at 60,000 yr.
    Paper,
    /// The repository's launcher: a [`SNAPSHOT_RUN_YR`] run with the star
    /// generated [`STAR_SPAWN_FRACTION`] of the way through, at 3,750 yr.
    Snapshot,
}

impl Schedule {
    /// Time before the star is generated (yr).
    pub const fn settle_yr(self) -> f64 {
        match self {
            Schedule::Paper => P9_SETTLE_YR,
            Schedule::Snapshot => STAR_SPAWN_FRACTION * SNAPSHOT_RUN_YR,
        }
    }
    /// Time from the star's generation to the end of the run (yr).
    pub const fn flyby_yr(self) -> f64 {
        match self {
            Schedule::Paper => FLYBY_DURATION_YR,
            Schedule::Snapshot => (1.0 - STAR_SPAWN_FRACTION) * SNAPSHOT_RUN_YR,
        }
    }
}
