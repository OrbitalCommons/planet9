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
//! # Headline numbers: the stated population
//!
//! Published → ours with [`sampling::Population::STATED`] (Rayleigh
//! σ = 21 km/s as stated; Salpeter, whose limits the paper does not give,
//! on 0.1–10 M☉). Simulation, 1,050,040 flybys (our seed); "miss" means
//! outside the 3σ counting tolerance of the two samples.
//! - Ejection rate 0.262% (Sect. 3.1) → 0.722%, ratio 2.75. Miss.
//! - Clean ejection rate 0.176% (Sect. 3.1) → 0.527%, ratio 3.00. Miss.
//! - Messy share 32.9% (abstract) → 27.0%, ratio 0.82. Miss.
//! - Messy closer to the Sun than to P9 98.5% → 96.4%; beyond 200 AU of P9
//!   91.5% → 87.4% (Sect. 3.2). Both miss narrowly.
//! - Clean, both sunward and beyond 200 AU 31.9% → 43.1% (Sect. 3.2). Miss.
//! - Table 2: cross-section flybys ending in clean ejection 22.3% → 30.9%;
//!   flybys through the cross section 0.47% → 1.39% of all. Miss.
//! - Table 3: P9 / Solar / Hybrid 59.4 / 32.3 / 8.4% → 81.8 / 17.3 / 1.0%.
//!   Miss; the split also hangs on which speeds enter Eq. 6 (not stated).
//! - Resonance: the paper found no ejection whose only damage was a broken
//!   Pluto–Neptune 3:2 resonance; we find 655 (11.8% of clean ejections).
//! - Eq. 4: 0.297% / 0.444% → 0.891% / 1.220% with the paper's
//!   N(<1 kAU) = 1.69; 0.466% / 0.638% with ours (0.88).
//!
//! Closed form:
//! - Table 1, N within 50 / 500 / 1000 / 5000 AU: 0.00423 / 0.423 / 1.69 /
//!   42.3 → 0.0024 / 0.222 / 0.884 / 22.0 (ratio 0.52–0.57). Miss; the
//!   column is reproduced to 0.3% by N = n⋆ π d² v t at v = 50.6 km/s.
//! - Γ = 6.12e-13 yr⁻¹, P = 0.275% (Eq. 10) → 1.81e-12 yr⁻¹ (2.95), 0.81%.
//!   Miss; a single 50.6 km/s speed with the same IMF gives 5.97e-13.
//!
//! Bookkeeping checks (the paper's own arithmetic, asserted separately):
//! Eq. 9 on Table 1's N column returns its P column, and on Γ = 6.12e-13
//! returns 0.275%.
//!
//! The paper's conclusion — a post-cluster flyby is very unlikely to have
//! ejected Planet 9 — holds, but its individual rates do not reproduce
//! from the population it states.
//!
//! # Inference: what population the paper's numbers imply
//!
//! Everything in this section is INFERRED, not stated by the paper, and
//! chosen after seeing the statistics above. The paper gives the speed
//! law (Rayleigh, σ = 21 km/s, Eq. 3, "modeled after" Skuljan et al. 1999,
//! which itself gives no speed distribution) and "the Salpeter IMF", with
//! no mass limits. Its cited density source (Mamajek's star-density memo,
//! 0.0984 pc⁻³ = 1.12e-17 AU⁻³) gives no speeds or masses.
//!
//! - The stated population carries too much M⋆/v: two statistics that do
//!   not depend on the dynamics — the share of flybys through the Eq. 6
//!   cross section and every 100 AU bin of Fig. 3 — are 2.5–3× high like
//!   the rate. Full N-body planets change nothing here.
//! - IMF cut at ~1 M☉ ([`sampling::Population::CAPPED_1MSUN`], everything
//!   else as stated): would bring the rates to 1.21× / 1.17× (0.317% /
//!   0.207%; still misses) and reproduce, within 3σ, the published ratios
//!   that do not depend on the overall normalisation — messy share 34.7%,
//!   messy sunward 98.3%, clean sunward-and-far 32.2%, Table 2 success
//!   22.9% — and Fig. 5's range of messy closest approaches (95% within
//!   ~110 AU of the Sun here; read off the figure, ≲ 140 AU there; 220 AU
//!   for the stated population). Still missing: messy beyond 200 AU
//!   86.3%, cross-section share 0.69%, Table 3 76.3 / 21.1 / 2.6%,
//!   Γ 3.45e-13 (0.56×). With a 0.08 M☉ floor instead of 0.1 the rate is
//!   0.8×; we do not tune between the two.
//! - Speed: Table 1 implies one speed, 50.6 km/s, not the 26.3 km/s mean
//!   of Eq. 3. Rescaling the Rayleigh to that mean
//!   ([`sampling::Population::TABLE1_SPEED`]) gives an ejection rate of
//!   0.278% (200,000 flybys) but a messy share of 28% and 45%
//!   sunward-and-far, and it contradicts the stated σ. Maxwellian (ν = 3)
//!   or flux-weighted speeds from σ = 21 give 1.4× the rate, a
//!   three-component Rayleigh 0.4×.
//!
//! So the paper's simulation probably used a population with about a third
//! of the stated one's heavy, slow tail, most simply a Salpeter IMF that
//! stops near 1 M☉, and its Table 1 and Eq. 10 were probably evaluated at
//! a single speed near 50 km/s. Neither is in the text.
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
//!   60 kyr with the unperturbed run, as in the paper's rebound runs.
//!   Against Sun-only tracers this changes 6.5% of the clean/messy labels,
//!   in both directions, and leaves the messy share unchanged; it is what
//!   makes the resonance test possible. Planet 9 does not act on the
//!   planets (5–20 M⊕ at hundreds of AU).
//! - The resonance is called broken when φ = 3λ_P − 2λ_N − ϖ_P comes within
//!   10° of 0° in the last 20 kyr. Because the paper reports no such
//!   cases, they are counted separately and kept clean, so the classes
//!   stay comparable with the published counts.
//! - The sampled speed is taken at 5,000 AU; trajectories are isotropic
//!   with a straight-line aim point uniform in area within 1 kAU; Planet
//!   9's node (not given) is uniform, and it coasts 15 kyr from a uniform
//!   true longitude before the star appears (step 3).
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
/// IMF lower mass limit (M☉). Not stated in the paper; the usual floor.
pub const IMF_M_MIN: f64 = 0.1;
/// IMF upper mass limit (M☉) of the headline [`sampling::Population::STATED`].
/// The paper names a Salpeter IMF without limits; 10 M☉ is our assumption.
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
/// Flybys are aimed within this distance of the Sun (AU), Sect. 2.2 step 3.
pub const B_MAX_AU: f64 = 1000.0;
/// The star is generated this far from the Sun (AU), Sect. 2.2 step 3.
pub const START_DISTANCE_AU: f64 = 5000.0;
/// Planet 9 coasts this long before the star appears (yr), step 3.
pub const P9_SETTLE_YR: f64 = 15_000.0;
/// The star is followed from 15 kyr to the 60 kyr end of the run (yr), steps 3–4.
pub const FLYBY_DURATION_YR: f64 = 45_000.0;
/// Eccentricity change that makes an ejection messy, Sect. 2.2 / Table 3.
pub const DE_MESSY: f64 = 0.05;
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
