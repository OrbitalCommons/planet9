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
//! # Headline numbers (published → ours, ratio ours/published)
//!
//! Model outputs (simulation, 1,050,040 flybys, our seed):
//! - Ejection rate 0.262% (Sect. 3.1) → 0.728%, ratio 2.78. NOT reproduced.
//! - Clean ejection rate 0.176% (Sect. 3.1) → 0.530%, ratio 3.01. NOT reproduced.
//! - Messy share of ejections 32.9% (abstract, Sect. 3.1) → 27.3%, ratio 0.83.
//! - Messy ejections closer to Sun than to P9 98.5%, beyond 200 AU of P9
//!   91.5% (Sect. 3.2) → 96.0%, 86.2%.
//! - Clean subtypes P9 / Solar / Hybrid 59.4 / 32.3 / 8.4% (Table 3)
//!   → 80.3 / 18.7 / 1.0%.
//! - Flybys through the cross section that eject cleanly 22.3% (Table 2)
//!   → 31.0%.
//! - Lifetime clean / any ejection probability 0.297% / 0.444% (Eq. 4,
//!   abstract) → 0.468% / 0.644% with our own N(<1 kAU) (ratios 1.58, 1.45).
//!
//! Model outputs (closed form, averaged over the same IMF and speeds):
//! - Expected flybys within 50 / 500 / 1000 / 5000 AU: 0.00423 / 0.423 /
//!   1.69 / 42.3 (Table 1) → 0.0024 / 0.222 / 0.884 / 22.0 (ratio 0.52–0.57).
//!   The paper's column scales as d², implying ⟨v⟩ ≈ 50.6 km/s; the mean of
//!   its own σ = 21 km/s Rayleigh distribution is 26.3 km/s.
//! - Cross-section rate Γ ≈ 6.12e-13 yr⁻¹ at a = 500 AU and P ≈ 0.275%
//!   (Sect. 3.2, Eq. 10) → 1.81e-12 yr⁻¹ and 0.81% (ratio 2.95); Γ ∝ ⟨M⋆²⟩.
//!
//! Bookkeeping checks (the paper's own arithmetic, asserted separately):
//! Eq. 9 on Table 1's N column returns its P column, and on Γ = 6.12e-13
//! returns 0.275%.
//!
//! The paper's conclusion — a post-cluster flyby ejects Planet 9 with
//! probability well under 1% — reproduces; the individual rates do not.
//!
//! # Model and simplifications
//!
//! - Restricted problem ([`simulation`]): the Sun–star relative orbit is the
//!   exact Kepler hyperbola; Planet 9 and the known planets are massless
//!   heliocentric tracers (exact Kepler drift + star direct/indirect kick,
//!   adaptive step). Planet 9's mass only enters through its a–e draw.
//!   Classifications are unchanged between step fractions 0.03 and 0.003.
//! - The known planets (DE440 J2000 giants, JPL mean-element Pluto) are
//!   integrated only when Planet 9 is ejected, Sun-only, without mutual
//!   interactions; the Pluto–Neptune resonance test is not modelled (the
//!   paper found no messy case caused by it alone, Sect. 3.1).
//! - The IMF mass limits are not stated; we use Salpeter on 0.1–10 M☉
//!   ([`IMF_M_MIN`], [`IMF_M_MAX`]). Stars above 1 M☉ (≈4% of draws) cause
//!   more than half of our ejections, which is the main suspected cause of
//!   the rate misses. The sampled speed is taken at 5,000 AU; trajectories
//!   are isotropic with a straight-line aim point uniform in area within
//!   1 kAU; Planet 9's node (not given) is uniform, and it coasts 15 kyr
//!   from a uniform true longitude before the star appears (step 3).
//! - The Eq. 6 cross section uses v_orb = √(GM☉/a₉) and v∞ = the sampled
//!   star speed; the Sun's final speed (Table 3 Solar/Hybrid split) is
//!   M⋆/(1+M⋆) |Δv_rel| in the Sun's initial rest frame.

pub mod analytic;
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
/// IMF lower mass limit (M☉). Not stated in the paper; our choice.
pub const IMF_M_MIN: f64 = 0.1;
/// IMF upper mass limit (M☉). Not stated in the paper; our choice.
pub const IMF_M_MAX: f64 = 10.0;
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
/// Pluto's J2000 mean elements [a (AU), e, i, Ω, ω, M (deg)], ecliptic J2000,
/// from the JPL SSD "Approximate Positions of the Planets" table
/// (Standish; a = 39.48211675, e = 0.24882730, I = 17.14001206°,
/// L = 238.92903833°, ϖ = 224.06891629°, Ω = 110.30393684°), with
/// ω = ϖ − Ω and M = L − ϖ.
pub const PLUTO_J2000: [f64; 6] = [
    39.482_116_75,
    0.248_827_30,
    17.140_012_06,
    110.303_936_84,
    113.764_979_45,
    14.860_122_04,
];

/// Number of random flybys in the paper's ensemble (Sect. 3.1).
pub const PAPER_N_RUNS: usize = 1_050_040;
