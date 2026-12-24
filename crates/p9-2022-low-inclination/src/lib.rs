//! Reproduction of Chen, Eduardo, Muñoz-Gutiérrez, Wang, Lehner & Chang
//! (2022), "A low-inclination neutral Trans-Neptunian Object in a extreme
//! orbit" (arXiv:2209.13089).
//!
//! The paper measures the colour of 2016 SD106 (g − r = 0.45 ± 0.05,
//! g − i = 0.72 ± 0.06: the bluest known SDO/DO), fits its orbit from eight
//! oppositions (§2: a = 354.23 ± 0.49 au, e = 0.87973 ± 0.00014,
//! i = 4.8080°, Ω = 219.494°, ω = 163.032°, perihelion JD 2464675.363), and
//! integrates 1000 clones for 1 Gyr with the four giant planets (§3,
//! MERCURY, 180 d step, 10,000 au ejection). It then runs plutinos,
//! twotinos and Haumea-family particles for 1 Gyr with and without the
//! Brown & Batygin (2021) planet (a = 380 au, e = 0.21, i = 16°, ω = 150°,
//! Ω = 100°, 6.2 M⊕).
//!
//! # Headline numbers and where they are
//!
//! | quantity | published | where | ours |
//! |---|---|---|---|
//! | perihelion q | 42.6 au | abstract, Table 1 (42.65) | 42.60 au |
//! | longitude of perihelion ϖ | ∼22° | §3 | 22.53° |
//! | Δϖ to the HP | "within the predicted cluster" | §3 | 132.5° (anti-aligned half) |
//! | size at p = 0.51 | ∼80 km | §2 | 81.2 km (H = 6.8, Table 1) |
//! | size at p = 0.05 | ∼250 km | §2 | 259.4 km |
//! | nearest MMRs | 1:40 ∼351 au, 1:41 ∼357 au | §4 | 351.70, 357.54 au |
//! | ecliptic i range | 4°–7° | §3 | 4.01°–7.17° (secular geometry) |
//! | i oscillation period | ∼100 Myr | §3 | NOT reproduced: 262 Myr N-body over 320 Myr (ratio 2.6); 498 Myr quadrupole |
//! | clone survival | all, 1 Gyr | §3, abstract | all, 1 Myr (default) |
//! | perihelion change | ∆q < 1 au | §3, Fig. 2 | 0.02 au over 1 Myr; 0.18 au over 320 Myr (ignored test) |
//! | clones with a < 1000 au at 1 Gyr | 91.7% | §3 | not run (1 Gyr x 1000 clones) |
//!
//! # Model
//!
//! - [`orbit`]: the published elements; q = a(1 − e); ϖ = Ω + ω; Δϖ to
//!   `P9Params::mcmc_2021` (the same planet the paper used); D = 1329 km
//!   /√p · 10^(−H/5); the resonances come from
//!   `p9_core::analysis::resonance::resonance_semi_major_axis`.
//! - [`secular`]: the giant planets as a ring about their invariable plane
//!   (pole from `p9_core::integrator::whm::total_angular_momentum` of the
//!   J2000 planets, 1.58° from the ecliptic pole). 2016 SD106's orbit normal
//!   is 5.59° from that pole, so as it precesses its ecliptic inclination
//!   sweeps 5.59° ∓ 1.58° = 4.0°–7.2°: this is the paper's "between 4° and
//!   7°". The quadrupole precession period is 498 Myr.
//! - [`clones`]: WHM (p9-core) integration of Gaussian clones with the four
//!   giant planets at the paper's 180 d step, recording barycentric
//!   elements and the node angle about the invariable pole.
//!
//! # Misses and simplifications
//!
//! - **Inclination period.** The paper says ∼100 Myr. The quadrupole ring
//!   gives 498 Myr (ratio 5.0). The N-body precession of the nominal orbit
//!   is faster than the quadrupole (Neptune at q/a_N ≈ 1.4 is not a distant
//!   ring): a 1 Myr fit gives ~300 Myr and the `#[ignore]` 320 Myr run gives
//!   262 Myr (ratio 2.6), with ecliptic i 4.33°–7.74°, Δq = 0.18 au and a
//!   diffusing 354 → 305 au. We cannot tell from the text how ∼100 Myr was
//!   read off; Fig. 2 shows only three snapshots.
//! - Clones: independent Gaussians on the quoted 1σ, truncated at 3σ (the
//!   orbfit covariance is not published). The elements are taken as
//!   barycentric osculating at J2000 (the paper gives no epoch).
//! - Not attempted: the colours and spectral gradients (photometry), and the
//!   plutino/twotino/Haumea-family runs with and without the planet (Figs.
//!   3–4 are heat maps without quoted numbers beyond "over 85%" staying
//!   within ±0.7 au, and need the Petit et al. 2011 L7 model particles).

pub mod clones;
pub mod orbit;
pub mod secular;
