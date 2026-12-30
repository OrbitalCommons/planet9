//! Reproduction of C. de la Fuente Marcos & R. de la Fuente Marcos (2017),
//! "Evidence for a possible bimodal distribution of the nodal distances of the
//! extreme trans-Neptunian objects: avoiding a trans-Plutonian planet or just
//! plain bias?", MNRAS 471, L61 (arXiv:1706.06981).
//!
//! # What the paper does
//!
//! It computes the heliocentric and barycentric distances of the ascending
//! and descending nodes of the 22 ETNOs (a > 150 au, q > 30 au; Table 1) and
//! of the 24 extreme Centaurs (a > 150 au, q < 30 au; Table 2) with
//! Equation (1), r_n = a(1 − e²)/(1 ± e cos ω), and 1σ errors from 2 500
//! Monte Carlo instances of (a, e, ω) (Section 3). Plotting inclination
//! against nodal distance (Figs 3, 4) it finds nodes avoiding (200, 250) au
//! and reads that gap, by analogy with Jupiter's comets, as the 3:2 or 2:1
//! resonance of a planet at about 300 or 360 au (Section 5).
//!
//! # Headline numbers reproduced
//!
//! - **Table 1 and Table 2 nodal distances** (all 44 ETNO nodes in each frame
//!   and all 48 Centaur nodes): the published central values are Equation (1)
//!   at the nominal elements, and the published 1σ come from the Monte Carlo
//!   of Section 3 (Gaussian a, e, ω; 2 500 draws; no clipping).
//!   [`nodes::nodal_distances`], [`nodes::monte_carlo_nodes`].
//! - **Section 3**: "the only examples of ETNOs with ascending nodes beyond
//!   200 au correspond to the most uncertain orbits" (2003 SS422, 2014 FE72).
//! - **Section 5**: "41 objects (20 ETNOs and 21 extreme Centaurs)" after
//!   removing orbits with σ_a/a > 50 % (Section 4 lists the five removed).
//! - **Section 5**: a 3:2 resonance avoided by nodes in (200, 250) au puts the
//!   planet "close to 300 au", a 2:1 "nearly 360 au".
//!   [`analysis::planet_for_interior_resonance`] uses
//!   `p9_core::analysis::resonance::resonance_semi_major_axis`.
//! - **Fig. 5 caption**: IQR = 244.5 au, n = 118 with the Freedman–Diaconis
//!   rule of Section 2 gives the 100 au bins centred on 150, 250, 350 and
//!   550 au that Section 5 compares.
//!
//! # Not reproduced
//!
//! - Fig. 1 (1 120 comets with a < 1 000 au) and the comet part of Figs 4–5,
//!   with the "> 8σ", "over 4σ" and "about 3.7σ" bin significances: they need
//!   the 2017 June 5 JPL SBDB comet list, which the paper does not tabulate.
//! - No dynamical model of the putative planet is run; the paper has none
//!   either. The 300–400 au claim is the resonance arithmetic above.
//!
//! # Findings
//!
//! - The σ_a/a > 50 % rule, applied literally to Table 1, also removes
//!   2013 FS28 (98.78/196.70 = 50.2 %), giving 19 + 21 = 40 objects, not 41.
//!   The paper's own list of removed objects gives 20 + 21 = 41.
//! - The paper switches the '+'/'−' labels for retrograde orbits (Section 2);
//!   Table 2 follows that convention and so does [`nodes::nodal_distances`].
//!   In the standard convention the ascending node is always at true anomaly
//!   −ω, so for i > 90° Table 2's r+ is the geometric descending node.
//! - For the five orbits with σ_a/a > 50 % the Monte Carlo is heavy-tailed
//!   (e can exceed 1); its mean and σ depend on the seed and are not compared.

pub mod analysis;
pub mod nodes;
pub mod tables;
