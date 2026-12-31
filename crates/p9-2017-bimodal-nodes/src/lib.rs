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
//!
//! # The comet sample
//!
//! The paper's comets are JPL's list "as of 2017 June 5", which it does not
//! tabulate. [`comets`] uses JPL's bulk comet element file as captured by the
//! Wayback Machine on 2017 February 2 (123 days earlier; the only other 2017
//! capture is 156 days later) and reduced to the rows with e < 1. Nothing
//! else was taken from any outside source; the code is ours. From the
//! February capture, with the November one in brackets:
//!
//! | quantity | published | ours |
//! |---|---|---|
//! | comets with a < 1 000 au (Section 2) | 1 120 | 1 103 (1 130) |
//! | comets with a > 150 au, e < 1 (Section 4) | 389 | 386 (398) |
//! | Fig. 1 top: n, IQR | 1 716, 2.91 au | 1 690, 2.917 au (1 729, 2.901 au) |
//! | Fig. 1 bottom: n, IQR | 1 002, 2.33 au | 986, 2.336 au (1 009, 2.326 au) |
//! | Fig. 1 bars, largest difference | | 9 of 174 (top), 3 of 163 (bottom) |
//! | Fig. 1 bimodality (Section 2) | > 8σ | 8.2σ (8.8σ) |
//! | Fig. 5, 350 au bin over 550 au | about 3.7σ | 3.75σ |
//! | Fig. 5, 150 au bin over 250 au | over 4σ | 3.61σ |
//! | Fig. 5: n, IQR | 118, 244.5 au | 427, 81 au |
//!
//! The published count lies between the two captures in every row of the
//! first four, so those differences are the catalogue's growth. The last two
//! rows are misses:
//!
//! - **"over 4σ"**: our bars at 150 and 250 au are 30 and 13 where the paper's
//!   are 31 and 12. Both captures give the same bars, so the date does not
//!   explain it; one object sits on the other side of 200 au in the paper.
//! - **Fig. 5 sample**: the selection as written gives 427 objects, 330 of
//!   them inside 100 au where the paper has 37. The paper applies a cut on
//!   the comets it does not state. Beyond 100 au every bar is within one
//!   object of the published one.
//!
//! Two inputs to the Fig. 1 comparison are read off the paper's figure
//! rather than its text (the bars, and that only nodes inside 6 au are
//! counted), and "> 8σ" is compared under our reading of which bins it
//! refers to; see [`comets`].
//!
//! # Not reproduced
//!
//! - The comets of Fig. 4 (inclination against nodal distance) are not
//!   compared: the paper gives no number for them.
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
pub mod comets;
pub mod nodes;
pub mod tables;
