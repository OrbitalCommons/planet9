//! Reproduction of Horner & Evans (2002), "Biases in Cometary Catalogues and
//! Planet X", MNRAS 335, 641 (arXiv:astro-ph/0205150).
//!
//! The paper tests two claims that the aphelia of long-period comets line up
//! along a great circle because of an unseen planet in the Oort Cloud.
//!
//! Published numbers reproduced here:
//!
//! - Table 2: first-harmonic amplitude `R` in ecliptic longitude and its chance
//!   probability `exp(-R^2 N / 4)`: 0.011 (136 northern aphelia), 0.080 (194
//!   southern), 0.004 (all 330).
//! - Sec. 4.1, Murray (1999): 13 of 13 aphelia within 30 degrees of some great
//!   circle, probability ~6e-4; 14 of 14 within 45 degrees, ~0.044.
//! - Sec. 4.2, Matese et al. (1999): a band covering a sixth of the sky, at any
//!   orientation, holding at least 33 of 88 comets (~1.4e-2), 28 of 83
//!   (~8.2e-2) or 24 of 51 (~1.5e-3).
//! - Sec. 4.2, integration: a 3 Jupiter-mass planet on a circular orbit at
//!   25000 au brings 19 of the clones in its plane, and none of those out of
//!   it, inside 5 au in 30 Myr; hence a parent population of ~3e9 comets.
//!
//! Table 2, the 24-of-51 probability and the in-plane/out-of-plane contrast
//! reproduce. Murray's two probabilities do not, and the other two of Matese et
//! al.'s are off by a factor of two; `tests/headline.rs` gives the ratios.
//! Not reproduced: the discovery-probability model of Sec. 3, whose results are
//! contour plots, and the GAIA forecast of ~1000 comets.

pub mod bands;
pub mod catalogue;
pub mod clones;
pub mod isotropy;
