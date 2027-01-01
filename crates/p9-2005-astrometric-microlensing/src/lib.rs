//! Reproduction of Gaudi & Bloom (2005), "Astrometric Microlensing Constraints
//! on a Massive Body in the Outer Solar System with Gaia", ApJ 635, 711
//! (arXiv:astro-ph/0506426).
//!
//! A distant planet's yearly parallax sweeps it past background stars, and its
//! gravity shifts their positions. The paper estimates how well Gaia could
//! detect that from the summed signal-to-noise ratio (S/N) of all the stars.
//!
//! # Published numbers
//!
//! * Eq. 6: S/N = (10 uas / sqrt(2) sigma) (M / M_earth) (D / 1000 AU)^-1
//!   (Sigma / 1e-3 arcsec^-2)^(1/2) (N / 40)^(1/2) (1 + sin beta) when at least
//!   one star is expected within the parallax radius, and lower by
//!   (Sigma pi Pi^2)^(1/2) otherwise.
//! * Abstract: a Jupiter-mass object at 2000 AU is detectable over the whole
//!   sky above 5 sigma.
//! * Eq. 9: the least mass detectable at 5 sigma over 10%, 50% and 100% of the
//!   sky is (290, 490, 750) M_earth (D / 10^4 AU), times D / D_b beyond the
//!   break distances D_b = (4470, 1550, 780) AU.
//! * Sec. 3.1 and Fig. 2: 3000 M_earth at 10^4 AU gives a total S/N of 94.4
//!   near the bulge, 16.5 near the anticentre and 1.4 near the pole.
//!
//! # What reproduces
//!
//! * Simulating Eq. 5 gives the 1/D, sqrt(Sigma) and sqrt(N) scalings of Eq. 6
//!   within 20% when many stars are in reach.
//! * It does not give Eq. 6's size or its latitude factor. The median S/N is
//!   0.55 of Eq. 6 on the ecliptic and 0.29 at its pole, because the simulated
//!   value hardly changes with latitude. With few stars in reach it is 0.18.
//!   The cause is not known.
//! * Eq. 9 gives a Jupiter mass at 2000 AU an S/N of 4.1 over the whole sky, a
//!   little short of the abstract's 5, and agrees with Fig. 2 near the pole.
//! * For Fig. 2, star counts rising as 10^(slope V) replace the paper's Galaxy
//!   model. Slopes of 0.2 to 0.4 in Eq. 6 span the published bulge and
//!   anticentre values, but give at most half the one near the pole.
//!
//! The sky fractions behind Eq. 9 need the Galaxy model and are not derived
//! here; Eq. 9 is checked only against the paper's other numbers.

pub mod gaia;
pub mod lens;
pub mod reach;
