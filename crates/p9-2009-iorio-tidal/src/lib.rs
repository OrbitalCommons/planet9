//! Reproduction of Iorio (2009), "Constraints on planet X/Nemesis from Solar
//! System's inner dynamics", MNRAS 400, 346 (arXiv:0904.1562).
//!
//! A distant body X, fixed on the sky during one revolution of an inner
//! planet, perturbs it with the tidal acceleration of eq. (5),
//!
//! ```text
//!   A = -K r + 3 K (r . n_X) n_X,     K = G M_X / r_X^3.
//! ```
//!
//! The averaged perihelion precession is proportional to K, with a coefficient
//! that depends on the direction of X. Requiring it to fit inside the
//! correction to Mars' perihelion precession allowed by the EPM ephemerides
//! bounds K from above, and so r_X from below for any assumed mass.
//!
//! # Published numbers
//!
//! * Table 1: allowed extra precession of Mars, 0.1 +/- 0.5 mas/cy.
//! * Table 2: minimum distance along the z axis, 70 AU (Mars mass), 147 AU
//!   (Earth), 1006 AU (Jupiter), 4336 AU (80 Jupiters), 8113 AU (half a solar
//!   mass) and 10222 AU (Sun).
//! * Abstract and Sec. 3: the bound rises to 85, 175, 1200, 5170, 9524 and
//!   12000 AU; for the Mars mass this happens in the ecliptic at longitudes of
//!   about 0, 60, 150, 250 and 345 deg.
//! * Table 3: the weaker pulsar-timing limit, 1.4, 3.9, 68.6 and 2224 AU for
//!   the masses of Mars, Earth, Jupiter and the Sun.
//!
//! # What reproduces
//!
//! The upper ends of all six ranges come out within 2% when the allowed
//! precession is the full signed interval -0.4 to +0.6 mas/cy. The bound peaks
//! at four ecliptic longitudes 90 deg apart (66, 156, 246, 336), within 9 deg
//! of four of the five the paper lists; there is no separate peak at 0 deg.
//! The z-axis values come out 5% low, because
//! Table 2 corresponds to an allowance of 0.34 mas/cy rather than 0.4; the
//! paper does not state the number it used. A literal evaluation of its printed
//! Eqs. (20)+(37) gives 139.849 AU for Earth with 0.4 mas/cy, versus 147 AU
//! in Table 2; using the uncertainty alone (0.5) gives 129.824 AU, and the
//! maximum unsigned allowance (0.6) gives 122.169 AU. Thus neither the printed
//! sign in Eq. (37) nor these uncertainty conventions closes the gap. The
//! physical force average remains 139.620 AU. All six table rows imply
//! 0.339–0.343 mas/cy, which is not printed. This establishes an internal
//! normalization inconsistency, but not the historical cause in the author's
//! unavailable calculation. No allowance is fitted to Table 2. Reproduce with
//! `cargo run --release -p p9-2009-iorio-tidal --example polar_normalization`;
//! see `reports/numerics/iorio-tidal-polar-normalization.md`. Two further differences:
//!
//! * The paper's floor of about 20 AU "for a few positions" is not a property
//!   of the model. The precession coefficient changes sign across the sky, so
//!   it vanishes along closed curves where Mars' perihelion gives no bound at
//!   all; the smallest distance found depends only on how finely the sky is
//!   sampled.
//! * Direct averaging gives `1 - (5/3) cos 2w` in eq. (37), not `1 +`. The term
//!   is proportional to sin^2 I and moves the distances by less than 0.2%.

pub mod bounds;
pub mod precession;
pub mod reference;
