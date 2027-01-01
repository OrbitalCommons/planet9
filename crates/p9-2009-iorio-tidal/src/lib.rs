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
//! see `reports/numerics/iorio-tidal-polar-normalization.md`.
//!
//! ## Where the z-axis table comes from: the arXiv versions
//!
//! The four arXiv versions were read (v4 is the MNRAS text):
//!
//! | version | method | allowance as stated | Mars / Earth / Jupiter / 80 M_J / 0.5 M_sun / Sun (AU) |
//! |---|---|---|---|
//! | v1, 9 Apr 2009 | constant uniform acceleration, coefficient table | Table 1 | 250 / 750 / 13,500 / ... (a different calculation) |
//! | v2, 14 Apr 2009 | Hooke term alone, its eq. (12) | "the value of Table 1 for Mars" | 62 / 130 / 886 / 3,817 / 7,139 / 8,995 |
//! | v3, 17 May 2009 | Hooke term plus the directed term; eq. (20) and eq. (37) on the z axis | "the maximum value of the extra-precession of the perihelion of Mars, according to Table 1" | 70 / 147 / 1,006 / 4,336 / 8,113 / 10,222 |
//! | v4, 29 Jul 2009 | as v3 | as v3 | as v3 |
//!
//! Table 1 (Mars 0.0001 +/- 0.0005 arcsec/cy) is the same in every version.
//!
//! * **v2 reproduces from its own inputs.** The Hooke coefficient with the
//!   Mars uncertainty alone, 0.5 mas/cy, gives 61.7, 129.8, 885.9, 3817.0,
//!   7140.2 and 8996.1 AU, and 3735.8 and 3793.8 AU for the two further
//!   masses v2 quotes (75 M_J: 3,736; 0.075 M_sun: 3,793). All eight are
//!   within 1.3 AU.
//! * **v3 is v2 times one factor.** (v3 / v2)^3 is 1.464-1.468 on the rows
//!   printed to four or five figures (1.439 and 1.446 on the two-figure Mars
//!   and three-figure Earth rows, inside their rounding): every bound on K is
//!   1.47 times tighter, which under the Hooke term is an allowance of 0.341
//!   mas/cy (0.339 with the full force average). That is the "0.34" above.
//! * **Nothing v3 changed accounts for the factor.** The term added for X on
//!   the z axis, eq. (37), is proportional to sin^2 I = 0.001 and changes the
//!   coefficient by 0.06%. The reworded allowance goes the wrong way or not
//!   far enough: "maximum value" read as 0.1 + 0.5 = 0.6 mas/cy gives 0.94 of
//!   v2's distances, and the signed end 0.4 gives 1.08, against the 1.136
//!   printed. Evaluating eq. (37) with Mars' equatorial elements, with either
//!   sign of the cos 2w term and either relative sign of the two terms, was
//!   also tried outside the crate and gives nothing within 1% of the table.
//!
//! So the earlier paper-internal classification stands and is sharper: the
//! z-axis table of v3/v4 is the Hooke-only table of v2, which follows from
//! Table 1, multiplied by 1.136, and the multiplication is not derivable
//! from the equations and allowance v3 prints. Why the author's number
//! changed is not known; no code or notebook is public. The tests
//! `v2_table_follows_from_hooke_and_the_mars_uncertainty` and
//! `v3_table_is_the_v2_table_rescaled_and_no_stated_change_explains_it` pin
//! these statements.
//!
//! Two further differences:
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
