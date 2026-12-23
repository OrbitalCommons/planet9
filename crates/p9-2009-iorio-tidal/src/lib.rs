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
