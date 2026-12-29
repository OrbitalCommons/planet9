//! Reproduction of Chan (2023), "What if planet 9 has satellites?", ApJ 944,
//! 172 (arXiv:2301.13471).
//!
//! If Planet Nine is dark (a primordial black hole, say), it could still be
//! found through captured trans-Neptunian objects that its tides keep warm.
//! The paper estimates how many it captures (Sec. 2) and how brightly one of
//! them would glow at radio frequencies (Sec. 3).
//!
//! # Published numbers
//!
//! * Sec. 2: capture distance 8.2 AU (eq. 4) or 5.3 AU (eq. 5), capture volume
//!   2.5e5 AU^3 (eq. 6), scattered-disk volume 4.5e8 AU^3, 8.5e-5 objects of
//!   D >= 140 km per AU^3, about 20 captured.
//! * Sec. 3: Roche limit about 2e4 km; 13 K from sunlight (eq. 7); tidal
//!   heating 1.4e12 W (eq. 8) and 119 K (eq. 9); about 1e4 yr to warm from 10
//!   to 100 K; flux about 2 uJy at 300 GHz and 10 nJy at 20 GHz (eq. 10);
//!   eccentricity decay in about 0.6 Myr (eq. 11).
//!
//! # What reproduces
//!
//! Every number in the text, to its rounding. Differences and caveats:
//!
//! * Fig. 3 does not reproduce for two of its three radii. The legend's
//!   temperatures are right, but the 50 km and 200 km curves lie 6.4 and 4.1
//!   times below eq. (10).
//! * The fiducial satellite is above ALMA's quoted 1 uJy limit only beyond
//!   about 200 GHz; at 100 GHz it is at 0.25 uJy. Sec. 4 says "~1 uJy at
//!   100-300 GHz".
//! * The 20 captured objects become 3 to 141 over the quoted error of the size
//!   slope, q = 8.2 +/- 1.5.

pub mod capture;
pub mod reference;
pub mod tides;
