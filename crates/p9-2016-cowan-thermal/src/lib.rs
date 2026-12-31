//! Reproduction of Cowan, Holder & Kaib (2016), "Cosmologists in Search of
//! Planet Nine: the Case for CMB experiments" (arXiv:1602.05963).
//!
//! The paper's headline: a cold (~40 K) Planet Nine's spectral energy
//! distribution peaks in the far-IR/sub-mm, so millimetre CMB experiments and
//! far-IR surveys are well suited to detect it. Relative to representative
//! facility sensitivities the body is far brighter at mm wavelengths than in
//! the optical/near-IR, where it shines only by reflected sunlight.
//!
//! See [`sed`] for the blackbody SED, the Wien peak, the thermal/reflected
//! crossover wavelength, and band-by-band detection margins.

//! # The factor-of-2.52 discrepancy, traced
//!
//! Source: [Cowan, Holder & Kaib, arXiv:1602.05963v2](https://arxiv.org/pdf/1602.05963),
//! §2 and Eqs. (2)–(3). The paper scales **measured Neptune millimetre flux**,
//! not a uniform 40 K Planck surface. It quotes 25 Jy at 1 mm from Hildebrand
//! et al. (1985), uses Neptune's effective temperature 60 K, and normalizes
//! the planet radius to Neptune. The extrapolation is linear in temperature
//! and proportional to wavelength to the minus second power.
//!
//! Taking the rounded Neptune distance as 30 AU reconstructs the normalization:
//!
//! ```text
//! F(1 mm) = 25 Jy × (30/700)² × (40/60) = 0.0306122 Jy = 30.6122 mJy
//! F(2 mm) = F(1 mm)/4 = 7.6531 mJy
//! ```
//!
//! These agree with the paper's approximate 30 and 8 mJy to 2.0% and 4.3%.
//! The 30 AU reference is an explicit rounded distance, not a recovered
//! ephemeris for the old Neptune observation. Precision beyond a few percent
//! is not justified by these quoted inputs. [`flux_trace::neptune_scaled_mjy`]
//! starts from the measured 25 Jy, not from the paper's 30 mJy answer.
//!
//! Our previous comparison instead used a 10-Earth-mass mass-radius relation,
//! R = 21,287,581 m (3.341 Earth radii), and an exact unit-emissivity Planck
//! spectrum. With ν = c/(0.001 m), x = hν/(kT) = 0.359694 and
//! `Bν = 2hν³/[c²(exp(x)-1)]`, integrating over the apparent disk gives
//! `Fν = π(R/d)² Bν`. Here `Bν = 9.17758e-16 W/m²/Hz/sr`; at
//! d = 700 × 149597870700 m, the disk solid angle is `1.29824e-13 sr`:
//! their product is `1.19147e-28 W/m²/Hz`, or 11.9147 mJy using
//! `1 mJy = 1e-29 W/m²/Hz`. This is unchanged by the audit. The Neptune mean radius
//! 3.865 × 6371000 = 24,623,915 m gives 15.9421 mJy, still below 30.
//!
//! The full ratio closes multiplicatively, without tuning any input:
//!
//! | factor | value | meaning |
//! |---|---:|---|
//! | Neptune area / smaller-body area | 1.338017 | different radius |
//! | RJ / Planck at 40 K, 1 mm | 1.203498 | finite photon energy |
//! | measured Neptune RJ brightness T / 60 K | 1.595529 | empirical spectrum |
//! | rounded headline / reconstructed scaling | 0.980000 | 30 / 30.6122 |
//! | product | 2.517896 | 30 / 11.9147 |
//!
//! A 60 K Neptune-sized blackbody at 30 AU gives only 13.8651 Jy, not the
//! measured 25 Jy. Inverting that measurement gives RJ brightness temperature
//! 95.7317 K, or Planck brightness temperature 102.7578 K at 1 mm. Effective
//! temperature describes bolometric luminosity; spectral brightness need not
//! equal it. Cowan's extrapolation implicitly preserves Neptune's enhanced
//! mm brightness relative to its effective temperature. This does not require
//! a physical emissivity above one: dividing an empirical spectrum by a Planck
//! function at the **wrong brightness temperature** is not an emissivity.
//!
//! There is no missing π, factor of four, Jy conversion, or beam dilution in
//! our disk-integrated blackbody. RJ alone gives only 20.35%, not a factor 2.5.
//! Treating 300 GHz as exactly 1 mm rather than c/λ changes the Planck flux by
//! about 0.13%, also insufficient. The paper's equations are monochromatic
//! approximations, not bandpass integrals; there is no specified response curve
//! to integrate. Heliocentric versus geocentric distance near 700 AU is likewise
//! sub-percent. The error was comparing different radii and emission models
//! as though they were the same calculation, not an error in Planck's law or
//! the paper's arithmetic. The blackbody alternative is retained explicitly;
//! the empirical scaling is not an independently validated atmospheric model.
//!
//! Reproduce the entire numerical trace with
//! `cargo run --release -p p9-2016-cowan-thermal --example flux_trace`.

pub mod flux_trace;
pub mod sed;

pub use sed::P9Sed;
