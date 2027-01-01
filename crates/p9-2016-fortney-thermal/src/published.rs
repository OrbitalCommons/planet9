//! Labelled reference constants from Fortney et al. (2016), arXiv:1604.07424.
//!
//! These are the paper's stated values, kept as named constants so the model
//! outputs can be set beside them. They are not used as inputs, but the
//! internal luminosity in the crate root is calibrated to put 10 M⊕ mid-band,
//! so the crate's temperatures are not an independent test of these values.

/// Lower edge of the predicted effective-temperature band (K) at ~4.5 Gyr
/// (abstract). In Table 1 the low end is the 5 M⊕ models (T_eff 36.7 K for a
/// 3 M⊕ core with a 2 M⊕ envelope); the high end, 50.6 K, is a 20 M⊕ model.
pub const TEFF_MIN_K: f64 = 35.0;

/// Upper edge of the predicted effective-temperature band (K).
pub const TEFF_MAX_K: f64 = 50.0;

/// Lower edge of the mass range the paper explores (M⊕).
pub const MASS_MIN_EARTH: f64 = 5.0;

/// Upper edge of the mass range (M⊕).
pub const MASS_MAX_EARTH: f64 = 20.0;

/// The paper's qualitative detectability conclusion: at 3–5 µm (the WISE/
/// Spitzer near-IR bands) the thermal flux of a cold (~40 K) Planet Nine, while
/// "~20 orders of magnitude larger than blackbody expectations" once a realistic
/// methane-depleted atmosphere is allowed, is still tiny on the Wien tail
/// compared with the far-IR peak. The brightest emission is in the far-IR/mm.
pub const SED_PEAK_REGIME: &str = "far-infrared (tens of microns)";
