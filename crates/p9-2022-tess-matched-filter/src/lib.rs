//! Ganapathi (2022), Maximum Likelihood Systematic Effect Modeling and Matched
//! Filtering to Detect Trans-Neptunian Objects with TESS, arXiv:2209.09848v1,
//! https://arxiv.org/abs/2209.09848.
//!
//! Section 2 gives the approximate displacement law 4000/d(AU) pixels, hence
//! 80 pixels at 50 AU and 5 pixels at 800 AU. Table 1 gives nominal horizontal
//! shifts 46,75,94 pixels for Sedna, BP519,TG422 at 86.2,54.4,36.8 AU.
//! We retain that countermodel and its TG422 miss (108.6957 vs 94 pixels).
//! [`geometry`] instead projects public JPL TESS-centred sky endpoints through
//! the public Sector 5 detector WCS: horizontal shifts 46.5694, 75.5524,
//! 94.1508 pixels, all within one pixel of Table 1. Its two components also
//! agree with independently computed Astropy WCS results. See data/README.md
//! for exact metadata queries and the unpublished time-mask/local-WCS limits.
//! These are nominal track checks, not detections in actual image fluxes.
//! Section 3.2 Eq. (5) supplies the dot-product matched filter. A small CPU
//! synthetic trajectory bank checks its flux and trajectory recovery with
//! seeded Gaussian noise; its SNR is an analytic white-noise significance,
//! NOT the paper's spatial-local score normalization.
//! Not reproduced: real-TESS Table 1 significances, Fig.4 magnitude completeness,
//! the full Huber/scattered-light fit, or GPU runtime claims. No synthetic
//! result is presented as recovering an observed object or a limiting magnitude.
pub mod geometry;

use p9_core::constants::{GM_SUN, PC_AU};

pub fn paper_displacement_px(distance_au: f64) -> f64 {
    4000.0 / distance_au
}
/// Independent upper reflex estimate for 27 days / 21 arcsec pixels (section 2).
pub fn reflex_displacement_px(distance_au: f64) -> f64 {
    GM_SUN.sqrt() * 27.0 * PC_AU / (21.0 * distance_au)
}
/// Gaussian PRF sampled along a linear track, normalized to unit flux per frame.
pub fn template(frames: usize, width: usize, start: f64, shift: f64) -> Vec<f64> {
    assert!(frames > 1 && width > 0);
    let mut out = Vec::with_capacity(frames * width);
    for t in 0..frames {
        let center = start + shift * t as f64 / (frames - 1) as f64;
        let row: Vec<f64> = (0..width)
            .map(|x| (-0.5 * ((x as f64 - center) / 0.8).powi(2)).exp())
            .collect();
        let sum: f64 = row.iter().sum();
        assert!(sum > 0.0);
        out.extend(row.iter().map(|x| x / sum));
    }
    out
}
/// Maximum-likelihood flux and white-noise SNR for a fixed template.
pub fn matched_flux(data: &[f64], filter: &[f64], noise_sigma: f64) -> (f64, f64) {
    assert_eq!(data.len(), filter.len());
    assert!(noise_sigma > 0.0);
    let dot: f64 = data.iter().zip(filter).map(|(d, f)| d * f).sum();
    let norm: f64 = filter.iter().map(|f| f * f).sum();
    assert!(norm > 0.0);
    (dot / norm, dot / (noise_sigma * norm.sqrt()))
}
