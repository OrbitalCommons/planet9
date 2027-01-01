//! Film export for `p9-2025-stacking`: the numbers its scene and ledger entry draw.

use p9_2025_stacking::metadata::{STACK_THRESHOLD, forecast};
use p9_2025_stacking::published::{
    RUBIN_ONE_NIGHT_DEPTH, TRIAL_ORBITS_ORDER, ZTF_BASELINE_YEARS, ZTF_SINGLE_DEPTH,
};
use p9_2025_stacking::significance::{
    asymptotic_threshold_sigma, look_elsewhere_threshold_sigma, net_depth_gain_mag,
    trials_penalty_mag,
};
use p9_core::analysis::stacking::matched_filter::{
    frames_to_reach_depth, stack_depth_gain_mag, stacked_limiting_mag,
};
use p9_core::analysis::stacking::orbit_metric::{
    n_trial_orbits, rate_resolution, snr_retained_exact, snr_retained_quadratic,
};
use p9_core::constants::YEAR_DAYS;
use serde_json::{Value, json};

/// Images stacked per field: "thousands of images over six years".
const STACK_FRAMES: usize = 2000;
/// Point-spread function width (1 sigma, arcsec) and the span of sky rates
/// searched (arcsec/day) for the trial-orbit count.
const PSF_ARCSEC: f64 = 1.0;
const RATE_RANGE: f64 = 40.0;
/// Fraction of the stacked signal a trial orbit must retain.
const SNR_TOLERANCE: f64 = 0.9;
/// Single-trial threshold the trials penalty is measured against, and the
/// threshold the paper quotes for Planet Nine candidates.
const BASELINE_SIGMA: f64 = 5.0;
/// Global false-alarm probability held fixed over the whole search.
const GLOBAL_ALPHA: f64 = 0.01;
/// Rubin single-exposure depth the paper compares the stack with.
const RUBIN_SINGLE_DEPTH: f64 = 24.5;
/// Geringer-Sameth et al. (2025), Fig. 6: share of the reference population
/// already ruled out, and the share ZTF stacking would newly reach.
const PUBLISHED_ALREADY: f64 = 0.78;
const PUBLISHED_NEW: f64 = 0.18;

pub fn export() -> Value {
    let baseline_days = ZTF_BASELINE_YEARS * YEAR_DAYS;

    // 1. depth against the number of frames stacked
    let frames: Vec<f64> = (0..=60).map(|k| 10f64.powf(0.1 * k as f64)).collect();
    let depth: Vec<f64> = frames
        .iter()
        .map(|&n| stacked_limiting_mag(ZTF_SINGLE_DEPTH, n.round() as usize))
        .collect();

    // 2. how fast a wrong trial orbit loses the signal
    let cell = rate_resolution(PSF_ARCSEC, baseline_days, SNR_TOLERANCE);
    let rate_error: Vec<f64> = (0..=60).map(|k| 4.0 * cell * k as f64 / 60.0).collect();
    let retained_exact: Vec<f64> = rate_error
        .iter()
        .map(|&dv| snr_retained_exact(PSF_ARCSEC, baseline_days, dv, 2001))
        .collect();
    let retained_quadratic: Vec<f64> = rate_error
        .iter()
        .map(|&dv| snr_retained_quadratic(PSF_ARCSEC, baseline_days, dv))
        .collect();

    // 3. trial orbits against baseline, and what that many trials cost
    let baselines: Vec<f64> = (0..=40)
        .map(|k| 10f64.powf(-0.5 + (baseline_days.log10() + 0.5) * k as f64 / 40.0))
        .collect();
    let trials: Vec<f64> = baselines
        .iter()
        .map(|&t| n_trial_orbits(RATE_RANGE, PSF_ARCSEC, t, SNR_TOLERANCE))
        .collect();
    let n_trials = n_trial_orbits(RATE_RANGE, PSF_ARCSEC, baseline_days, SNR_TOLERANCE);
    let log_trials: Vec<f64> = (0..=48).map(|k| 0.25 * k as f64).collect();
    let threshold: Vec<f64> = log_trials
        .iter()
        .map(|&l| look_elsewhere_threshold_sigma(10f64.powf(l), GLOBAL_ALPHA))
        .collect();
    let z = look_elsewhere_threshold_sigma(n_trials, GLOBAL_ALPHA);
    let gain = stack_depth_gain_mag(STACK_FRAMES);
    let penalty = trials_penalty_mag(z, BASELINE_SIGMA);
    let net = net_depth_gain_mag(STACK_FRAMES, n_trials, GLOBAL_ALPHA, BASELINE_SIGMA);

    // A fixed sample of the original surviving population, using real public
    // science-image intersections. Previous-survey flags are conditional input.
    let p9 = forecast();
    let magnitudes: Vec<_> = p9
        .rows
        .iter()
        .flat_map(|r| std::iter::once(r.catalogue_v).chain(r.equivalent_v10))
        .collect();
    let plot_lo = magnitudes
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min)
        .floor();
    let plot_hi = magnitudes
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max)
        .ceil();

    json!({
        "single_depth": ZTF_SINGLE_DEPTH,
        "rubin_single_depth": RUBIN_SINGLE_DEPTH,
        "stack_frames": STACK_FRAMES,
        "baseline_years": ZTF_BASELINE_YEARS,
        "depth": {"frames": frames, "mag": depth},
        "frames_to_rubin": frames_to_reach_depth(ZTF_SINGLE_DEPTH, RUBIN_SINGLE_DEPTH),
        "frames_to_rubin_night_depth": frames_to_reach_depth(ZTF_SINGLE_DEPTH, RUBIN_ONE_NIGHT_DEPTH),
        "gain_mag": gain,
        "stacked_depth": stacked_limiting_mag(ZTF_SINGLE_DEPTH, STACK_FRAMES),
        "mismatch": {
            "psf_arcsec": PSF_ARCSEC,
            "tolerance": SNR_TOLERANCE,
            "cell_arcsec_day": cell,
            "cell_mas_day": 1000.0 * cell,
            "rate_error": rate_error,
            "retained_exact": retained_exact,
            "retained_quadratic": retained_quadratic,
        },
        "trials": {
            "rate_range": RATE_RANGE,
            "baseline_days": baselines,
            "n": trials,
            "log10_n": log_trials,
            "threshold_sigma": threshold,
        },
        "n_trials": n_trials,
        "log10_trials": n_trials.log10(),
        "threshold_sigma": z,
        "threshold_asymptotic": asymptotic_threshold_sigma(n_trials),
        "baseline_sigma": BASELINE_SIGMA,
        "global_alpha": GLOBAL_ALPHA,
        "penalty_mag": penalty,
        "net_gain_mag": net,
        "net_depth": ZTF_SINGLE_DEPTH + net,
        "sample_plot_bounds":[plot_lo,plot_hi],
        "p9_sigma": STACK_THRESHOLD,
        "p9_new":p9.newly_reachable_fraction,
        "sampling_interval_contains_published": (p9.sampling_interval_95[0]..=p9.sampling_interval_95[1]).contains(&PUBLISHED_NEW),
        "p9":p9,
        "published": {
            "trial_orbits": TRIAL_ORBITS_ORDER,
            "rubin_one_night_depth": RUBIN_ONE_NIGHT_DEPTH,
            "already": PUBLISHED_ALREADY,
            "new": PUBLISHED_NEW,
        },
    })
}
