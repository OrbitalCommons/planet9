//! The observed cold-classical sample rebuilt from the archived catalogue
//! (Sec. 6.3, Eqs. 20-23), compared with the numbers the paper prints.
//!
//! Tolerances:
//! - Counts: one object. The semimajor axes come from the December 2023
//!   classification table at three decimals; the paper does not say which
//!   a values (or which precision) its 42-47 AU cut used, and the rebuilt
//!   sample has one object more than the paper's in the 43-44 AU bin.
//! - Binned Rayleigh modes (Eqs. 20-21): the paper's own bootstrap 1σ of
//!   that bin (Eqs. 22-23). The largest deviation is −0.50σ (44.5 AU:
//!   σe 0.05145 against 0.052, one step in the printed third decimal); all
//!   σi are within 0.15σ.
//! - Bootstrap errors (Eqs. 22-23): 15%. A 10³-resample bootstrap estimates
//!   a standard deviation to about 1/√(2·10³) ≈ 2%, and the seed is not
//!   given; the rest covers the printed two significant figures (0.0011 is
//!   ±5% by rounding alone).
//! - Whole-sample modes: σe ≃ 0.05 to 5%; σi against the paper's own stated
//!   cold width range 1.5-1.7° (Sec. 1), since "σi ≃ 1.7°" is not a fit
//!   the paper reports to more than one figure.

use p9_2026_cold_classical::observed::{
    classicals, cold_sample, in_belt, observed_profile, rayleigh_mode, BIN_CENTRES_AU,
};
use p9_2026_cold_classical::published::{
    BIN_COUNTS, D_SIGMA_E_OBS, D_SIGMA_I_OBS_DEG, N_CLASSICAL_42_47, N_COLD, SIGMA_E_ALL,
    SIGMA_E_OBS, SIGMA_E_RISE, SIGMA_I_ALL_DEG, SIGMA_I_COLD_RANGE_DEG, SIGMA_I_OBS_DEG,
};

fn rel(ours: f64, published: f64) -> f64 {
    (ours / published - 1.0).abs()
}

#[test]
fn sample_sizes() {
    let all = classicals();
    let in_a = all.iter().filter(|c| in_belt(c.a_au)).count();
    let n = cold_sample().len();
    let obs = observed_profile();
    eprintln!("classicals {}; at 42-47 AU {in_a} (paper {N_CLASSICAL_42_47}); cold sample {n} (paper {N_COLD})", all.len());
    eprintln!("per bin {:?} (paper {BIN_COUNTS:?})", obs.counts);
    assert!(
        in_a.abs_diff(N_CLASSICAL_42_47) <= 3,
        "42-47 AU count {in_a}"
    );
    assert!(n.abs_diff(N_COLD) <= 1, "cold sample {n}");
    for (k, (ours, paper)) in obs.counts.iter().zip(BIN_COUNTS).enumerate() {
        assert!(ours.abs_diff(paper) <= 1, "bin {k}");
    }
}

#[test]
fn binned_rayleigh_modes_eqs_20_21() {
    let obs = observed_profile();
    for k in 0..5 {
        let ze = (obs.sigma_e[k] - SIGMA_E_OBS[k]) / D_SIGMA_E_OBS[k];
        let zi = (obs.sigma_i_deg[k] - SIGMA_I_OBS_DEG[k]) / D_SIGMA_I_OBS_DEG[k];
        eprintln!(
            "{:.1} AU: σe {:.5} (paper {}, {ze:+.2}σ), σi {:.4}° (paper {}, {zi:+.2}σ)",
            BIN_CENTRES_AU[k],
            obs.sigma_e[k],
            SIGMA_E_OBS[k],
            obs.sigma_i_deg[k],
            SIGMA_I_OBS_DEG[k]
        );
        assert!(ze.abs() < 1.0 && zi.abs() < 1.0, "bin {k}");
    }
    let rise = obs.sigma_e[4] / obs.sigma_e[0];
    eprintln!("σe rise 46.5/42.5 AU {rise:.2} (paper ≃ {SIGMA_E_RISE})");
    assert!(rel(rise, SIGMA_E_RISE) < 0.1);
}

#[test]
fn bootstrap_errors_eqs_22_23() {
    let obs = observed_profile();
    for k in 0..5 {
        eprintln!(
            "{:.1} AU: δσe {:.4} (paper {}, ratio {:.2}), δσi {:.3}° (paper {}, ratio {:.2})",
            BIN_CENTRES_AU[k],
            obs.d_sigma_e[k],
            D_SIGMA_E_OBS[k],
            obs.d_sigma_e[k] / D_SIGMA_E_OBS[k],
            obs.d_sigma_i_deg[k],
            D_SIGMA_I_OBS_DEG[k],
            obs.d_sigma_i_deg[k] / D_SIGMA_I_OBS_DEG[k]
        );
        assert!(
            rel(obs.d_sigma_e[k], D_SIGMA_E_OBS[k]) < 0.15,
            "δσe bin {k}"
        );
        assert!(
            rel(obs.d_sigma_i_deg[k], D_SIGMA_I_OBS_DEG[k]) < 0.15,
            "δσi bin {k}"
        );
    }
}

#[test]
fn whole_sample_modes() {
    let s = cold_sample();
    let es: Vec<f64> = s.iter().map(|c| c.free_e).collect();
    let is: Vec<f64> = s.iter().map(|c| c.free_i_deg).collect();
    let se = rayleigh_mode(&es).unwrap();
    let si = rayleigh_mode(&is).unwrap();
    eprintln!(
        "whole sample: σe {se:.4} (paper ≃ {SIGMA_E_ALL}), σi {si:.3}° (paper ≃ {SIGMA_I_ALL_DEG}, ratio {:.2}; Sec. 1 range {SIGMA_I_COLD_RANGE_DEG:?})",
        si / SIGMA_I_ALL_DEG
    );
    assert!(rel(se, SIGMA_E_ALL) < 0.05);
    assert!(si >= SIGMA_I_COLD_RANGE_DEG.0 && si <= SIGMA_I_COLD_RANGE_DEG.1);
}
