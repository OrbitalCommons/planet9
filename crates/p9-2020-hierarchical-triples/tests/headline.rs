//! Headline checks for Bhaskar et al. (2020), arXiv:2008.04335.

use p9_2020_hierarchical_triples::critical::{critical_mass_eqn16, critical_mass_numeric, C_CRIT};
use p9_2020_hierarchical_triples::emax::{emax_double_averaged, emax_multipole, emax_quadrupole};
use p9_2020_hierarchical_triples::kozai::kozai_timescale_yr;
use p9_2020_hierarchical_triples::{
    FIG3_DA_EMAX, FIG3_N8_EMAX_ALPHA_0_5, FIG7_DA_EMAX, I0_FIG3_DEG, I0_FIG7_DEG,
    PUBLISHED_LOG_MCRIT_ALPHA_0_1, PUBLISHED_LOG_MCRIT_ALPHA_0_5, PUBLISHED_MCRIT_ALPHA_0_1_SEC7,
    PUBLISHED_TK_YR, TABLE1_E9, TK_A9_AU, TK_A_ETNO_AU, TK_M9_EARTH,
};
use p9_core::constants::EARTH_MASS_SOLAR;

#[test]
fn critical_mass_at_alpha_0_1() {
    // Published "∼10^-1.5" (§3) and "∼0.05" (§7): both are order-of-magnitude
    // statements of the N-body threshold, which Eqn 16 is shown to track for
    // α ≲ 0.3 (Fig 4). Tolerance 0.25 dex. Ours: 10^-1.40 (ratio 1.26 to
    // 10^-1.5, 0.79 to 0.05).
    let i0 = I0_FIG3_DEG.to_radians();
    let log_m = critical_mass_eqn16(0.1, i0, C_CRIT).log10();
    assert!(
        (log_m - PUBLISHED_LOG_MCRIT_ALPHA_0_1).abs() < 0.25,
        "log m_crit = {log_m:.3}"
    );
    assert!((log_m - PUBLISHED_MCRIT_ALPHA_0_1_SEC7.log10()).abs() < 0.25);
}

#[test]
fn critical_mass_at_alpha_0_5_does_not_reproduce() {
    // Published 10^-3.5 is the N-body threshold; the paper says Eqn 16 fails
    // for α ≳ 0.3 (MMRs 1:5, 1:4, 1:3). Eqn 16 gives 10^-2.45, a factor ≈ 11
    // above. Assert what the model gives (±0.02 dex) and that the gap is
    // ≈ 1 dex, so a change in either shows up here.
    let i0 = I0_FIG3_DEG.to_radians();
    let log_m = critical_mass_eqn16(0.5, i0, C_CRIT).log10();
    assert!((log_m - -2.449).abs() < 0.02, "log m_crit = {log_m:.3}");
    let gap = log_m - PUBLISHED_LOG_MCRIT_ALPHA_0_5;
    assert!((0.9..1.2).contains(&gap), "gap = {gap:.3} dex");
}

#[test]
fn eqn16_is_first_order_limit_of_eqns_13_to_15() {
    // Eqn 16 linearises Eqns 13–15 in ε_SA ≈ α^{3/2} m₂/m (≲ 2×10⁻³ here),
    // with the quadrupole e_max in the Eqn 13 denominator. The full solution
    // must agree to the size of the dropped ε terms relative to
    // √(1−ē²) ≈ 0.33: ≲ 3%.
    let i0 = I0_FIG3_DEG.to_radians();
    for alpha in [0.1, 0.2, 0.3, 0.4, 0.5] {
        let closed = critical_mass_eqn16(alpha, i0, C_CRIT);
        let full = critical_mass_numeric(alpha, i0, C_CRIT, emax_quadrupole(i0));
        assert!(
            (full / closed - 1.0).abs() < 0.03,
            "alpha = {alpha}: {full:.4e} vs {closed:.4e}"
        );
    }
}

#[test]
fn double_averaged_emax_matches_fig7() {
    // Fig 7 (i₀ = 60°) yellow dashed DA curve, read off the plot: the y-axis
    // spans 0.06 over ≈ 250 px, so reading error ≈ 0.002. Tolerance 0.003.
    let i0 = I0_FIG7_DEG.to_radians();
    for (alpha, published) in FIG7_DA_EMAX {
        let ours = emax_double_averaged(alpha, i0);
        assert!(
            (ours - published).abs() < 0.003,
            "alpha = {alpha}: ours {ours:.4} vs Fig 7 {published}"
        );
    }
}

#[test]
fn double_averaged_emax_matches_fig3() {
    // Fig 3 (i₀ = 75°) blue secular points at low mass, read off the plot:
    // 0.04 over ≈ 170 px, reading error ≈ 0.001. Tolerance 0.002.
    let i0 = I0_FIG3_DEG.to_radians();
    for (alpha, published) in FIG3_DA_EMAX {
        let ours = emax_double_averaged(alpha, i0);
        assert!(
            (ours - published).abs() < 0.002,
            "alpha = {alpha}: ours {ours:.4} vs Fig 3 {published}"
        );
    }
}

#[test]
fn eighth_order_expansion_overshoots_beyond_alpha_0_35() {
    // Fig 7 caption: n=8 "agrees with N-body simulation till α = 0.35, at
    // higher values of α this method over predicts e_max". Ours (i₀ = 60°):
    // n=8 − DA ≤ 5×10⁻⁴ for α ≤ 0.35 (below the figure's resolution) and
    // 0.006 at α = 0.5. Fig 3 cyan plateau at α = 0.5, i₀ = 75°: ≈ 0.957,
    // tolerance 0.002 as for the Fig 3 reading above.
    let i60 = I0_FIG7_DEG.to_radians();
    for alpha in [0.1, 0.2, 0.3, 0.35] {
        let diff = emax_multipole(alpha, i60, 8) - emax_double_averaged(alpha, i60);
        assert!(diff.abs() < 1e-3, "alpha = {alpha}: n8 - DA = {diff:.2e}");
    }
    let diff = emax_multipole(0.5, i60, 8) - emax_double_averaged(0.5, i60);
    assert!(diff > 4e-3, "alpha = 0.5: n8 - DA = {diff:.2e}");

    let i75 = I0_FIG3_DEG.to_radians();
    let n8 = emax_multipole(0.5, i75, 8);
    assert!((n8 - FIG3_N8_EMAX_ALPHA_0_5).abs() < 0.002, "n8 = {n8:.4}");
}

#[test]
fn quadrupole_limit_valid_only_below_alpha_0_05() {
    // §5: the quadrupole e_max is "accurate only for α < 0.05". The n=2
    // expansion reproduces the closed form to quadrature precision; DA leaves
    // it by < 10⁻³ (half a Fig 7 pixel-scale reading) at α = 0.05 and by more
    // than that at α = 0.1.
    let i0 = I0_FIG7_DEG.to_radians();
    let quad = emax_quadrupole(i0);
    assert!((emax_multipole(0.3, i0, 2) - quad).abs() < 1e-9);
    assert!((emax_double_averaged(0.05, i0) - quad).abs() < 1e-3);
    assert!((emax_double_averaged(0.1, i0) - quad).abs() > 2e-3);
}

#[test]
fn kozai_timescale_for_massive_close_planet_nine() {
    // §6: "∼30 M⊕ ... tK ∼ 10 Myr (a9 ∼ 300 AU)" for an eTNO at 250 au;
    // e9 is not stated. Over Table 1's e9 the Eqn 6 value runs 71 → 16 Myr,
    // monotonically decreasing. The e9 = 0.8 case (the paper says these are
    // "small and eccentric orbits") is 16 Myr, ratio 1.6; tolerance 0.3 dex
    // for a "∼" order-of-magnitude statement.
    let tk: Vec<f64> = TABLE1_E9
        .iter()
        .map(|&e9| {
            kozai_timescale_yr(
                1.0,
                TK_M9_EARTH * EARTH_MASS_SOLAR,
                TK_A_ETNO_AU,
                TK_A9_AU,
                e9,
            )
        })
        .collect();
    assert!(tk.windows(2).all(|w| w[1] < w[0]));
    let most_eccentric = *tk.last().unwrap();
    assert!(
        (most_eccentric / PUBLISHED_TK_YR).log10().abs() < 0.3,
        "t_K(e9 = 0.8) = {:.1} Myr",
        most_eccentric / 1e6
    );
}
