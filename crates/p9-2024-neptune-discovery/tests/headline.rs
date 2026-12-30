use p9_2024_neptune_discovery::*;
#[test]
fn pluto_causes_only_milliarcsecond_neptune_residuals() {
    // Figure 5's plotted extrema are approximately 16 mas in RA*cos Dec and
    // 4.8 mas in Dec. Allow 1/0.5 mas for graph reading and model differences.
    let p = pluto_perturbation(165.0, 2.0);
    assert!((p.max_ra_mas - 16.0).abs() < 1.0, "{p:?}");
    assert!((p.max_dec_mas - 4.8).abs() < 0.5, "{p:?}");
}
#[test]
fn halving_step_preserves_paired_residual() {
    let coarse = pluto_perturbation(165.0, 2.0);
    let fine = pluto_perturbation(165.0, 1.0);
    // Absolute long-term trajectories need smaller dt, but this differential
    // effect should converge within 0.2 mas (well below claimed few-mas scale).
    assert!(
        (coarse.max_ra_mas - fine.max_ra_mas).abs() < 0.2,
        "{coarse:?} vs {fine:?}"
    );
    assert!((coarse.max_dec_mas - fine.max_dec_mas).abs() < 0.2);
}
