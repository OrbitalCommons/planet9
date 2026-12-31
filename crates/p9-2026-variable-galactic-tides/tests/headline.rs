use p9_2026_variable_galactic_tides::full_model::{archived, rotate, summarize, FullRun};
use std::f64::consts::PI;
fn nominal() -> [f64; 6] {
    let r = archived();
    let s = summarize(&r.nominal, r.time_unit_myr);
    [
        s.variation,
        s.ratios[0],
        s.ratios[1],
        s.ratios[2],
        s.ratios[3],
        s.ratios[4],
    ]
}
#[test]
fn solar_density_matches_at_the_actual_solar_height() {
    let r = archived();
    let density = r.density_solar.unwrap();
    // Fig.1: .108 at the Sun, including its quoted height, 5% tolerance.
    assert!((density / 0.108 - 1.0).abs() < 0.05);
    assert!((density / 0.10848104145 - 1.0).abs() < 0.001);
    let h = r.nominal.hessian[0];
    let poisson = (h[0] + h[1] + h[2]) / (4.0 * PI * r.agama_g) / 1e9;
    assert!((poisson / density - 1.0).abs() < 1e-8);
}
// Keep the original 20% comparison band for the approximate abstract scales.
// They summarize an ensemble, not six exact nominal-orbit predictions. The
// regression assertion separately checks our computed nominal result (0.1%).
macro_rules! scale {
    ($name:ident,$i:expr,$expected:expr,$paper:expr,$agrees:expr) => {
        #[test]
        fn $name() {
            let ours = nominal()[$i];
            assert!((ours / $expected - 1.0).abs() < 0.001);
            assert_eq!((ours / $paper - 1.0).abs() <= 0.20, $agrees);
        }
    };
}
scale!(
    g3_nominal_is_not_the_ensemble_order_of_magnitude,
    0,
    4.0631491,
    10.0,
    false
);
scale!(g1_scale_agrees, 1, 0.46125326, 0.5, true);
scale!(
    g2_nominal_above_approximate_scale,
    2,
    0.33113383,
    0.25,
    false
);
scale!(
    g4_below_collective_cross_term_scale,
    3,
    0.02834687,
    0.1,
    false
);
scale!(
    g5_agrees_with_collective_cross_term_scale,
    4,
    0.08923227,
    0.1,
    true
);
scale!(
    g6_below_collective_cross_term_scale,
    5,
    0.01140735,
    0.1,
    false
);
#[test]
fn tensor_rotation_preserves_trace() {
    let r = archived();
    for (&p, &h) in r.nominal.positions_kpc.iter().zip(&r.nominal.hessian) {
        let t = rotate(p, h);
        assert!((t.trace() - (h[0] + h[1] + h[2])).abs() < 1e-8);
    }
    let a = summarize(&r.axisymmetric, r.time_unit_myr);
    assert!(a.ratios[2] < 1e-12 && a.ratios[4] < 1e-12);
}
#[test]
fn full_field_grid_and_orbit_tolerance_converge() {
    let coarse: FullRun = serde_json::from_str(include_str!("../data/full-model.json")).unwrap();
    let fine = archived();
    let a = summarize(&coarse.nominal, coarse.time_unit_myr);
    let b = summarize(&fine.nominal, fine.time_unit_myr);
    for (x, y) in std::iter::once(a.variation)
        .chain(a.ratios)
        .zip(std::iter::once(b.variation).chain(b.ratios))
    {
        assert!((x / y - 1.0).abs() < 0.03);
    }
    assert_eq!(fine.nominal.times_myr.len(), 1001);
    assert!((fine.nominal.times_myr[1000] + 1000.0).abs() < 1e-8);
}
#[test]
#[ignore = "regenerates full 1 Gyr AGAMA fields; requires pinned AGAMA on PYTHONPATH"]
fn regenerate_full_potential() {
    use std::process::Command;
    let path = std::env::temp_dir().join(format!("p9-full-tides-{}.json", std::process::id()));
    let status = Command::new("python3")
        .arg(concat!(env!("CARGO_MANIFEST_DIR"), "/tools/full_model.py"))
        .args([
            "--refine",
            "2",
            "--accuracy",
            "1e-12",
            "--samples",
            "32",
            "--out",
        ])
        .arg(&path)
        .env("OMP_NUM_THREADS", "6")
        .env("OPENBLAS_NUM_THREADS", "1")
        .status()
        .unwrap();
    assert!(status.success());
    let r: FullRun = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    std::fs::remove_file(path).unwrap();
    let s = summarize(&r.nominal, r.time_unit_myr);
    println!("Regenerated solar density {:?}, {s:?}", r.density_solar);
    assert!((r.density_solar.unwrap() / 0.108 - 1.0).abs() < 0.05);
    assert!((s.variation / 4.0631491 - 1.0).abs() < 0.002);
    assert_eq!(r.ensemble.len(), 32);
}
