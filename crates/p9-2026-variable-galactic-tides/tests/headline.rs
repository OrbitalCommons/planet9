//! Headlines of the full model, graded three ways: against the paper's text,
//! against the authors' tabulated nominal series (Zenodo
//! doi:10.5281/zenodo.20933813), and against our own previous result.
//!
//! Tolerances: 5% for a number the authors tabulate (the ledger default), 10%
//! for the text's "about"/"roughly" figures, 0.1% for our own regression.
use p9_2026_variable_galactic_tides::full_model::{
    archived, archived_coarse, density_msun_pc3, pool, rotate, summarize, summarize_tides, FullRun,
    NominalRun, Summary,
};
use p9_2026_variable_galactic_tides::published::{alternative, nominal};

fn six(s: Summary) -> [f64; 6] {
    [
        s.variation,
        s.ratios[0],
        s.ratios[1],
        s.ratios[2],
        s.ratios[3],
        s.ratios[4],
    ]
}
fn within(ours: f64, target: f64, tolerance: f64) -> bool {
    (ours / target - 1.0).abs() <= tolerance
}

/// G3 max/min, then max |Gi/G3| for i = 1, 2, 4, 5, 6, from the authors' file.
const PUBLISHED_NOMINAL: [f64; 6] = [3.20791, 0.489229, 0.261543, 0.035099, 0.071323, 0.007717];
/// The same six from this crate before the arm prescription was corrected.
const BEFORE: [f64; 6] = [
    4.0631491, 0.46125326, 0.33113383, 0.02834687, 0.08923227, 0.01140735,
];
const AFTER: [f64; 6] = [3.22548, 0.486176, 0.262862, 0.035422, 0.071455, 0.007598];

#[test]
fn the_authors_series_gives_the_values_we_grade_against() {
    let series = nominal();
    assert_eq!(series.times_gyr.len(), 1000);
    assert_eq!(series.positions_kpc[0], [8.275, 0.0, 0.0208]);
    assert!((series.times_gyr[999] + 0.999).abs() < 1e-12);
    let s = summarize_tides(&series.tides_per_gyr2);
    for (file, expected) in six(s).into_iter().zip(PUBLISHED_NOMINAL) {
        assert!(within(file, expected, 1e-4), "{file} vs {expected}");
    }
    assert!(within(s.g3_range_per_year2[0], 2.8163e-15, 1e-4));
    assert!(within(s.g3_range_per_year2[1], 9.0344e-15, 1e-4));
    // Eq. 15 holds in the file: the density column is the trace of G1..G3.
    let g_gyr = 4.300917270e-6 * 1.0227121650537077_f64.powi(2);
    for (g, density) in series.tides_per_gyr2.iter().zip(&series.density_msun_pc3) {
        let trace = (g[0] + g[1] + g[2]) / (4.0 * std::f64::consts::PI * g_gyr) / 1e9;
        assert!(within(trace, *density, 1e-6));
    }
}
#[test]
fn solar_density_matches_at_the_actual_solar_height() {
    let r = archived();
    // Fig. 1 prints .108 at the Sun; the authors' file starts at .108402.
    assert!(within(r.density_solar, 0.108, 0.05));
    assert!(within(
        r.density_solar,
        nominal().density_msun_pc3[0],
        0.005
    ));
    assert!(within(r.density_solar, 0.10826286, 1e-4));
    let poisson = density_msun_pc3(r.nominal.hessian[0], r.agama_g);
    assert!(within(poisson, r.density_solar, 1e-6));
}
#[test]
fn nominal_headlines_match_the_authors_series() {
    let r = archived();
    assert_eq!(r.arms, "analytic");
    let ours = six(summarize(&r.nominal, r.time_unit_myr));
    for i in 0..6 {
        assert!(
            within(ours[i], AFTER[i], 1e-3),
            "regression {i}: {}",
            ours[i]
        );
        assert!(within(ours[i], PUBLISHED_NOMINAL[i], 0.05), "headline {i}");
    }
    // Largest of the six differences is G6's 1.5%; G3 max/min differs by 0.55%.
    assert!(within(ours[0], PUBLISHED_NOMINAL[0], 0.006));
    assert!(!within(ours[0], PUBLISHED_NOMINAL[0], 0.005));
}
#[test]
fn previous_arm_prescription_missed_the_authors_series() {
    // 27% in G3 max/min and G2, 19-48% in the cross terms; only G1 was close.
    let misses: Vec<bool> = (0..6)
        .map(|i| !within(BEFORE[i], PUBLISHED_NOMINAL[i], 0.05))
        .collect();
    assert_eq!(misses, [true, true, true, true, true, true]);
    assert!(within(BEFORE[0] / PUBLISHED_NOMINAL[0], 1.2666, 1e-3));
}
#[test]
fn alternative_orbit_is_reproduced_without_having_informed_the_model() {
    // Eq. 23's initial velocity. This series took no part in choosing the arm
    // prescription, so it is an out-of-sample check of the same model.
    let r = archived();
    let ours = six(summarize(&r.alternative, r.time_unit_myr));
    let theirs = six(summarize_tides(&alternative().tides_per_gyr2));
    assert!(within(theirs[0], 3.54327, 1e-5));
    assert!(within(ours[0], 3.54506, 1e-3));
    for i in 0..6 {
        assert!(within(ours[i], theirs[i], 0.01), "alternative {i}");
    }
}
#[test]
fn paper_text_scales() {
    let r = archived();
    let ours = six(summarize(&r.nominal, r.time_unit_myr));
    // Abstract: G1 and G2 "reach up to about one half and one quarter" of G3.
    assert!(within(ours[1], 0.5, 0.10));
    assert!(within(ours[2], 0.25, 0.10));
    // Abstract: G4 to G6 "reach up to one tenth". On the nominal orbit the
    // largest is G5 at 0.071, in the authors' file as in ours; one tenth is
    // an ensemble maximum (see the ensemble test).
    assert!(ours[3..].iter().all(|&ratio| ratio < 0.1));
    assert!(!within(ours[4], 0.1, 0.10));
    // Abstract: G3 varies "by an order of magnitude". Neither nominal orbit
    // does: 3.21 in the authors' file, 3.23 here.
    assert!(ours[0] < 4.0 && PUBLISHED_NOMINAL[0] < 4.0);
}
#[test]
fn ensemble_ranges_are_what_the_abstract_calls_an_order_of_magnitude() {
    // 1000 draws of Eq. 20-22 with our own seed against the paper's million.
    // Pooled extremes widen slowly with sample size, so ours should sit just
    // inside the paper's.
    let r = archived();
    assert_eq!(r.ensemble.len(), 1000);
    let full = pool(&r.ensemble, r.time_unit_myr);
    let smooth = pool(&r.ensemble_axisymmetric, r.time_unit_myr);
    // Sect. 6: density "from roughly 0.05 to 0.15" axisymmetric and "from
    // roughly 0.03 to 0.20" for the full model.
    assert!(within(smooth.density_range[0], 0.05, 0.10));
    assert!(within(smooth.density_range[1], 0.15, 0.10));
    assert!(within(full.density_range[0], 0.03, 0.10));
    assert!(within(full.density_range[1], 0.20, 0.10));
    assert!(within(full.density_range[0], 0.027050, 1e-3));
    assert!(within(full.density_range[1], 0.183073, 1e-3));
    // Fig. 12: the G3 minimum and maximum histograms of the full model run
    // from about 0.2e-14 to about 1.0e-14 yr^-2, a factor of five. That
    // pooled range, with the density's factor of 6.7, is the abstract's
    // "order of magnitude"; Sect. 6 words it "up to nearly one order".
    assert!(within(full.g3_range_per_year2[0], 2.0611e-15, 1e-3));
    assert!(within(full.g3_range_per_year2[1], 1.0014e-14, 1e-3));
    let pooled = full.g3_range_per_year2[1] / full.g3_range_per_year2[0];
    assert!(within(pooled, 4.8587, 1e-3));
    assert!(within(
        full.density_range[1] / full.density_range[0],
        0.20 / 0.03,
        0.05
    ));
    // Sect. 5.3: G2/G3 and G1/G3 "can reach about 0.26 ... and about -0.5",
    // where the per-orbit extremum histograms of Fig. 14 peak.
    assert!(within(full.ratios_median[1], 0.26, 0.05));
    assert!(within(full.ratios_median[0], 0.5, 0.05));
    // Abstract: G4 to G6 "reach up to one tenth" of G3.
    let cross = full.ratios_max[2..]
        .iter()
        .fold(0.0_f64, |a, &ratio| a.max(ratio));
    assert!(within(cross, 0.1, 0.10));
    // No bar or arms: no G4 or G6 at all.
    assert!(smooth.ratios_max[2] < 1e-12 && smooth.ratios_max[4] < 1e-12);
}
#[test]
fn tensor_rotation_preserves_trace() {
    let r = archived();
    for (&p, &h) in r.nominal.positions_kpc.iter().zip(&r.nominal.hessian) {
        let t = rotate(p, h);
        assert!((t.trace() - (h[0] + h[1] + h[2])).abs() < 1e-6);
    }
    // Axisymmetric control: no G4 or G6, to the eight digits the file keeps.
    let a = summarize(&r.axisymmetric, r.time_unit_myr);
    assert!(a.ratios[2] < 1e-6 && a.ratios[4] < 1e-6);
}
#[test]
fn full_field_grid_and_step_converge() {
    // The coarse file halves every AGAMA grid and the Runge-Kutta step count.
    let coarse = archived_coarse();
    let fine = archived();
    let a = six(summarize(&coarse.nominal, coarse.time_unit_myr));
    let b = six(summarize(&fine.nominal, fine.time_unit_myr));
    for (x, y) in a.into_iter().zip(b) {
        assert!(within(x, y, 0.005));
    }
    let shift = coarse
        .nominal
        .positions_kpc
        .iter()
        .zip(&fine.nominal.positions_kpc)
        .flat_map(|(p, q)| (0..3).map(move |i| (p[i] - q[i]).abs()))
        .fold(0.0_f64, f64::max);
    assert!(shift < 1e-4, "orbits differ by {shift} kpc");
    assert_eq!(fine.nominal.times_myr.len(), 1001);
    assert!((fine.nominal.times_myr[1000] + 1000.0).abs() < 1e-8);
}
fn run_tool(extra: &[&str]) -> String {
    use std::process::Command;
    let path = std::env::temp_dir().join(format!(
        "p9-full-tides-{}-{}.json",
        std::process::id(),
        extra.len()
    ));
    let data = concat!(env!("CARGO_MANIFEST_DIR"), "/data/");
    let status = Command::new("python3")
        .arg(concat!(env!("CARGO_MANIFEST_DIR"), "/tools/full_model.py"))
        .args(["--refine", "2", "--substeps", "10", "--out"])
        .arg(&path)
        .args(extra)
        .current_dir(data)
        .env("OMP_NUM_THREADS", "6")
        .env("OPENBLAS_NUM_THREADS", "1")
        .status()
        .unwrap();
    assert!(status.success());
    let text = std::fs::read_to_string(&path).unwrap();
    std::fs::remove_file(path).unwrap();
    text
}
#[test]
#[ignore = "rebuilds the AGAMA fields and integrates 2004 orbits over 1 Gyr; requires pinned AGAMA on PYTHONPATH"]
fn regenerate_full_potential() {
    let r: FullRun = serde_json::from_str(&run_tool(&[
        "--samples",
        "1000",
        "--published",
        "bougakov-2026-nominal.csv",
        "--published-alternative",
        "bougakov-2026-alternative.csv",
    ]))
    .unwrap();
    let s = summarize(&r.nominal, r.time_unit_myr);
    println!("Regenerated solar density {}, {s:?}", r.density_solar);
    assert!(within(r.density_solar, 0.10826286, 1e-4));
    assert!(within(s.variation, AFTER[0], 1e-3));
    assert!(within(s.variation, PUBLISHED_NOMINAL[0], 0.05));
    assert_eq!(r.ensemble.len(), 1000);
    let pooled = pool(&r.ensemble, r.time_unit_myr);
    assert!(within(pooled.density_range[1], 0.183073, 1e-3));

    // The previous prescription, through the same integrator, still gives the
    // number this crate reported before.
    let before: NominalRun =
        serde_json::from_str(&run_tool(&["--arms", "solved", "--nominal-only"])).unwrap();
    let s = summarize(&before.nominal, before.time_unit_myr);
    println!("Previous prescription: {s:?}");
    assert!(within(s.variation, BEFORE[0], 2e-3));
}
