use p9_2020_engineering_orbit::*;
#[test]
fn period_from_semimajor_axis() {
    // Integer period quoted from rounded a=233 AU: allow one year.
    assert!((period_years(233.0) - 3556.0).abs() < 1.0);
}
#[test]
fn perihelion_from_elements() {
    // Published 82 AU: half an AU for whole-unit rounding.
    assert!((233.0_f64 * (1.0 - 0.65) - 82.0).abs() < 0.5);
}
#[test]
fn hg_photometry_does_not_exactly_match() {
    // Quoted V=18.93 vs core H-G 18.7835, delta=-0.1465 mag.
    // This misses 0.05 mag. Preserve computed result without fitting H/phase.
    assert!((paper_phase_magnitude() - 18.78351).abs() < 1e-5);
    assert!((paper_phase_magnitude() - 18.93).abs() > 0.05);
}
#[test]
fn assumed_phase_is_geometrically_impossible() {
    assert!(maximum_phase_deg(84.4) < 0.7);
    assert!(10.0 > maximum_phase_deg(84.4));
}
#[test]
fn proposed_resonances_are_only_approximate() {
    // All seven differ from exact commensurability by 3.5%-7.3%.
    for (_, delta) in resonance_offsets() {
        assert!(delta.abs() > 0.035 && delta.abs() < 0.075);
    }
}
