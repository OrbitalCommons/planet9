//! Row-by-row comparison with the authors' nominal series, and what switching
//! components of our field at their tabulated positions says about the cause
//! of the difference this crate used to have.
use p9_2026_variable_galactic_tides::full_model::archived;
use p9_2026_variable_galactic_tides::published::{alternative, nominal};
use p9_2026_variable_galactic_tides::series_comparison::{compare_field, compare_orbit};

#[test]
fn our_orbit_tracks_the_authors_orbit_for_a_gigayear() {
    let r = archived();
    for (orbit, series) in [(&r.nominal, nominal()), (&r.alternative, alternative())] {
        let c = compare_orbit(orbit, r.time_unit_myr, r.agama_g, &series);
        let t = c.trajectory;
        // Radius 7.64-9.66 kpc, height +-0.11 kpc, 4.5 turns about the centre.
        assert!(t.radius_rms_pc < 8.0 && t.radius_max_pc < 20.0, "{t:?}");
        assert!(t.height_rms_pc < 1.5 && t.height_max_pc < 5.0, "{t:?}");
        assert!(t.azimuth_max_deg < 0.4 && t.azimuth_end_deg.abs() < 0.15);
        // Phase after 1 Gyr: 24 plane crossings each, the last within 0.5 Myr
        // of a 43 Myr half-period; the last radial maximum within 0.7 Myr.
        assert_eq!(t.plane_crossings, [24, 24]);
        assert!(t.vertical_drift_myr.abs() < 0.6, "{t:?}");
        assert!(t.radial_drift_myr.abs() < 0.8, "{t:?}");
        // Density and tides along our own orbit, as fractions of column rms.
        assert!(c.field.density.rms < 0.01 && c.field.density.max < 0.04);
        for (i, limit) in [0.01, 0.003, 0.01, 0.02, 0.03, 0.03]
            .into_iter()
            .enumerate()
        {
            assert!(
                c.field.tides[i].rms < limit,
                "G{}: {:?}",
                i + 1,
                c.field.tides[i]
            );
            assert!(
                c.field.tides[i].max < 0.10,
                "G{}: {:?}",
                i + 1,
                c.field.tides[i]
            );
        }
    }
}
#[test]
fn nominal_orbit_comparison_is_pinned() {
    let r = archived();
    let c = compare_orbit(&r.nominal, r.time_unit_myr, r.agama_g, &nominal());
    let pinned = |value: f64, expected: f64| (value - expected).abs() <= 0.02 * expected.abs();
    assert!(pinned(c.trajectory.radius_rms_pc, 6.66));
    assert!(pinned(c.trajectory.radius_max_pc, 14.96));
    assert!(pinned(c.trajectory.height_rms_pc, 1.21));
    assert!(pinned(c.trajectory.vertical_drift_myr, -0.483));
    assert!(pinned(c.trajectory.radial_drift_myr, 0.624));
    assert!(pinned(c.field.tides[2].rms, 0.0065));
    assert!(pinned(c.field.tides[0].rms, 0.0071));
}
#[test]
fn switching_components_at_the_authors_positions_locates_the_difference() {
    let r = archived();
    let series = nominal();
    let rows = 0..series.times_gyr.len();
    let at = |hessians: &[[f64; 6]]| {
        compare_field(hessians, r.time_unit_myr, r.agama_g, &series, rows.clone())
    };
    let smooth = at(&r.at_published.axisymmetric);
    let barred = at(&r.at_published.barred);
    let solved = at(&r.at_published.solved_arms);
    let closed = at(&r.at_published.analytic_arms);
    // No arms: G2 is already within 4%, G1 and the cross terms are not there.
    assert!(smooth.tides[1].rms < 0.04 && smooth.tides[0].rms > 0.4);
    assert!((smooth.tides[3].rms - 1.0).abs() < 1e-3 && (smooth.tides[5].rms - 1.0).abs() < 1e-3);
    // The bar moves G4 by a tenth and G2 by under a percent; little else.
    assert!(barred.tides[3].rms > 0.85 && barred.tides[0].rms > 0.4);
    assert!(barred.tides[1].rms < smooth.tides[1].rms);
    // Arms solved from a truncated density with the example's taper widths,
    // as before: 22% in G1, 45% in G4, 4% in G3.
    assert!(solved.tides[0].rms > 0.20 && solved.tides[3].rms > 0.40);
    assert!(solved.tides[2].rms > 0.035 && solved.density.rms > 0.018);
    // Eq. 1 in closed form with the 0.5 kpc taper: every column within 1.2%
    // rms, G2 within 0.05%.
    assert!(closed.density.rms < 0.003);
    for (i, limit) in [0.005, 0.0005, 0.003, 0.012, 0.005, 0.0015]
        .into_iter()
        .enumerate()
    {
        assert!(
            closed.tides[i].rms < limit,
            "G{}: {:?}",
            i + 1,
            closed.tides[i]
        );
        assert!(closed.tides[i].rms < 0.2 * solved.tides[i].rms);
    }
    // What is left is not smooth: isolated rows up to 3% in G3 and density,
    // the size by which our own two grid resolutions differ there.
    assert!(closed.tides[2].max > 0.02 && closed.tides[2].max < 0.035);
}
#[test]
fn field_residual_does_not_grow_with_lookback_time() {
    // A wrong pattern speed would dephase the bar or an arm steadily. The
    // residual of the arm-dominated columns is flat across the gigayear.
    let r = archived();
    let series = nominal();
    let window = |rows| {
        compare_field(
            &r.at_published.analytic_arms,
            r.time_unit_myr,
            r.agama_g,
            &series,
            rows,
        )
    };
    let early = window(0..250);
    let late = window(750..1000);
    for i in [0, 3, 4, 5] {
        assert!(late.tides[i].rms < 1.25 * early.tides[i].rms, "G{}", i + 1);
        assert!(late.tides[i].rms < 0.015);
    }
}
#[test]
fn field_also_matches_along_the_alternative_orbit() {
    let r = archived();
    let series = alternative();
    let c = compare_field(
        &r.at_published_alternative,
        r.time_unit_myr,
        r.agama_g,
        &series,
        0..series.times_gyr.len(),
    );
    assert!(c.density.rms < 0.004);
    for (i, limit) in [0.006, 0.0006, 0.004, 0.015, 0.006, 0.002]
        .into_iter()
        .enumerate()
    {
        assert!(c.tides[i].rms < limit, "G{}: {:?}", i + 1, c.tides[i]);
    }
}
#[test]
fn tide_frame_follows_eq_3_to_5() {
    // x' points to the Galactic centre, so G5 and G6 carry the opposite sign
    // to an outward-pointing frame. With the frame the other way round these
    // two columns anticorrelate with the authors'.
    let r = archived();
    let series = nominal();
    let c = compare_field(
        &r.at_published.analytic_arms,
        r.time_unit_myr,
        r.agama_g,
        &series,
        0..1000,
    );
    assert!(c.tides[4].rms < 0.01 && c.tides[5].rms < 0.01);
}
