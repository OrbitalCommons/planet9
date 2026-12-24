//! Headline reproduction of Koprucu & Tekin (2024), arXiv:2309.11863.
//!
//! The text states its results either as numbers (Sections 2 and 8) or as
//! sentences about Figs. 5-10. The numbers are recomputed from the printed
//! formulas. Ratios the paper prints as a bare power of ten ("≈ 10^6") are
//! order-of-magnitude statements: the test requires agreement within one
//! decade and pins our value to 5%, with the ratio in the comment.

use p9_2023_small_spacecraft::flyby::{Case, Flyby};
use p9_2023_small_spacecraft::orders::*;
use p9_2023_small_spacecraft::perturbations::{
    drag, giant_planets, magnetic, planet_nine, planet_nine_fixed, radiation_pressure,
};
use p9_2023_small_spacecraft::reference::*;
use p9_core::constants::YEAR_DAYS;
use std::f64::consts::PI;

fn light_speed() -> f64 {
    speed_from_beta(BETA)
}

/// The speeds of Figs. 5-10: from 15 AU/yr to 0.001 c.
fn speeds() -> [f64; 4] {
    [SLOWEST_AU_YR, 30.0, 45.0, light_speed() * YEAR_DAYS]
}

fn same_decade(label: &str, ours: f64, published: f64, pinned: f64) {
    eprintln!(
        "{label}: ours {ours:.3e}, published ~{published:.0e}, ratio {:.2}",
        ours / published
    );
    assert!(
        (ours / published).log10().abs() < 1.0,
        "{label}: {ours:e} is not within a decade of {published:e}"
    );
    assert!(
        (ours / pinned - 1.0).abs() < 0.05,
        "{label}: {ours:e} moved from {pinned:e}"
    );
}

#[test]
fn section_2_speed_energy_and_deflection() {
    // "v = 0.001c ≈ 63 AU/year".
    let v = light_speed();
    assert!((v * YEAR_DAYS / SPEED_AU_YR - 1.0).abs() < 0.005);
    // "kinetic energy is eight orders of magnitude larger": ours 8.2e7.
    same_decade(
        "KE/PE",
        kinetic_over_potential(v, IMPACT_AU),
        KINETIC_OVER_POTENTIAL,
        8.16e7,
    );
    // Eq. (15): "≈ 1 × 10^-8 radians"; the formula gives 1.23e-8. One
    // significant figure, held to 25%.
    let alpha = deflection_angle(v, IMPACT_AU);
    eprintln!("Eq 15: {alpha:.3e} rad (paper ~{DEFLECTION_RAD:.0e})");
    assert!((alpha / DEFLECTION_RAD - 1.0).abs() < 0.25);
    assert!(alpha > THRESHOLD_RAD);
}

#[test]
fn eq16_eq17_sun_against_planet_nine() {
    // Printed to three and two figures: 1% and 2%.
    let (acc, tide) = (sun_over_p9_acceleration(), sun_over_p9_tide());
    eprintln!("Eq 16: {acc:.1} (paper 335); Eq 17: {tide:.2} (paper 26)");
    assert!((acc / SUN_OVER_P9_ACCELERATION - 1.0).abs() < 0.01);
    assert!((tide / SUN_OVER_P9_TIDE - 1.0).abs() < 0.02);
}

#[test]
fn eq22_kuiper_belt_ring() {
    // Ours 5.0e4 against "≈ 10^5": ratio 0.50.
    same_decade("Eq 22", p9_over_kuiper(), P9_OVER_KUIPER, 5.00e4);
    // The elliptic-integral form against a direct sum over the ring.
    let (gm, ring, r) = (KUIPER_MASS_EARTH * GM_EARTH, KUIPER_RADIUS_AU, 60.0);
    let n = 200_000;
    let direct: f64 = (0..n)
        .map(|i| {
            let phi = 2.0 * PI * (i as f64 + 0.5) / n as f64;
            let (dx, dy) = (r - ring * phi.cos(), -ring * phi.sin());
            gm / n as f64 * dx / (dx * dx + dy * dy).powf(1.5)
        })
        .sum();
    assert!((ring_attraction(gm, ring, r) / direct - 1.0).abs() < 1e-9);
    // Far away the ring is a point mass.
    assert!((ring_attraction(gm, ring, 1.0e5) * 1.0e10 / gm - 1.0).abs() < 1e-6);
}

#[test]
fn section_8_general_relativistic_terms() {
    let v = light_speed();
    // Eq. (32): ours 2.5e6 against ~1e6.
    same_decade(
        "Eq 32 frame-dragging, solar system",
        p9_over_frame_dragging_solar_system(v),
        P9_OVER_FRAME_DRAGGING_SOLAR_SYSTEM,
        2.51e6,
    );
    // Eq. (34): ours 1.8e9 against ~1e9.
    same_decade(
        "Eq 34 frame-dragging, P9 orbit",
        p9_over_frame_dragging_p9_orbit(v),
        P9_OVER_FRAME_DRAGGING_P9_ORBIT,
        1.83e9,
    );
    // Eq. (36): ours 8.2e16 against ~1e16, the widest gap of the set
    // (ratio 8.2; the printed exponent is the floor of ours).
    same_decade(
        "Eq 36 frame-dragging, black hole",
        p9_over_frame_dragging_black_hole(v),
        P9_OVER_FRAME_DRAGGING_BLACK_HOLE,
        8.16e16,
    );
    // Eq. (38): ours 996 against ~1e3.
    same_decade(
        "Eq 38 Schwarzschild, Sun",
        p9_over_schwarzschild_sun(v),
        P9_OVER_SCHWARZSCHILD_SUN,
        996.0,
    );
    // Eq. (39): ours 3.3e5 against ~1e5.
    same_decade(
        "Eq 39 Schwarzschild, P9",
        p9_over_schwarzschild_p9(v),
        P9_OVER_SCHWARZSCHILD_P9,
        3.33e5,
    );
    // Eq. (41): ours 1.9e5 against ~1e5.
    same_decade(
        "Eq 41 geodetic",
        p9_over_geodetic(v),
        P9_OVER_GEODETIC,
        1.95e5,
    );
    // "the frame-dragging has the smallest effect; and the Schwarzschild
    // effect due to Sun has the largest."
    let all = [
        p9_over_frame_dragging_solar_system(v),
        p9_over_frame_dragging_p9_orbit(v),
        p9_over_frame_dragging_black_hole(v),
        p9_over_schwarzschild_p9(v),
        p9_over_geodetic(v),
    ];
    assert!(all.iter().all(|&x| x > p9_over_schwarzschild_sun(v)));
    assert!(all
        .iter()
        .all(|&x| x <= p9_over_frame_dragging_black_hole(v)));
}

#[test]
fn numerical_two_body_deflection_matches_eq15_from_150_au() {
    // Section 3: 150 AU is "a distance ... where the analytical and
    // numerical results are compatible". Planet Nine held fixed, pulling on
    // the Sun-bound track over the ±150 AU window: 11% below Eq. (15) at
    // 15 AU/yr, where the Sun bends the track most, and 2.5% below at
    // 0.001c; the window itself removes 2% at ρ = 30 AU.
    for s in speeds() {
        let f = Flyby::new(Case::B, IMPACT_AU, s);
        let numerical = f.deflection(&planet_nine_fixed(&f)).transverse;
        let analytic = deflection_angle(f.speed, IMPACT_AU);
        let windowed = windowed_deflection_angle(f.speed, IMPACT_AU, WINDOW_AU);
        eprintln!(
            "{s:.1} AU/yr: numerical {numerical:.3e}, Eq 15 {analytic:.3e}, windowed {windowed:.3e}"
        );
        assert!((numerical / analytic - 1.0).abs() < 0.12);
        assert!((windowed / analytic - 0.98).abs() < 0.005);
    }
}

fn three_over_two(case: Case, rho: f64, speed_au_yr: f64) -> f64 {
    let f = Flyby::new(case, rho, speed_au_yr);
    f.deflection(&planet_nine(&f)).transverse / deflection_angle(f.speed, rho)
}

#[test]
fn fig5_case_a_three_body_deflection_is_smaller() {
    // "The angular displacement due to Planet Nine is larger in the
    // two-body context for all the impact parameters and velocities."
    for rho in IMPACTS_AU {
        for s in speeds() {
            let ratio = three_over_two(Case::A, rho, s);
            eprintln!("A, rho {rho}, {s:.1} AU/yr: three-body/two-body {ratio:.3}");
            assert!(ratio < 1.0);
            assert!(ratio > 0.5);
        }
    }
}

#[test]
fn fig6_case_b_three_body_deflection_is_larger_at_small_impact() {
    // "larger in the three-body context for the impact parameters of 30 AU
    // and 50 AU. ... two-body results are still larger for the impact
    // parameters of 100 AU and 150 AU."
    for s in speeds() {
        let r30 = three_over_two(Case::B, 30.0, s);
        let r50 = three_over_two(Case::B, 50.0, s);
        let r100 = three_over_two(Case::B, 100.0, s);
        let r150 = three_over_two(Case::B, 150.0, s);
        eprintln!("B, {s:.1} AU/yr: {r30:.3} {r50:.3} {r100:.3} {r150:.3}");
        // 30 AU: larger at every speed (1.04 to 1.15).
        assert!(r30 > 1.0);
        // 100 and 150 AU: smaller at every speed.
        assert!(r100 < 1.0 && r150 < 1.0);
        // 50 AU is the marginal case: ours is 1.002 at 15 and 30 AU/yr and
        // 0.99, 0.98 at 45 and 63 AU/yr, i.e. equal to within 2.5% but not
        // larger at the two faster speeds. PARTLY REPRODUCED.
        assert!((r50 - 1.0).abs() < 0.025);
        assert_eq!(r50 > 1.0, s < 40.0);
    }
}

#[test]
fn fig7_giant_planets_give_a_tenth_of_the_signal() {
    // "the effect of outer planets is about one order smaller than the
    // effect of Planet Nine", and decreases with speed. The paper does not
    // say where the stationary planets sit; over four longitudes the
    // largest ratio is 0.08 to 0.11 at every speed, and no longitude
    // exceeds 0.11.
    let mut previous = f64::INFINITY;
    for s in speeds() {
        let f = Flyby::new(Case::B, IMPACT_AU, s);
        let signal = f.deflection(&planet_nine(&f)).transverse;
        let planets: Vec<f64> = [0.0, 0.5 * PI, PI, 1.5 * PI]
            .iter()
            .map(|&l| f.deflection(&giant_planets(l)).transverse)
            .collect();
        let largest = planets.iter().cloned().fold(0.0, f64::max);
        let listed: Vec<String> = planets.iter().map(|p| format!("{p:.2e}")).collect();
        eprintln!(
            "{s:.1} AU/yr: planets {}, signal {signal:.2e}, largest ratio {:.3}",
            listed.join(" "),
            largest / signal
        );
        assert!((0.05..0.15).contains(&(largest / signal)));
        assert!(largest < previous);
        previous = largest;
    }
}

#[test]
fn fig9_magnetic_deflection_is_below_threshold() {
    // "below the detection threshold", growing with speed. Ours is 3e-14
    // to 1.2e-13 rad, four orders below 1e-9.
    let mut previous = 0.0;
    for s in speeds() {
        let f = Flyby::new(Case::B, IMPACT_AU, s);
        let d = f.deflection(&magnetic()).transverse;
        eprintln!("{s:.1} AU/yr: magnetic {d:.2e} rad");
        assert!(d < 1.0e-3 * THRESHOLD_RAD);
        assert!(d > previous);
        previous = d;
    }
}

#[test]
fn fig10_and_conclusion_radiation_pressure_then_drag_lead() {
    // Abstract: "the leading order angular displacement is due to the
    // solar radiation pressure for the lower spacecraft velocities, and
    // the drag force for the higher spacecraft velocities."
    //
    // Reproduced only when the whole velocity change is counted (both
    // forces act almost along the track). Then radiation pressure exceeds
    // the Planet Nine signal at every speed and falls with speed, as the
    // text says of Fig. 10, and drag overtakes it between 30 and 45 AU/yr.
    // Counting only the change of direction, radiation pressure is 0.36 to
    // 0.82 of the signal and drag is 1e-4 of it.
    let mut previous = f64::INFINITY;
    for s in speeds() {
        let f = Flyby::new(Case::B, IMPACT_AU, s);
        let signal = f.deflection(&planet_nine(&f)).transverse;
        let srp = f.deflection(&radiation_pressure());
        let d = f.deflection(&drag());
        eprintln!(
            "{s:.1} AU/yr: signal {signal:.2e}; SRP {:.2e} / {:.2e}; drag {:.2e} / {:.2e}",
            srp.transverse, srp.total, d.transverse, d.total
        );
        assert!(srp.total > signal);
        assert!(srp.total < previous);
        previous = srp.total;
        assert!(d.total > signal);
        assert_eq!(srp.total > d.total, s < 40.0);
        assert!((0.3..0.9).contains(&(srp.transverse / signal)));
        assert!(d.transverse < 1.0e-3 * signal);
    }
}

#[test]
fn fig8_drag_does_not_grow_with_speed() {
    // DOES NOT REPRODUCE. Section 5: "As the velocity increases, drag also
    // increases and larger angular displacement is obtained. The order of
    // displacement due to gravity of Planet Nine for ρ = 30 AU is slightly
    // larger than the drag force for the lower velocities".
    //
    // Ours: the drag deceleration goes as v² and the time spent in the
    // 300 AU window as 1/v, so Δv/v = (1.4 n_H m_H A/M) × 300 AU = 2.3e-6
    // at every speed; at 15 AU/yr that is 9 times the Planet Nine signal,
    // not slightly below it. The change of direction falls with speed.
    let closed_form = p9_2023_small_spacecraft::perturbations::drag_coefficient() * 2.0 * WINDOW_AU;
    let slow = Flyby::new(Case::B, IMPACT_AU, speeds()[0]);
    let fast = Flyby::new(Case::B, IMPACT_AU, speeds()[3]);
    let (d_slow, d_fast) = (slow.deflection(&drag()), fast.deflection(&drag()));
    eprintln!(
        "drag total {:.3e} (15 AU/yr), {:.3e} (0.001c); closed form {closed_form:.3e}",
        d_slow.total, d_fast.total
    );
    assert!((d_fast.total / d_slow.total - 1.0).abs() < 0.05);
    assert!((d_fast.total / closed_form - 1.0).abs() < 0.01);
    assert!(d_fast.transverse < d_slow.transverse);
    let signal = slow.deflection(&planet_nine(&slow)).transverse;
    let ratio = d_slow.total / signal;
    eprintln!("drag / Planet Nine signal at 15 AU/yr: {ratio:.1}");
    assert!((8.0..10.5).contains(&ratio));
}
