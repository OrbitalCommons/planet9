//! Headline reproduction of Heller et al. (2020), arXiv:2007.12814.
//!
//! The paper does not state its solar luminosity; p9-core's IAU 2015 nominal
//! 3.828e26 W puts σ☉ 0.5% below the published value. Quantities
//! proportional to σ☉ are therefore held to 1%, and numbers printed to two
//! significant figures to the 3-5% that rounding allows.

use p9_2020_solar_sail_precursor::reference::*;
use p9_2020_solar_sail_precursor::{
    critical_surface_density, critical_surface_density_near_earth, equilibrium_temperature,
    radius_for_shell_mass, Geometry, HollowSphere, Sail, A_MARS_AU, A_PLUTO_AU, G0, GM_SUN_SI,
    LIGHT_YEAR_M, MATERIALS, RHO_AEROGRAPHITE, R_EARTH_M,
};
use p9_core::analysis::thermal::{C_LIGHT, R_SUN_M, WIEN_B_M_K};
use p9_core::constants::{AU_M, YEAR_DAYS};

fn assert_ratio(label: &str, ours: f64, published: f64, tol: f64) {
    let ratio = ours / published;
    eprintln!("{label}: ours {ours:.5e}, published {published:.5e}, ratio {ratio:.4}");
    assert!(
        (ratio - 1.0).abs() < tol,
        "{label}: ratio {ratio:.4} outside {tol}"
    );
}

#[test]
fn eq7_critical_surface_density() {
    // Ours 7.656e-4 against 7.6946e-4: 0.5% low, the luminosity.
    assert_ratio("sigma_sun", critical_surface_density(), SIGMA_SUN, 0.01);
}

#[test]
fn table1_critical_lengths() {
    for m in MATERIALS {
        assert_ratio(
            m.name,
            m.critical_length_m(Geometry::Cuboid),
            m.published_length_m,
            0.01,
        );
    }
    let aero = MATERIALS[0];
    assert_ratio(
        "filled sphere",
        aero.critical_length_m(Geometry::Sphere),
        L_SPHERE_AEROGRAPHITE_M,
        0.01,
    );
    assert_ratio(
        "shell",
        aero.critical_length_m(Geometry::Shell),
        L_SHELL_AEROGRAPHITE_M,
        0.01,
    );
    assert_ratio(
        "solid carbon",
        critical_surface_density() / 2260.0,
        L_MAX_SOLID_CARBON_M,
        0.01,
    );
}

#[test]
fn fig1_travel_times_to_mars_and_pluto() {
    // The paper's own scheme (explicit Euler, one-minute step). The text
    // quotes two significant figures; 5% covers the rounding of "0.4 d" and
    // the 4.2 yr (text) versus 4.3 yr (abstract) to Pluto, where ours is
    // 4.40 yr.
    for (r0, shell, mars, pluto) in FIG1_TRAVEL {
        let sail = Sail::hollow_sphere(shell);
        let (t_mars, _) = sail.euler_travel_time_days(r0, A_MARS_AU, 60.0);
        let (t_pluto, _) = sail.euler_travel_time_days(r0, A_PLUTO_AU, 60.0);
        let tag = format!("{:.0} um from {r0} AU", shell * 1e6);
        assert_ratio(&format!("Mars, {tag}"), t_mars, mars, 0.05);
        assert_ratio(&format!("Pluto, {tag}"), t_pluto, pluto, 0.05);
        // The closed form agrees with the Euler march, except for the 1 um
        // shell released at 0.04 AU: there the launch timescale sqrt(r/a) is
        // 20 minutes, a one-minute explicit Euler step is coarse, and the
        // march arrives 1.9% early (9.81 d against 9.99 d; the paper prints
        // 9.9 d).
        let exact = sail.travel_time_days(r0, A_PLUTO_AU);
        let bias = t_pluto / exact - 1.0;
        eprintln!("  Euler against closed form: {:+.2}%", bias * 100.0);
        if r0 < 0.1 && shell < 1.0e-5 {
            assert!((-0.025..-0.012).contains(&bias), "{bias}");
        } else {
            assert!(bias.abs() < 2e-3, "{t_pluto} vs {exact}");
        }
    }
    let abstract_case = Sail::hollow_sphere(500.0e-6).travel_time_days(1.0, A_PLUTO_AU);
    assert_ratio(
        "abstract Pluto (yr)",
        abstract_case / YEAR_DAYS,
        ABSTRACT_PLUTO_YR,
        0.03,
    );
}

#[test]
fn launch_accelerations() {
    assert_ratio(
        "1 um at 0.04 AU (g)",
        Sail::hollow_sphere(1.0e-6).acceleration(0.04) / G0,
        MAX_ACCELERATION_THIN_G,
        0.02,
    );
    assert_ratio(
        "500 um at 1 AU (g)",
        Sail::hollow_sphere(500.0e-6).acceleration(1.0) / G0,
        MAX_ACCELERATION_THICK_G,
        0.02,
    );
}

#[test]
fn escape_speeds_without_radiation() {
    // The aside after Eq. (19).
    let v = |r: f64| (2.0 * GM_SUN_SI / r).sqrt() / 1e3;
    assert_ratio("surface", v(R_SUN_M), ESCAPE_SURFACE_KMS, 0.002);
    assert_ratio("1 AU", v(AU_M), ESCAPE_1AU_KMS, 0.002);
}

#[test]
fn section_2_5_terminal_speeds_with_the_rounded_critical_thickness() {
    // Section 2.2.4 adopts a critical shell thickness of exactly 1 mm "in
    // the following". With it Eq. (19) returns the Section 2.5 speeds and
    // Proxima travel times to their printed precision: 0.5%.
    let proxima = PROXIMA_LY * LIGHT_YEAR_M;
    for (r0, shell, v, t) in SEC25_TERMINAL {
        let sail = Sail::hollow_sphere_rounded(shell);
        let tag = format!("{:.0} um from {r0} AU", shell * 1e6);
        assert_ratio(
            &format!("v, {tag}"),
            sail.terminal_speed(r0) / 1e3,
            v,
            0.005,
        );
        assert_ratio(
            &format!("t, {tag}"),
            sail.cruise_time_yr(r0, proxima),
            t,
            0.005,
        );
    }
}

#[test]
fn section_2_5_terminal_speeds_from_eq19_are_higher() {
    // DOES NOT REPRODUCE with the unrounded σ☉ of Eq. (7): Eq. (19) gives
    // speeds 3% (1 µm) and 6% (500 µm) above the Section 2.5 text, because
    // the shell is 1.063 critical thicknesses, not 1. Recorded, not tuned.
    let expected = [1.063, 1.031, 1.060, 1.031];
    for ((r0, shell, v, _), want) in SEC25_TERMINAL.into_iter().zip(expected) {
        let ours = Sail::hollow_sphere(shell).terminal_speed(r0) / 1e3;
        let ratio = ours / v;
        eprintln!(
            "{:.0} um from {r0} AU: ours {ours:.1} km/s, published {v}, ratio {ratio:.3}",
            shell * 1e6
        );
        assert!((ratio - want).abs() < 0.005, "{ratio} vs {want}");
    }
}

#[test]
fn abstract_escape_from_parker_perihelion() {
    // "nearly 6900 km/s and 185 yr": the unrounded values, ours 6865 km/s
    // and 185.3 yr.
    let sail = Sail::hollow_sphere(1.0e-6);
    assert_ratio(
        "v (km/s)",
        sail.terminal_speed(0.04) / 1e3,
        ABSTRACT_TERMINAL_KMS,
        0.01,
    );
    assert_ratio(
        "t (yr)",
        sail.cruise_time_yr(0.04, PROXIMA_LY * LIGHT_YEAR_M),
        ABSTRACT_PROXIMA_YR,
        0.005,
    );
    // Section 2.4: "a terminal speed of 2.3% c".
    assert_ratio(
        "v/c",
        sail.terminal_speed(0.04) / C_LIGHT,
        TERMINAL_THIN_C,
        0.01,
    );
    // The Euler march reaches 99% of it by Pluto's orbit.
    let (_, v_pluto) = sail.euler_travel_time_days(0.04, A_PLUTO_AU, 60.0);
    assert!(v_pluto / sail.terminal_speed(0.04) > 0.99);
}

#[test]
fn section_3_1_critical_density_near_earth() {
    assert_ratio(
        "surface",
        critical_surface_density_near_earth(R_EARTH_M),
        SIGMA_EARTH_SURFACE,
        0.01,
    );
    assert_ratio(
        "ISS",
        critical_surface_density_near_earth(R_EARTH_M + 4.0e5),
        SIGMA_EARTH_ISS,
        0.01,
    );
    // "the orbit of the Moon at about 60 R_earth".
    assert_ratio(
        "Moon",
        critical_surface_density_near_earth(60.0 * R_EARTH_M),
        SIGMA_EARTH_MOON,
        0.01,
    );
    // Far from the Earth it tends to σ☉.
    let far = critical_surface_density_near_earth(1.0e4 * R_EARTH_M);
    assert!((far / critical_surface_density() - 1.0).abs() < 2e-3);
}

#[test]
fn fig4_one_gram_sail() {
    let sigma = 4.0 * RHO_AEROGRAPHITE * 500.0e-6;
    assert_ratio("sigma", sigma, FIG4_SIGMA, 1e-9);
    let radius = radius_for_shell_mass(1.0e-3, 500.0e-6);
    assert_ratio("radius", radius, FIG4_RADIUS_M, 0.005);
    assert_ratio(
        "area",
        std::f64::consts::PI * radius * radius,
        FIG4_AREA_M2,
        0.005,
    );
}

#[test]
fn section_4_1_temperature_and_wien_peak() {
    for (r, t, peak) in THERMAL {
        let ours = equilibrium_temperature(r, 2.0);
        assert_ratio(&format!("T at {r} AU"), ours, t, 0.005);
        assert_ratio(
            &format!("peak at {r} AU"),
            WIEN_B_M_K / ours * 1e6,
            peak,
            0.005,
        );
    }
}

#[test]
fn section_4_2_mass_margins() {
    // Two significant figures printed: 3%.
    for (shell, radius, mass_g, margin_g) in MASS_MARGINS {
        let s = HollowSphere {
            radius_m: radius,
            shell_m: shell,
        };
        let tag = format!("{radius} m, {:.0} um", shell * 1e6);
        assert_ratio(
            &format!("mass, {tag}"),
            s.shell_mass_kg() * 1e3,
            mass_g,
            0.03,
        );
        assert_ratio(
            &format!("margin, {tag}"),
            s.mass_margin_kg() * 1e3,
            margin_g,
            0.03,
        );
    }
    // "a sphere with a radius of at least 0.65 m" for a 1 g margin, which
    // itself weighs 1 mg (ours 0.96 mg).
    let small = HollowSphere {
        radius_m: RADIUS_FOR_1G_MARGIN_M,
        shell_m: 1.0e-6,
    };
    assert_ratio("1 g margin", small.mass_margin_kg() * 1e3, 1.0, 0.03);
    assert_ratio(
        "its mass",
        small.shell_mass_kg() * 1e3,
        MASS_AT_THAT_RADIUS_G,
        0.05,
    );
}

#[test]
fn section_4_2_loaded_sails_reach_pluto() {
    for (shell, radius, payload_g, sigma, pluto_yr) in LOADED {
        let s = HollowSphere {
            radius_m: radius,
            shell_m: shell,
        };
        let tag = format!("{radius} m, {:.0} um, {payload_g} g", shell * 1e6);
        assert_ratio(
            &format!("sigma, {tag}"),
            s.surface_density(payload_g * 1e-3),
            sigma,
            0.03,
        );
        let years = s.sail(payload_g * 1e-3).travel_time_days(1.0, A_PLUTO_AU) / YEAR_DAYS;
        assert_ratio(&format!("Pluto, {tag}"), years, pluto_yr, 0.03);
    }
    let big_thin = HollowSphere {
        radius_m: 5.0,
        shell_m: 1.0e-6,
    };
    assert_ratio(
        "sigma, 5 m, 1 um, 10 g",
        big_thin.surface_density(10.0e-3),
        LOADED_SIGMA_5M_THIN,
        0.03,
    );
    for (shell, v) in LOADED_TERMINAL_KMS {
        let s = HollowSphere {
            radius_m: 1.0,
            shell_m: shell,
        };
        assert_ratio(
            &format!("terminal speed with 1 g, {:.0} um", shell * 1e6),
            s.sail(1.0e-3).terminal_speed(1.0) / 1e3,
            v,
            0.03,
        );
    }
}

#[test]
fn a_gram_scale_probe_reaches_the_planet_nine_range_in_decades() {
    // Section 4 names Planet Nine at 380-980 AU as a target but gives no
    // travel time. Ours, for the 1 m, 100 µm, 1 g probe of Section 4.2
    // (terminal speed 41 km/s = 8.7 AU/yr): 44 yr and 113 yr. Asserted
    // loosely as our own derived number, not a published one.
    let probe = HollowSphere {
        radius_m: 1.0,
        shell_m: 100.0e-6,
    }
    .sail(1.0e-3);
    let near = probe.travel_time_days(1.0, PLANET_NINE_AU.0) / YEAR_DAYS;
    let far = probe.travel_time_days(1.0, PLANET_NINE_AU.1) / YEAR_DAYS;
    eprintln!("380 AU in {near:.1} yr, 980 AU in {far:.1} yr");
    assert!((40.0..50.0).contains(&near), "{near}");
    assert!((105.0..120.0).contains(&far), "{far}");
}
