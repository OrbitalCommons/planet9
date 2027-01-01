//! Prints the numbers of Heller et al. (2020) next to ours.

use p9_2020_solar_sail_precursor::reference::*;
use p9_2020_solar_sail_precursor::{
    critical_surface_density, critical_surface_density_near_earth, equilibrium_temperature,
    radius_for_shell_mass, Geometry, HollowSphere, Sail, A_MARS_AU, A_PLUTO_AU, G0, LIGHT_YEAR_M,
    MATERIALS, R_EARTH_M,
};
use p9_core::analysis::thermal::{C_LIGHT, WIEN_B_M_K};
use p9_core::constants::YEAR_DAYS;

fn row(label: &str, published: f64, ours: f64) {
    println!(
        "{label:<60} {published:>10.4e} {ours:>10.4e} {:>6.3}",
        ours / published
    );
}

fn main() {
    println!("Heller et al. (2020), arXiv:2007.12814");
    println!(
        "{:<60} {:>10} {:>10} {:>6}",
        "quantity", "published", "ours", "ratio"
    );
    row(
        "Eq 7  sigma_sun (kg/m^2)",
        SIGMA_SUN,
        critical_surface_density(),
    );
    for m in MATERIALS {
        row(
            &format!("Table 1  l_max {} (m)", m.name),
            m.published_length_m,
            m.critical_length_m(Geometry::Cuboid),
        );
    }
    let aero = MATERIALS[0];
    row(
        "filled aerographite sphere radius (m)",
        L_SPHERE_AEROGRAPHITE_M,
        aero.critical_length_m(Geometry::Sphere),
    );
    row(
        "aerographite shell thickness (m)",
        L_SHELL_AEROGRAPHITE_M,
        aero.critical_length_m(Geometry::Shell),
    );

    println!("\nFig. 1, one-minute Euler as in the paper:");
    for (r0, shell, mars, pluto) in FIG1_TRAVEL {
        let sail = Sail::hollow_sphere(shell);
        let tag = format!("{:.0} um from {r0} AU", shell * 1e6);
        row(
            &format!("days to Mars, {tag}"),
            mars,
            sail.euler_travel_time_days(r0, A_MARS_AU, 60.0).0,
        );
        row(
            &format!("days to Pluto, {tag}"),
            pluto,
            sail.euler_travel_time_days(r0, A_PLUTO_AU, 60.0).0,
        );
    }
    row(
        "launch acceleration, 1 um at 0.04 AU (g)",
        MAX_ACCELERATION_THIN_G,
        Sail::hollow_sphere(1e-6).acceleration(0.04) / G0,
    );
    row(
        "launch acceleration, 500 um at 1 AU (g)",
        MAX_ACCELERATION_THICK_G,
        Sail::hollow_sphere(500e-6).acceleration(1.0) / G0,
    );

    println!("\nSection 2.5, critical shell rounded to 1 mm as the paper does:");
    let proxima = PROXIMA_LY * LIGHT_YEAR_M;
    for (r0, shell, v, t) in SEC25_TERMINAL {
        let sail = Sail::hollow_sphere_rounded(shell);
        let tag = format!("{:.0} um from {r0} AU", shell * 1e6);
        row(
            &format!("terminal speed, {tag} (km/s)"),
            v,
            sail.terminal_speed(r0) / 1e3,
        );
        row(
            &format!("years to Proxima, {tag}"),
            t,
            sail.cruise_time_yr(r0, proxima),
        );
    }
    println!("\nThe same from Eq. (19) with the unrounded sigma_sun:");
    for (r0, shell, v, t) in SEC25_TERMINAL {
        let sail = Sail::hollow_sphere(shell);
        let tag = format!("{:.0} um from {r0} AU", shell * 1e6);
        row(
            &format!("terminal speed, {tag} (km/s)"),
            v,
            sail.terminal_speed(r0) / 1e3,
        );
        row(
            &format!("years to Proxima, {tag}"),
            t,
            sail.cruise_time_yr(r0, proxima),
        );
    }
    let thin = Sail::hollow_sphere(1e-6);
    row(
        "abstract: terminal speed, 1 um from 0.04 AU (km/s)",
        ABSTRACT_TERMINAL_KMS,
        thin.terminal_speed(0.04) / 1e3,
    );
    row(
        "abstract: years to Proxima",
        ABSTRACT_PROXIMA_YR,
        thin.cruise_time_yr(0.04, proxima),
    );
    row(
        "terminal speed, 1 um from 0.04 AU (c)",
        TERMINAL_THIN_C,
        thin.terminal_speed(0.04) / C_LIGHT,
    );

    println!("\nSection 3.1:");
    row(
        "sigma_earth at the surface (kg/m^2)",
        SIGMA_EARTH_SURFACE,
        critical_surface_density_near_earth(R_EARTH_M),
    );
    row(
        "sigma_earth at 400 km (kg/m^2)",
        SIGMA_EARTH_ISS,
        critical_surface_density_near_earth(R_EARTH_M + 4.0e5),
    );
    row(
        "sigma_earth at 60 Earth radii (kg/m^2)",
        SIGMA_EARTH_MOON,
        critical_surface_density_near_earth(60.0 * R_EARTH_M),
    );

    println!("\nSection 4:");
    for (r, t, peak) in THERMAL {
        let ours = equilibrium_temperature(r, 2.0);
        row(&format!("temperature at {r} AU (K)"), t, ours);
        row(
            &format!("Wien peak at {r} AU (um)"),
            peak,
            WIEN_B_M_K / ours * 1e6,
        );
    }
    for (shell, radius, mass_g, margin_g) in MASS_MARGINS {
        let s = HollowSphere {
            radius_m: radius,
            shell_m: shell,
        };
        let tag = format!("{radius} m, {:.0} um", shell * 1e6);
        row(
            &format!("shell mass, {tag} (g)"),
            mass_g,
            s.shell_mass_kg() * 1e3,
        );
        row(
            &format!("mass margin, {tag} (g)"),
            margin_g,
            s.mass_margin_kg() * 1e3,
        );
    }
    for (shell, radius, payload_g, sigma, pluto_yr) in LOADED {
        let s = HollowSphere {
            radius_m: radius,
            shell_m: shell,
        };
        let tag = format!("{radius} m, {:.0} um, {payload_g} g", shell * 1e6);
        row(
            &format!("sigma, {tag} (kg/m^2)"),
            sigma,
            s.surface_density(payload_g * 1e-3),
        );
        row(
            &format!("years to Pluto, {tag}"),
            pluto_yr,
            s.sail(payload_g * 1e-3).travel_time_days(1.0, A_PLUTO_AU) / YEAR_DAYS,
        );
    }
    row(
        "radius of a 1 g, 500 um shell (m)",
        FIG4_RADIUS_M,
        radius_for_shell_mass(1.0e-3, 500.0e-6),
    );

    println!("\nPlanet Nine range of Section 4 (no travel time is published):");
    let probe = HollowSphere {
        radius_m: 1.0,
        shell_m: 100.0e-6,
    }
    .sail(1.0e-3);
    for a in [PLANET_NINE_AU.0, PLANET_NINE_AU.1] {
        println!(
            "  1 m sphere, 100 um shell, 1 g payload, from 1 AU: {a} AU in {:.1} yr",
            probe.travel_time_days(1.0, a) / YEAR_DAYS
        );
    }
}
