//! Prints the reproduced Kenyon & Bromley (2015) numbers next to the published
//! ones (arXiv:1501.05659).

use p9_2015_super_earths::coag::{Config, Sim};
use p9_2015_super_earths::{
    accretion_limit_radius_km, debris_split, ejecting_radius_km, hill_mass_earth,
    isolation_hill_fraction, max_a_for_time_au, mmsn_sigma, planet_escape_velocity_kms,
    planet_mass_earth, ring_mass_earth, ring_sigma_for_mass, shatter_speed_cms,
    solar_escape_speed_kms, stability_eccentricity, strength_gravity_crossover_cm,
    t_super_earth_gyr, weakest_radius_cm,
};

fn main() {
    println!("Kenyon & Bromley (2015), arXiv:1501.05659: ours vs published\n");

    let sigma125 = mmsn_sigma(125.0);
    let m0 = ring_mass_earth(125.0, sigma125);
    let sigma250 = ring_sigma_for_mass(250.0, m0);
    println!("Sigma(125 AU)               {sigma125:.4} g/cm2   | 0.0215 (Sec. 4)");
    println!("M0 ring at 125 AU           {m0:.2} Mearth   | 15.8 (Sec. 4)");
    println!("Sigma(250 AU), same M0      {sigma250:.3e} g/cm2 | 5.37e-3 (Sec. 4)");
    println!(
        "  / MMSN at 250 AU          {:.3}            | ~0.70 (Sec. 4)",
        sigma250 / mmsn_sigma(250.0)
    );

    for (x, b, publ) in [
        (0.5, 1.0, "(0.25, 0.05)"),
        (0.5, 9.0 / 8.0, "(0.23, 0.045)"),
        (1.5, 1.0, "(0.75, 0.15)"),
        (1.5, 9.0 / 8.0, "(0.79, 0.16)"),
    ] {
        let (e, d) = debris_split(x, b);
        println!("debris Qc/Q*={x}, b={b:.3}  ({e:.3}, {d:.3})    | {publ} (Sec. 3.3)");
    }

    println!(
        "weakest planetesimal        {:.1} m          | ~30 m (Sec. 4.1.2)",
        weakest_radius_cm() / 100.0
    );
    println!(
        "strength = gravity term at  {:.1} m ({:.1} m without rho_p) | the \"30 m\"",
        strength_gravity_crossover_cm(true) / 100.0,
        strength_gravity_crossover_cm(false) / 100.0
    );
    println!(
        "shatter speed of 30 m       {:.0}, {:.0} cm/s   | 400, 125 for Q*/10 (Sec. 5.1)",
        shatter_speed_cms(3000.0, 1.0),
        shatter_speed_cms(3000.0, 0.1)
    );
    println!(
        "b = 1 accretion limit       {:.0} km         | b = 1 runs reach 7500-10000 km",
        accretion_limit_radius_km()
    );
    println!(
        "v_esc(1e4 km)               {:.2} km/s       | 9 (eq. 10)",
        planet_escape_velocity_kms(1.0e4)
    );
    println!(
        "Solar escape 250/125 AU     {:.2}-{:.2} km/s   | 2.5-4 (Sec. 4.3.4)",
        solar_escape_speed_kms(250.0),
        solar_escape_speed_kms(125.0)
    );
    println!(
        "ejecting radius 250/125 AU  {:.0}-{:.0} km    | >~5000 (Sec. 4.3.4)",
        ejecting_radius_km(250.0),
        ejecting_radius_km(125.0)
    );
    for (n, rh_pub, m_pub) in [(2, "0.028", "~20"), (4, "0.014", "3")] {
        let rh = isolation_hill_fraction(n);
        println!(
            "{n} isolated oligarchs       R_H={rh:.4}a, m={:.1} Mearth | {rh_pub}a, {m_pub} (Sec. 4.3.4)",
            hill_mass_earth(rh)
        );
    }
    println!(
        "mass of 9000-12000 km       {:.2}-{:.2} Mearth | 0.75-1.8 (Sec. 4.1.1)",
        planet_mass_earth(9000.0),
        planet_mass_earth(12000.0)
    );
    println!(
        "mass of 1e4 km              {:.2} Mearth      | >~1 (Sec. 4.1.1)",
        planet_mass_earth(1.0e4)
    );
    println!(
        "t_SE(250)/t_SE(125)         {:.2}             | ~3 (Sec. 4.2)",
        t_super_earth_gyr(15.0, 250.0) / t_super_earth_gyr(15.0, 125.0)
    );
    println!(
        "a_max for t_SE = 3-4 Gyr    {:.0}-{:.0} AU      | <~300 (Sec. 5.4)",
        max_a_for_time_au(15.0, 3.0),
        max_a_for_time_au(15.0, 4.0)
    );
    println!(
        "e_s at 125 / 250 AU         {:.2e} / {:.2e} | ~1e-4 (eq. A6)",
        stability_eccentricity(125.0, sigma125),
        stability_eccentricity(250.0, sigma250)
    );

    // The coagulation code on the fiducial case, reduced: δ = 2 and 60 Myr.
    // The Gyr-scale numbers are in tests/coagulation.rs (ignored tests).
    println!("\nCoagulation, 125 AU, r0 = 1 cm, b = 9/8, q = 3.5, delta = 2:");
    let mut cfg = Config::paper(125.0, 1.0, 9.0 / 8.0, 3.5);
    cfg.delta = 2.0;
    let mut sim = Sim::new(cfg);
    sim.run_until(6.0e7);
    for (label, r_cm, publ) in [
        ("10 cm", 10.0, "~1e5 yr"),
        ("1 m", 1.0e2, "~1e5 + 1e6 yr"),
        ("10 m", 1.0e3, "1 Myr"),
        ("1 km", 1.0e5, "3 Myr"),
        ("10 km", 1.0e6, "30 Myr"),
    ] {
        match sim.time_to_reach(r_cm) {
            Some(t) => {
                println!("time to r_max = {label:<6}       {t:.2e} yr       | {publ} (Sec. 4.1.1)")
            }
            None => {
                println!("time to r_max = {label:<6}       not reached    | {publ} (Sec. 4.1.1)")
            }
        }
    }
}
