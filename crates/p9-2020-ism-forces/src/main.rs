//! Prints every prefactor of Hoang & Loeb (2020) next to the value its
//! formula gives.

use p9_2020_ism_forces::reference::*;
use p9_2020_ism_forces::{
    density_fluctuation_cm3, magnetic_deflection_rad, magnetic_delay_s, Scenario, AU_CM,
};

fn row(label: &str, published: f64, ours: f64) {
    println!(
        "{label:<58} {published:>10.3e} {ours:>10.3e} {:>7.3}",
        ours / published
    );
}

fn main() {
    let s = Scenario::fiducial();
    let slow = s.with_beta(1.0e-3);
    println!("Hoang & Loeb (2020), arXiv:2005.01120");
    println!(
        "{:<58} {:>10} {:>10} {:>7}",
        "quantity", "published", "ours", "ratio"
    );
    row("cube edge W (cm)", WIDTH_CM, s.width_cm());
    row("frontal area (cm^2)", AREA_CM2, s.area_cm2());
    row(
        "Eq 1  F_drag/F_grav at 0.01c",
        DRAG_TO_GRAVITY,
        s.drag_to_gravity(),
    );
    row(
        "Eq 2  M_drag at 0.001c (g)",
        CRITICAL_MASS_DRAG_G,
        slow.critical_mass_drag(),
    );
    row(
        "      M_drag at 0.01c (g)",
        CRITICAL_MASS_DRAG_FAST_G,
        s.critical_mass_drag(),
    );
    row("Eq 3  Z_max at 0.01c", MAX_CHARGE, s.max_charge());
    row(
        "Eq 4  F_mag/F_grav at 0.01c",
        MAGNETIC_TO_GRAVITY,
        s.magnetic_to_gravity(),
    );
    row(
        "Eq 6  M_mag at 0.01c (g)",
        CRITICAL_MASS_MAGNETIC_G,
        s.critical_mass_magnetic(),
    );
    row(
        "Eq 7  gyroradius, Z=1e9 (AU)",
        GYRORADIUS_AU,
        s.gyroradius_au(1.0e9),
    );
    row(
        "Eq 8  impact shift over 500 AU (AU)",
        IMPACT_SHIFT_AU,
        s.magnetic_impact_shift_au(1.0e9, 500.0),
    );
    row(
        "Eq 9  magnetic delay (s)",
        MAGNETIC_DELAY_S,
        magnetic_delay_s(1.0e-6, 500.0),
    );
    row(
        "Eq 10 magnetic deflection (rad)",
        MAGNETIC_DEFLECTION_RAD,
        magnetic_deflection_rad(1.0e-6, 500.0),
    );
    row(
        "Eq 11 gravitational delay prefactor (s)",
        GRAVITATIONAL_DELAY_S,
        s.gravitational_delay_s(),
    );
    row(
        "Eq 12 gravitational deflection (rad)",
        GRAVITATIONAL_DEFLECTION_RAD,
        s.gravitational_deflection_rad(),
    );
    let dn = density_fluctuation_cm3(CN2_CM, 500.0 * AU_CM);
    row("Eq 13 dn_e on 500 AU (cm^-3)", DENSITY_FLUCTUATION_CM3, dn);
    row(
        "      dn_e/n_e",
        FRACTIONAL_FLUCTUATION,
        dn / MEAN_ELECTRON_DENSITY_CM3,
    );
    row("Eq 14 SNR_drag at 0.01c", SNR_DRAG, s.snr_drag());
    row(
        "Eq 15 M for SNR_drag=3 at 0.01c (g)",
        MASS_SNR3_DRAG_G,
        s.mass_for_snr_drag(3.0),
    );
    row("Eq 16 SNR_mag at 0.01c", SNR_MAGNETIC, s.snr_magnetic());
    row(
        "Eq 17 M for SNR_mag=3 at 0.01c (g)",
        MASS_SNR3_MAGNETIC_G,
        s.mass_for_snr_magnetic(3.0),
    );
    row(
        "speed where drag = gravity (c)",
        BETA_DRAG_DOMINATES,
        s.beta_drag_equals_gravity(),
    );
    row(
        "speed where magnetic = gravity (c)",
        BETA_MAGNETIC_DOMINATES,
        s.beta_magnetic_equals_gravity(),
    );
    println!("\nValues the authors read off their figures, v = 0.001c:");
    for (b, m) in FIG1_MASS_DRAG_G {
        row(
            &format!("Fig 1 M_drag, b = {b} AU (g)"),
            m,
            slow.with_impact_au(b).critical_mass_drag(),
        );
    }
    for (b, m) in FIG2_MASS_DRAG_G {
        row(
            &format!("Fig 2 M for SNR_drag=3, b = {b} AU (g)"),
            m,
            slow.with_impact_au(b).mass_for_snr_drag(3.0),
        );
    }
    for (b, m) in FIG2_MASS_MAGNETIC_G {
        row(
            &format!("Fig 2 M for SNR_mag=3, b = {b} AU (g)"),
            m,
            slow.with_impact_au(b).mass_for_snr_magnetic(3.0),
        );
    }
}
