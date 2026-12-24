//! Headline reproduction of Hoang & Loeb (2020), arXiv:2005.01120.
//!
//! Every test recomputes a printed prefactor from the formula printed with
//! it. The paper does not list the constants it used (Earth mass, m_H, the
//! factor 1.4), so a prefactor that depends on them linearly is held to 5%;
//! masses, which are the cube or 3/2 power of a force ratio, to 10%.

use p9_2020_ism_forces::reference::*;
use p9_2020_ism_forces::{
    density_fluctuation_cm3, magnetic_deflection_rad, magnetic_delay_s, Scenario, AU_CM,
};

fn assert_ratio(label: &str, ours: f64, published: f64, tol: f64) {
    let ratio = ours / published;
    eprintln!("{label}: ours {ours:.4e}, published {published:.4e}, ratio {ratio:.3}");
    assert!(
        (ratio - 1.0).abs() < tol,
        "{label}: ratio {ratio:.3} outside {tol}"
    );
}

fn fiducial() -> Scenario {
    Scenario::fiducial()
}

#[test]
fn spacecraft_geometry() {
    // "W ~ 0.7 cm and A ~ 0.5 cm^2", one significant figure: 5%.
    assert_ratio("W", fiducial().width_cm(), WIDTH_CM, 0.05);
    assert_ratio("A", fiducial().area_cm2(), AREA_CM2, 0.05);
}

#[test]
fn eq1_drag_to_gravity() {
    // Ours 113.6 against 117.3: 3% low, the size of the constant rounding.
    assert_ratio("Eq 1", fiducial().drag_to_gravity(), DRAG_TO_GRAVITY, 0.05);
}

#[test]
fn eq2_critical_mass_against_drag() {
    // The cube of the Eq. (1) ratio, so its 3% becomes 9%: ours 1.47 g
    // against 1.6 g.
    let slow = fiducial().with_beta(1.0e-3);
    assert_ratio(
        "Eq 2",
        slow.critical_mass_drag(),
        CRITICAL_MASS_DRAG_G,
        0.10,
    );
    // "~10^3 kg at v = 0.01c" is an order of magnitude; ours is 1.5e3 kg.
    let fast = fiducial().critical_mass_drag();
    eprintln!("M_drag at 0.01c: {fast:.3e} g (paper ~{CRITICAL_MASS_DRAG_FAST_G:.0e} g)");
    assert!((fast / CRITICAL_MASS_DRAG_FAST_G).log10().abs() < 0.3);
}

#[test]
fn eq3_saturation_charge() {
    assert_ratio("Eq 3", fiducial().max_charge(), MAX_CHARGE, 0.05);
}

#[test]
fn eq4_magnetic_to_gravity() {
    assert_ratio(
        "Eq 4",
        fiducial().magnetic_to_gravity(),
        MAGNETIC_TO_GRAVITY,
        0.05,
    );
}

#[test]
fn eq6_critical_mass_against_magnetic_force_is_three_times_the_printed_value() {
    // DOES NOT REPRODUCE. Eq. (5) gives 17.1 g; Eq. (6) prints 5.7 g. Ours is
    // the 3/2 power of our Eq. (4) ratio, and the paper's own Eq. (17)
    // (89.4 g for SNR 3, i.e. 89.4 / 3^1.5 = 17.2 g for SNR 1) agrees with
    // 17 g, so the printed 5.7 is low by the factor 3.
    let ours = fiducial().critical_mass_magnetic();
    let ratio = ours / CRITICAL_MASS_MAGNETIC_G;
    eprintln!("Eq 6: ours {ours:.2} g, published {CRITICAL_MASS_MAGNETIC_G} g, ratio {ratio:.2}");
    assert!((ours - 17.1).abs() < 0.2, "{ours}");
    assert!((ratio - 3.0).abs() < 0.05, "{ratio}");
    let from_eq4 = fiducial().magnetic_to_gravity().powf(1.5);
    assert!((ours / from_eq4 - 1.0).abs() < 1e-12);
    assert_ratio(
        "Eq 6 from the paper's Eq 17",
        ours,
        MASS_SNR3_MAGNETIC_G / 3.0_f64.powf(1.5),
        0.02,
    );
}

#[test]
fn eq7_to_eq10_magnetic_deflection() {
    let s = fiducial();
    assert_ratio("Eq 7", s.gyroradius_au(1.0e9), GYRORADIUS_AU, 0.02);
    assert_ratio(
        "Eq 8",
        s.magnetic_impact_shift_au(1.0e9, 500.0),
        IMPACT_SHIFT_AU,
        0.02,
    );
    assert_ratio(
        "Eq 9",
        magnetic_delay_s(1.0e-6, 500.0),
        MAGNETIC_DELAY_S,
        0.02,
    );
    assert_ratio(
        "Eq 10",
        magnetic_deflection_rad(1.0e-6, 500.0),
        MAGNETIC_DEFLECTION_RAD,
        0.02,
    );
}

#[test]
fn eq11_eq12_gravitational_signal() {
    let s = fiducial();
    // One significant figure printed (7e-7 s); ours is 7.4e-7 s.
    assert_ratio(
        "Eq 11",
        s.gravitational_delay_s(),
        GRAVITATIONAL_DELAY_S,
        0.08,
    );
    // Ours 2.96e-11 rad against 2.8e-11 rad.
    assert_ratio(
        "Eq 12",
        s.gravitational_deflection_rad(),
        GRAVITATIONAL_DEFLECTION_RAD,
        0.08,
    );
    // The paper's point: the magnetic deflection is far larger.
    assert!(MAGNETIC_DEFLECTION_RAD > 50.0 * s.gravitational_deflection_rad());
}

#[test]
fn eq13_density_fluctuation() {
    // 10^-2.79 m^-20/3 converted to cm^-20/3.
    let cn2 = 10.0_f64.powf(-2.79) * 100.0_f64.powf(-20.0 / 3.0);
    assert_ratio("C_n^2", cn2, CN2_CM, 0.01);
    let dn = density_fluctuation_cm3(CN2_CM, 500.0 * AU_CM);
    assert_ratio("Eq 13", dn, DENSITY_FLUCTUATION_CM3, 0.02);
    assert_ratio(
        "dn/n",
        dn / MEAN_ELECTRON_DENSITY_CM3,
        FRACTIONAL_FLUCTUATION,
        0.05,
    );
}

#[test]
fn eq14_drag_signal_to_noise() {
    assert_ratio("Eq 14", fiducial().snr_drag(), SNR_DRAG, 0.05);
}

#[test]
fn eq15_mass_for_drag_snr_is_eight_times_the_printed_value() {
    // DOES NOT REPRODUCE. The formula of Eq. (15) carries SNR^3 = 27 and
    // gives 3.96e4 g; the printed 4.8e3 g is 3 x 1.6e3 g, i.e. the Eq. (2)
    // prefactor scaled to 0.01c and dn/n = 0.1 and multiplied by 3 rather
    // than 27. The paper's own Eq. (14) gives (3 / 0.085)^3 = 4.4e4 g.
    let s = fiducial();
    let ours = s.mass_for_snr_drag(3.0);
    let ratio = ours / MASS_SNR3_DRAG_G;
    eprintln!("Eq 15: ours {ours:.3e} g, published {MASS_SNR3_DRAG_G:.1e} g, ratio {ratio:.2}");
    assert!((ours / 3.96e4 - 1.0).abs() < 0.01, "{ours}");
    assert!((ratio - 8.25).abs() < 0.1, "{ratio}");
    // Consistent with our own Eq. (14)...
    assert!((ours / (3.0 / s.snr_drag()).powi(3) - 1.0).abs() < 1e-9);
    // ...and with the paper's Eq. (14) to the 10% a cubed 3% allows.
    assert_ratio(
        "Eq 15 from the paper's Eq 14",
        ours,
        (3.0 / SNR_DRAG).powi(3),
        0.12,
    );
    // The printed value is what a factor 3 instead of 27 would give.
    assert_ratio("9x the printed Eq 15", ours, 9.0 * MASS_SNR3_DRAG_G, 0.10);
}

#[test]
fn eq16_eq17_magnetic_signal_to_noise() {
    let s = fiducial();
    assert_ratio("Eq 16", s.snr_magnetic(), SNR_MAGNETIC, 0.05);
    assert_ratio(
        "Eq 17",
        s.mass_for_snr_magnetic(3.0),
        MASS_SNR3_MAGNETIC_G,
        0.05,
    );
}

#[test]
fn speeds_above_which_the_ism_wins() {
    let s = fiducial();
    // "v >~ 0.001c": ours 0.00094c.
    assert_ratio(
        "drag = gravity",
        s.beta_drag_equals_gravity(),
        BETA_DRAG_DOMINATES,
        0.10,
    );
    // "v >~ 0.0055c": ours 0.0053c.
    assert_ratio(
        "magnetic = gravity",
        s.beta_magnetic_equals_gravity(),
        BETA_MAGNETIC_DOMINATES,
        0.05,
    );
}

#[test]
fn figure_readings_at_0_001c() {
    // The text quotes masses read off Figs. 1 and 2 to an order of
    // magnitude ("~10^-3 g", "~10 g"); half a decade is the tolerance.
    let slow = fiducial().with_beta(1.0e-3);
    let close = |ours: f64, published: f64| (ours / published).log10().abs() < 0.5;
    for (b, m) in FIG1_MASS_DRAG_G {
        let ours = slow.with_impact_au(b).critical_mass_drag();
        eprintln!("Fig 1 drag b={b}: ours {ours:.3e} g, paper ~{m:.0e} g");
        assert!(close(ours, m));
    }
    for (b, m) in FIG2_MASS_MAGNETIC_G {
        let ours = slow.with_impact_au(b).mass_for_snr_magnetic(3.0);
        eprintln!("Fig 2 magnetic b={b}: ours {ours:.3e} g, paper ~{m:.0e} g");
        assert!(close(ours, m));
    }
    // Drag-noise curve: b = 50 AU agrees (ours 6e-4 g, paper ~1e-3 g).
    let (b_near, m_near) = FIG2_MASS_DRAG_G[0];
    let near = slow.with_impact_au(b_near).mass_for_snr_drag(3.0);
    eprintln!("Fig 2 drag b={b_near}: ours {near:.3e} g, paper ~{m_near:.0e} g");
    assert!(close(near, m_near));
    // DOES NOT REPRODUCE: at b = 200 AU the text says 20 g; the formula
    // gives 2.5 g (ratio 0.13), and the printed Eq. (15) prefactor would
    // give 0.3 g. The b^6 scaling from the 50 AU reading (4096x) would give
    // 2.5 g from 6e-4 g, so the 20 g reading is inconsistent with the
    // paper's own scaling by about a factor 8.
    let (b_far, m_far) = FIG2_MASS_DRAG_G[1];
    let far = slow.with_impact_au(b_far).mass_for_snr_drag(3.0);
    eprintln!(
        "Fig 2 drag b={b_far}: ours {far:.3} g, paper {m_far} g, ratio {:.3}",
        far / m_far
    );
    assert!((far - 2.53).abs() < 0.05, "{far}");
    assert!((far / near / 4096.0 - 1.0).abs() < 1e-9);
}
