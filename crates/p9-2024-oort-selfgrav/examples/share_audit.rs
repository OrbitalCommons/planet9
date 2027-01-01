//! Section 3 share audit: canonical Eq. 4 action, phase, sign and quadrature.
//! Run `cargo run --release -p p9-2024-oort-selfgrav --example share_audit`.
//! The eccentric-anomaly average is an independent quadrature of the same
//! potential; it is not a replacement fit or a new production model.
use p9_2024_oort_selfgrav::hamiltonian::{
    eq4_vertical_action, h_j2, j2_fraction_eq4, HamiltonianParams,
};
use p9_2024_oort_selfgrav::miyamoto_nagai::{orbit_averaged_potential, potential};
use std::f64::consts::PI;
fn main() {
    println!("a_au,q_au,omega_deg,points,i_deg,physical_share,printed_sign_share,eccentric_anomaly_share");
    for (a, q) in [
        (1000., 30.),
        (1000., 30.07),
        (1000., 50.),
        (1000., 75.),
        (5000., 30.),
        (5000., 50.),
    ] {
        let e = 1. - q / a;
        let i = (eq4_vertical_action(a) / (1. - e * e).sqrt())
            .min(1.)
            .acos();
        for omega in [0., PI / 4., PI / 2.] {
            for n in [64, 128, 256, 1024, 4096] {
                let mut p = HamiltonianParams::default_paper();
                p.n_quadrature = n;
                let hj = h_j2(a, e, i, p.j2_eff).abs();
                let hm = orbit_averaged_potential(a, e, i, omega, &p.mn_params, n).abs();
                let mut ecc = 0.;
                for k in 0..4096 {
                    let ee = (k as f64 + 0.5) * 2. * PI / 4096.;
                    let x = a * (ee.cos() - e);
                    let y = a * (1. - e * e).sqrt() * ee.sin();
                    let z = (x * omega.sin() + y * omega.cos()) * i.sin();
                    let r = (x * x + y * y - z * z).sqrt();
                    ecc += potential(r, z, &p.mn_params) * (1. - e * ee.cos()) / 4096.;
                }
                let physical = j2_fraction_eq4(a, q, omega, &p);
                let independent = hj / (hj + ecc.abs());
                if n == 4096 {
                    assert!((physical - independent).abs() < 1e-10);
                }
                println!(
                    "{a},{q},{},{n},{},{},{},{}",
                    omega.to_degrees(),
                    i.to_degrees(),
                    physical,
                    hj / (hm - hj).abs(),
                    independent
                );
            }
        }
    }
}
