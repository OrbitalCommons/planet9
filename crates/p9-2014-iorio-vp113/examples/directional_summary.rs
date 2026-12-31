//! Audit the directional summary and three uncertainty conventions, without fitting.
use p9_2014_iorio_vp113::{ecliptic_scan, published, Constraint};
use p9_core::constants::DEG2RAD;
use p9_core::types::OrbitalElements;
fn main() {
    let cs = [Constraint::mars(), Constraint::saturn()];
    println!("sigma only, latitude | minimum | median | maximum | fraction >=350 AU");
    for b in [0.0, 5.0, 10.0] {
        let s = ecliptic_scan(&cs, published::REFERENCE_MASS_EARTH, b);
        println!("{b}: {s:?}");
    }
    // JPL approximate positions, Table1, Earth-Moon barycentre J2000 elements.
    // Earth uncertainty: Iorio2012 Fig1=0.016; PP2013 Table4=0.19 mas/cy.
    let earth = OrbitalElements {
        a: 1.00000261,
        e: 0.01671123,
        i: -0.00001531 * DEG2RAD,
        omega_big: 0.0,
        omega: 102.93768193 * DEG2RAD,
        mean_anomaly: 0.0,
    };
    for sigma in [0.016, 0.19] {
        let with_earth = [
            Constraint::mars(),
            Constraint::saturn(),
            Constraint::new("Earth", &earth, sigma),
        ];
        println!(
            "plus Earth, sigma {sigma}: {:?}",
            ecliptic_scan(&with_earth, published::REFERENCE_MASS_EARTH, 0.0)
        );
    }
    for signed in [false, true] {
        let mut distances = Vec::new();
        for l in 0..360 {
            let d = cs
                .iter()
                .zip([-0.020_f64, -0.32])
                .map(|(c, mu)| {
                    let rate =
                        c.rate_mas_cy(published::REFERENCE_MASS_EARTH, 1000.0, l as f64, 0.0);
                    let allowed = if signed {
                        c.bound_mas_cy + mu * rate.signum()
                    } else {
                        c.bound_mas_cy + mu.abs()
                    };
                    1000.0 * (rate.abs() / allowed).cbrt()
                })
                .fold(0.0, f64::max);
            distances.push(d);
        }
        distances.sort_by(f64::total_cmp);
        println!(
            "{}: min {:.6}, median {:.6}, max {:.6}, fraction above350 {:.6}",
            if signed {
                "signed mu +/- sigma"
            } else {
                "abs(mu)+sigma"
            },
            distances[0],
            distances[180],
            distances[359],
            distances.iter().filter(|&&d| d >= 350.0).count() as f64 / 360.0
        );
    }
}
