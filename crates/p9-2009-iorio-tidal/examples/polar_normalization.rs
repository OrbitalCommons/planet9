//! Audit Table 2 against printed Eqs. 20/37 and Table 1; no normalization fitted.
use p9_2009_iorio_tidal::bounds::{implied_rate, min_distance_au, Allowance, MAS_PER_CY};
use p9_2009_iorio_tidal::precession::{direction, PerihelionResponse};
use p9_2009_iorio_tidal::reference::{mars, CANDIDATES};
use p9_core::constants::GM_SUN;
use std::f64::consts::FRAC_PI_2;

fn main() {
    let orbit = mars();
    let n = orbit.mean_motion(GM_SUN);
    let s = (1.0 - orbit.e * orbit.e).sqrt();
    let hooke = -1.5 * s / n;
    let printed = hooke
        + 2.25 * s * orbit.i.sin().powi(2) / n * (1.0 + 5.0 / 3.0 * (2.0 * orbit.omega).cos());
    let physical = PerihelionResponse::new(&orbit).coefficient(&direction(0.0, FRAC_PI_2));
    println!("coefficient days: printed20+37 {printed:.9}; force-average {physical:.9}");
    println!("body | Table2AU | printed .4/.5/.6 mas/cy AU | physical signed interval AU | implied allowance mas/cy");
    for body in CANDIDATES {
        let printed_d: Vec<_> = [0.4, 0.5, 0.6]
            .iter()
            .map(|allowance| min_distance_au(body.gm, allowance * MAS_PER_CY / printed.abs()))
            .collect();
        println!(
            "{} | {} | {:.6?} | {:.6} | {:.9}",
            body.label,
            body.z_axis_au,
            printed_d,
            min_distance_au(body.gm, Allowance::mars().k_max(physical)),
            implied_rate(body.gm, body.z_axis_au, physical) / MAS_PER_CY
        );
    }
}
