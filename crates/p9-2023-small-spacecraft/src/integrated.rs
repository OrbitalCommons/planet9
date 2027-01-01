//! Numerical results behind the Section 3-7 text comparisons.
//! No figure points are digitized. Stationary giant longitudes are unspecified
//! by the paper; all four pre-existing diagnostic phases remain visible.
use crate::flyby::{Case, Flyby};
use crate::orders::{deflection_angle, speed_from_beta};
use crate::perturbations::{drag, giant_planets, magnetic, planet_nine, radiation_pressure};
use crate::reference::{BETA, IMPACTS_AU, IMPACT_AU, SLOWEST_AU_YR};
use p9_core::constants::YEAR_DAYS;
use serde::Serialize;

/// Section 4 prose: outer planets about one order smaller than Planet Nine.
/// An approximate scale, not a tabulated point or an exact validation target.
pub const PUBLISHED_GIANT_RATIO_APPROX: f64 = 0.1;

#[derive(Serialize)]
pub struct ThreeBodyRow {
    pub case: &'static str,
    pub impact_au: f64,
    pub speed_au_year: f64,
    pub transverse_rad: f64,
    pub analytic_two_body_rad: f64,
    pub three_over_two: f64,
}
#[derive(Serialize)]
pub struct ForceRow {
    pub speed_au_year: f64,
    pub signal_rad: f64,
    pub giant_longitudes_deg: [f64; 4],
    pub giant_over_signal: Vec<f64>,
    pub magnetic_rad: f64,
    pub magnetic_over_signal: f64,
    pub drag_transverse_over_signal: f64,
    pub drag_total_over_signal: f64,
    pub radiation_transverse_over_signal: f64,
    pub radiation_total_over_signal: f64,
}
#[derive(Serialize)]
pub struct Integrated {
    pub three_body: Vec<ThreeBodyRow>,
    pub forces: Vec<ForceRow>,
    pub maximum_magnetic_rad: f64,
}
pub fn compute() -> Integrated {
    let speeds = [SLOWEST_AU_YR, 30., 45., speed_from_beta(BETA) * YEAR_DAYS];
    let mut three_body = Vec::new();
    for case in [Case::A, Case::B] {
        for impact in IMPACTS_AU {
            for speed in speeds {
                let f = Flyby::new(case, impact, speed);
                let d = f.deflection(&planet_nine(&f)).transverse;
                let analytic = deflection_angle(f.speed, impact);
                three_body.push(ThreeBodyRow {
                    case: if case == Case::A { "A" } else { "B" },
                    impact_au: impact,
                    speed_au_year: speed,
                    transverse_rad: d,
                    analytic_two_body_rad: analytic,
                    three_over_two: d / analytic,
                });
            }
        }
    }
    let forces: Vec<_> = speeds
        .iter()
        .map(|&speed| {
            let f = Flyby::new(Case::B, IMPACT_AU, speed);
            let signal = f.deflection(&planet_nine(&f)).transverse;
            let longitudes = [0_f64, 90., 180., 270.];
            let giants = longitudes
                .iter()
                .map(|x| f.deflection(&giant_planets(x.to_radians())).transverse / signal)
                .collect();
            let mag = f.deflection(&magnetic()).transverse;
            let drag = f.deflection(&drag());
            let srp = f.deflection(&radiation_pressure());
            ForceRow {
                speed_au_year: speed,
                signal_rad: signal,
                giant_longitudes_deg: longitudes,
                giant_over_signal: giants,
                magnetic_rad: mag,
                magnetic_over_signal: mag / signal,
                drag_transverse_over_signal: drag.transverse / signal,
                drag_total_over_signal: drag.total / signal,
                radiation_transverse_over_signal: srp.transverse / signal,
                radiation_total_over_signal: srp.total / signal,
            }
        })
        .collect();
    let maximum_magnetic_rad = forces.iter().map(|r| r.magnetic_rad).fold(0.0, f64::max);
    Integrated {
        three_body,
        forces,
        maximum_magnetic_rad,
    }
}
