//! Iorio (2016), arXiv:1512.05288, §4.1 / Fig. 1: fixed-direction tide,
//! averaged over Saturn only, with BOTH INPOP10a bounds from Table 4.
//! Both orbits are expressed in the equatorial J2000 frame for the rates.
//! Saturn's exact elements for this figure are not printed: we use the core's
//! DE440 J2000 state, explicitly not a fitted choice of epoch or orientation.

use p9_core::analysis::tidal::OrbitSamples;
use p9_core::constants::{GM_SUN, RAD2DEG};
use p9_core::coords::sky::ecliptic_to_equatorial_matrix;
use p9_core::data::ephemeris_constraint::brown_batygin_orbit;
use p9_core::initial_conditions::planets::saturn_j2000;
use p9_core::types::{cartesian_to_elements, position_at_true_anomaly, P9Params, StateVector};
use p9_core::units::DAYS_PER_CENTURY;
use serde::Serialize;

/// Table 4 INPOP10a, mas per Julian century (central estimate ± uncertainty).
pub const PERIHELION_BOUNDS: [f64; 2] = [-0.5, 0.8];
pub const NODE_BOUNDS: [f64; 2] = [-0.5, 0.3];
/// §4.1 node range, degrees; Fig. 1's two masses are 10 and 15 Earth masses.
pub const NODE_RANGE: [f64; 2] = [100.0, 126.0];
pub const MASSES: [f64; 2] = [10.0, 15.0];
/// Abstract's approximate prose range, NOT a sampled Fig. 1 boundary.
pub const PUBLISHED_ALLOWED_DEG: [f64; 2] = [130.0, 240.0];

#[derive(Debug, Clone, Copy, Serialize)]
pub struct Rates {
    pub perihelion_mas_cy: f64,
    pub node_mas_cy: f64,
}

impl Rates {
    pub fn allowed(self) -> bool {
        (PERIHELION_BOUNDS[0]..=PERIHELION_BOUNDS[1]).contains(&self.perihelion_mas_cy)
            && (NODE_BOUNDS[0]..=NODE_BOUNDS[1]).contains(&self.node_mas_cy)
    }
}

pub struct SaturnTide {
    samples: OrbitSamples,
}

impl Default for SaturnTide {
    fn default() -> Self {
        let body = saturn_j2000();
        let rotation = ecliptic_to_equatorial_matrix();
        let equatorial = StateVector::new(rotation * body.state.pos, rotation * body.state.vel);
        let orbit = cartesian_to_elements(&equatorial, GM_SUN);
        Self {
            samples: OrbitSamples::new(&orbit),
        }
    }
}

impl SaturnTide {
    /// Gauss quadrature in the fixed perturber tide, mas per Julian century.
    pub fn rates(&self, orbit: &P9Params, true_anomaly_deg: f64) -> Rates {
        let geometry = position_at_true_anomaly(orbit, true_anomaly_deg.to_radians());
        let direction = ecliptic_to_equatorial_matrix() * geometry.position / geometry.distance;
        let coefficient = self.samples.rates_per_k(&direction);
        let scale =
            orbit.gm() / geometry.distance.powi(3) * RAD2DEG * 3_600_000.0 * DAYS_PER_CENTURY;
        Rates {
            perihelion_mas_cy: coefficient.varpi * scale,
            node_mas_cy: coefficient.node * scale,
        }
    }
}

#[derive(Serialize)]
pub struct AllowedMap {
    pub mass_earth: f64,
    pub node_deg: Vec<f64>,
    pub anomaly_deg: Vec<f64>,
    /// Rows are node angle, columns true anomaly; both rate bounds applied.
    pub allowed: Vec<Vec<bool>>,
    /// Contiguous allowed f intervals for each node row, preserving holes.
    pub intervals_deg: Vec<Vec<[f64; 2]>>,
    pub node_edges_deg: Vec<[f64; 2]>,
    /// Envelope over node range, not a claim every node permits every angle.
    pub envelope_deg: [f64; 2],
}

/// Sample Fig. 1, retaining the full mask rather than a symmetric arc proxy.
pub fn allowed_map(mass_earth: f64, step_deg: f64) -> AllowedMap {
    assert!(step_deg.is_finite() && step_deg > 0.0 && step_deg <= 1.0);
    assert!(
        ((NODE_RANGE[1] - NODE_RANGE[0]) / step_deg).fract().abs() < 1e-9
            && (360.0 / step_deg).fract().abs() < 1e-9,
        "step must divide the angle ranges exactly"
    );
    let node_deg: Vec<f64> = (0..=((NODE_RANGE[1] - NODE_RANGE[0]) / step_deg).round() as usize)
        .map(|i| NODE_RANGE[0] + i as f64 * step_deg)
        .collect();
    let anomaly_deg: Vec<f64> = (0..=(360.0 / step_deg).round() as usize)
        .map(|i| i as f64 * step_deg)
        .collect();
    let tide = SaturnTide::default();
    let mut envelope = [f64::INFINITY, f64::NEG_INFINITY];
    let allowed: Vec<Vec<bool>> = node_deg
        .iter()
        .map(|node| {
            let orbit = P9Params {
                mass_earth,
                omega_big: node.to_radians(),
                ..brown_batygin_orbit()
            };
            anomaly_deg
                .iter()
                .map(|f| {
                    let yes = tide.rates(&orbit, *f).allowed();
                    if yes {
                        envelope[0] = envelope[0].min(*f);
                        envelope[1] = envelope[1].max(*f);
                    }
                    yes
                })
                .collect()
        })
        .collect();
    let intervals_deg = allowed
        .iter()
        .map(|row| {
            let mut intervals = Vec::new();
            let mut start = None;
            for (i, yes) in row
                .iter()
                .copied()
                .chain(std::iter::once(false))
                .enumerate()
            {
                if yes && start.is_none() {
                    start = Some(i);
                }
                if !yes {
                    if let Some(j) = start.take() {
                        intervals.push([anomaly_deg[j], anomaly_deg[i - 1]]);
                    }
                }
            }
            intervals
        })
        .collect();
    let node_edges_deg = node_deg
        .iter()
        .map(|n| {
            [
                (n - step_deg / 2.0).max(NODE_RANGE[0]),
                (n + step_deg / 2.0).min(NODE_RANGE[1]),
            ]
        })
        .collect();
    assert!(envelope[0].is_finite(), "no allowed grid cells");
    AllowedMap {
        mass_earth,
        node_deg,
        anomaly_deg,
        allowed,
        intervals_deg,
        node_edges_deg,
        envelope_deg: envelope,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_signed_inpop_constraints_are_required() {
        assert!(Rates {
            perihelion_mas_cy: -0.4,
            node_mas_cy: -0.4
        }
        .allowed());
        assert!(!Rates {
            perihelion_mas_cy: -0.6,
            node_mas_cy: 0.0
        }
        .allowed());
        assert!(!Rates {
            perihelion_mas_cy: 0.0,
            node_mas_cy: 0.4
        }
        .allowed());
        assert!(!Rates {
            perihelion_mas_cy: 0.9,
            node_mas_cy: 0.0
        }
        .allowed());
    }

    #[test]
    fn fixed_direction_response_is_linear_in_mass_and_inverse_cube_in_distance() {
        let tide = SaturnTide::default();
        let orbit = brown_batygin_orbit();
        let reference = tide.rates(&orbit, 155.0);
        let heavy = tide.rates(
            &P9Params {
                mass_earth: orbit.mass_earth * 2.0,
                ..orbit
            },
            155.0,
        );
        let far = tide.rates(
            &P9Params {
                a: orbit.a * 2.0,
                ..orbit
            },
            155.0,
        );
        assert!((heavy.perihelion_mas_cy / reference.perihelion_mas_cy - 2.0).abs() < 1e-12);
        assert!((heavy.node_mas_cy / reference.node_mas_cy - 2.0).abs() < 1e-12);
        assert!((far.perihelion_mas_cy / reference.perihelion_mas_cy - 0.125).abs() < 1e-12);
        assert!((far.node_mas_cy / reference.node_mas_cy - 0.125).abs() < 1e-12);
        // Equal heliocentric radii need not give equal directional tides.
        let opposite = tide.rates(&orbit, 360.0 - 155.0);
        assert!((opposite.node_mas_cy - reference.node_mas_cy).abs() > 0.01);
    }

    #[test]
    fn figure_one_envelope_is_converged_but_not_the_abstracts_rough_interval() {
        for mass in MASSES {
            let coarse = allowed_map(mass, 1.0);
            let fine = allowed_map(mass, 0.5);
            eprintln!(
                "{mass} Mearth: coarse {:?}, fine {:?}; abstract {:?}",
                coarse.envelope_deg, fine.envelope_deg, PUBLISHED_ALLOWED_DEG
            );
            for k in 0..2 {
                assert!((coarse.envelope_deg[k] - fine.envelope_deg[k]).abs() <= 1.0);
            }
            // The published Figure 1 includes the aphelion and excludes the
            // perihelion for both masses throughout the node-angle range.
            for row in &fine.allowed {
                assert!(!row[0]);
                assert!(row[360]);
            }
            // The compact film representation must retain disconnected pieces.
            assert!(fine.intervals_deg.iter().any(|segments| segments.len() > 1));
            for (row, segments) in fine.allowed.iter().zip(&fine.intervals_deg) {
                for (f, allowed) in fine.anomaly_deg.iter().zip(row) {
                    assert_eq!(
                        *allowed,
                        segments
                            .iter()
                            .any(|bounds| *f >= bounds[0] && *f <= bounds[1])
                    );
                }
            }
            // A small triangular low-f extension is visible near the top of
            // Figure 1, outside the abstract's approximate 130–240 degrees.
            // Preserve that discrepancy; do not tune to the abstract endpoint.
            assert!(fine.envelope_deg[0] < PUBLISHED_ALLOWED_DEG[0] - 5.0);
        }
    }
}
