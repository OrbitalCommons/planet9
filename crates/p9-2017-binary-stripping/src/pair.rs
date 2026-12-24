//! Relative geometry of the pair (474640) 2004 VN112 – 2013 RF98 from the
//! paper's Table 1 (heliocentric, epoch JD 2457800.5, J2000 ecliptic).
//!
//! Directions follow the paper's Sect. 2.1: the orbital pole (unit angular
//! momentum), the perihelion direction (Sun to perihelion point) and the
//! direction of the velocity at perihelion.

use nalgebra::Vector3;
use p9_core::analysis::poles::{pole_separation_deg, pole_vector};
use p9_core::constants::{DEG2RAD, GM_SUN, RAD2DEG};
use p9_core::coords::sky::angular_distance;
use p9_core::types::OrbitalElements;

/// One heliocentric orbit from Table 1, in the paper's units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Table1Orbit {
    pub name: &'static str,
    /// Semi-major axis (AU).
    pub a: f64,
    pub e: f64,
    /// Inclination (deg).
    pub i_deg: f64,
    /// Longitude of the ascending node (deg).
    pub node_deg: f64,
    /// Argument of perihelion (deg).
    pub peri_deg: f64,
    /// Time of perihelion passage (JED).
    pub tau_q_jed: f64,
}

impl Table1Orbit {
    /// Elements at perihelion (mean anomaly 0), radians/AU.
    pub fn elements_at_perihelion(&self) -> OrbitalElements {
        OrbitalElements {
            a: self.a,
            e: self.e,
            i: self.i_deg * DEG2RAD,
            omega_big: self.node_deg * DEG2RAD,
            omega: self.peri_deg * DEG2RAD,
            mean_anomaly: 0.0,
        }
    }

    /// Orbital pole unit vector (ecliptic frame).
    pub fn pole(&self) -> [f64; 3] {
        pole_vector(self.i_deg * DEG2RAD, self.node_deg * DEG2RAD)
    }

    /// Heliocentric position and velocity at perihelion.
    pub fn perihelion_state(&self) -> (Vector3<f64>, Vector3<f64>) {
        let s = self.elements_at_perihelion().to_state_vector(GM_SUN);
        (s.pos, s.vel)
    }

    /// Aphelion distance Q = a (1 + e) in AU.
    pub fn aphelion(&self) -> f64 {
        self.a * (1.0 + self.e)
    }
}

/// (474640) 2004 VN112, Table 1 heliocentric nominal solution.
pub const VN112: Table1Orbit = Table1Orbit {
    name: "(474640) 2004 VN112",
    a: 316.4,
    e: 0.8505,
    i_deg: 25.5848,
    node_deg: 65.9893,
    peri_deg: 327.061,
    tau_q_jed: 2_455_069.0,
};

/// 2013 RF98, Table 1 heliocentric nominal solution.
pub const RF98: Table1Orbit = Table1Orbit {
    name: "2013 RF98",
    a: 349.0,
    e: 0.897,
    i_deg: 29.572,
    node_deg: 67.596,
    peri_deg: 311.8,
    tau_q_jed: 2_455_125.0,
};

/// Relative orbital differences and angular separations of a pair.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PairGeometry {
    pub delta_a: f64,
    pub delta_e: f64,
    pub delta_i_deg: f64,
    pub delta_node_deg: f64,
    pub delta_peri_deg: f64,
    pub delta_tau_q_days: f64,
    /// Angle between orbital poles (deg).
    pub pole_sep_deg: f64,
    /// Angle between perihelion directions (deg).
    pub perihelion_sep_deg: f64,
    /// Angle between the velocity directions at perihelion (deg).
    pub velocity_sep_deg: f64,
}

/// Absolute angular difference folded into [0, 180] deg.
fn angle_diff_deg(x: f64, y: f64) -> f64 {
    let d = (x - y).rem_euclid(360.0);
    d.min(360.0 - d)
}

/// Relative geometry of two Table 1 orbits.
pub fn pair_geometry(p: &Table1Orbit, s: &Table1Orbit) -> PairGeometry {
    let (rp, vp) = p.perihelion_state();
    let (rs, vs) = s.perihelion_state();
    PairGeometry {
        delta_a: (p.a - s.a).abs(),
        delta_e: (p.e - s.e).abs(),
        delta_i_deg: angle_diff_deg(p.i_deg, s.i_deg),
        delta_node_deg: angle_diff_deg(p.node_deg, s.node_deg),
        delta_peri_deg: angle_diff_deg(p.peri_deg, s.peri_deg),
        delta_tau_q_days: (p.tau_q_jed - s.tau_q_jed).abs(),
        pole_sep_deg: pole_separation_deg(p.pole(), s.pole()),
        perihelion_sep_deg: angular_distance(&rp, &rs) * RAD2DEG,
        velocity_sep_deg: angular_distance(&vp, &vs) * RAD2DEG,
    }
}
