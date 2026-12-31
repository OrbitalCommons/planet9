//! The two planetary configurations of Table 1.
//!
//! - **Extended**: "the present-day orbits of the giant planets, Jupiter at
//!   5.2 au, Saturn at 9.5 au, Uranus at 19.2 au, and Neptune at 30.1 au"
//!   (Sect. 1). We take `p9_core`'s DE440 J2000 states, whose semimajor axes
//!   are those four numbers.
//! - **Compact**: "a Nice-based configuration ... Jupiter at 5.5 au, Saturn
//!   at 8.1 au, Neptune at 11.5 au, and Uranus at 14.2 au" (Sect. 1; note the
//!   swapped ice giants). The paper gives semimajor axes only. The Nice model
//!   it cites (Tsiganis et al. 2005) starts the planets on nearly circular,
//!   nearly coplanar orbits, so [`compact_planets`] uses `e = 10⁻³` and
//!   `i = 10⁻³ rad` to the disk plane with angles drawn from a seed.

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

use p9_core::constants::{
    GM_JUPITER, GM_NEPTUNE, GM_SATURN, GM_SUN, GM_URANUS, MASS_JUPITER_SOLAR, MASS_NEPTUNE_SOLAR,
    MASS_SATURN_SOLAR, MASS_URANUS_SOLAR, RADIUS_JUPITER_AU, RADIUS_NEPTUNE_AU, RADIUS_SATURN_AU,
    RADIUS_URANUS_AU,
};
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::types::{elements_to_cartesian, MassiveBody, OrbitalElements, StateVector};

use crate::{COMPACT_DISK_AU, EXTENDED_DISK_AU};

/// Semimajor axes of the Extended configuration, J, S, U, N [au] (Table 1).
pub const EXTENDED_PLANET_A_AU: [f64; 4] = [5.2, 9.5, 19.2, 30.1];
/// Semimajor axes of the Compact configuration, J, S, N, U [au] (Table 1).
pub const COMPACT_PLANET_A_AU: [f64; 4] = [5.5, 8.1, 11.5, 14.2];
/// Initial eccentricity and inclination [rad] of the Compact planets. Not in
/// the paper; `10⁻³` is the value we recall from the Nice-model set-up it
/// cites (Tsiganis et al. 2005), which we did not re-read. Exactly coplanar
/// planets, a flat disk and a 0° flyby make the problem two-dimensional, in
/// which point-mass planets can collide head-on (a 5 M_⊙ flyby at 90 au did
/// that to Jupiter and Uranus); any small inclination removes the degeneracy.
pub const COMPACT_PLANET_E: f64 = 1.0e-3;
pub const COMPACT_PLANET_I_RAD: f64 = 1.0e-3;

/// Which Solar System analogue of Table 1.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Model {
    /// Present-day planets, disk 40–1000 au.
    Extended,
    /// Nice-model planets, disk 16–35 au.
    Compact,
}

impl Model {
    /// The four giant planets at `t = 0`, heliocentric. `seed` sets the
    /// orbital phases of the Compact planets and is unused for Extended.
    pub fn planets(self, seed: u64) -> Vec<MassiveBody> {
        match self {
            Model::Extended => giant_planets_j2000(),
            Model::Compact => compact_planets(seed),
        }
    }

    /// Disk edges of Table 1 [au].
    pub fn disk_au(self) -> (f64, f64) {
        match self {
            Model::Extended => EXTENDED_DISK_AU,
            Model::Compact => COMPACT_DISK_AU,
        }
    }
}

/// Jupiter, Saturn, Neptune and Uranus at [`COMPACT_PLANET_A_AU`], prograde,
/// with eccentricity [`COMPACT_PLANET_E`], inclination [`COMPACT_PLANET_I_RAD`]
/// to the disk plane and the three angles drawn from `seed`
/// (two-body elements for `GM_⊙ + GM_planet`).
pub fn compact_planets(seed: u64) -> Vec<MassiveBody> {
    let mut rng = StdRng::seed_from_u64(seed);
    let spec = [
        ("Jupiter", GM_JUPITER, MASS_JUPITER_SOLAR, RADIUS_JUPITER_AU),
        ("Saturn", GM_SATURN, MASS_SATURN_SOLAR, RADIUS_SATURN_AU),
        ("Neptune", GM_NEPTUNE, MASS_NEPTUNE_SOLAR, RADIUS_NEPTUNE_AU),
        ("Uranus", GM_URANUS, MASS_URANUS_SOLAR, RADIUS_URANUS_AU),
    ];
    spec.iter()
        .zip(COMPACT_PLANET_A_AU)
        .map(|(&(name, gm, mass, radius_au), a)| {
            let mut angle = || rng.gen_range(0.0..std::f64::consts::TAU);
            let elements = OrbitalElements {
                a,
                e: COMPACT_PLANET_E,
                i: COMPACT_PLANET_I_RAD,
                omega_big: angle(),
                omega: angle(),
                mean_anomaly: angle(),
            };
            MassiveBody {
                name: name.to_string(),
                gm,
                mass,
                state: elements_to_cartesian(&elements, GM_SUN + gm),
                radius_au,
            }
        })
        .collect()
}

/// Heliocentric position and velocity of the barycentre of the Sun and
/// `planets`, and their total `GM`.
pub fn barycentre(planets: &[MassiveBody]) -> (StateVector, f64) {
    let mu = GM_SUN + planets.iter().map(|b| b.gm).sum::<f64>();
    let mut bary = StateVector::zero();
    for b in planets {
        bary.pos += b.state.pos * (b.gm / mu);
        bary.vel += b.state.vel * (b.gm / mu);
    }
    (bary, mu)
}

/// Heliocentric osculating semimajor axis and eccentricity of a planet
/// (two-body, `GM_⊙ + GM_planet`); `a < 0` if it is unbound.
pub fn planet_orbit(body: &MassiveBody) -> (f64, f64) {
    let mu = GM_SUN + body.gm;
    let r = body.state.pos.norm();
    let energy = 0.5 * body.state.vel.norm_squared() - mu / r;
    let a = -mu / (2.0 * energy);
    let h2 = body.state.pos.cross(&body.state.vel).norm_squared();
    let e = (1.0 - h2 / (mu * a)).max(0.0).sqrt();
    (a, e)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn configurations_have_the_table_1_semimajor_axes() {
        for (body, a) in giant_planets_j2000().iter().zip(EXTENDED_PLANET_A_AU) {
            let (ours, _) = planet_orbit(body);
            assert!((ours / a - 1.0).abs() < 0.01, "{}: {ours}", body.name);
        }
        for (body, a) in compact_planets(3).iter().zip(COMPACT_PLANET_A_AU) {
            let (ours, e) = planet_orbit(body);
            assert!((ours / a - 1.0).abs() < 1e-9, "{}: {ours}", body.name);
            assert!(
                (e / COMPACT_PLANET_E - 1.0).abs() < 1e-6,
                "{}: {e}",
                body.name
            );
        }
    }
}
