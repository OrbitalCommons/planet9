//! The bodies of the paper's dynamical model and the priors on their masses
//! (Sections 3.2, 3.4 and 4.1, Table 2).
//!
//! The paper queries "the initial states and masses of the 9 massive bodies
//! ... from the JPL Horizons service" at MJD 60000.0, and likewise the
//! states of the 343 asteroids of DE430/DE431, whose masses it takes from
//! Table 12 of Folkner et al. (2014). `data/bodies_mjd60000.csv` archives
//! those Horizons states (fetched once; the header of the file gives the
//! query) with the GM values of the DE430 header, which are that Table 12.

use nalgebra::Vector3;
use p9_core::constants::{EARTH_MASS_SOLAR, GM_SUN};

const BODIES_CSV: &str = include_str!("../data/bodies_mjd60000.csv");

/// MJD of the reference epoch `t_0` (25.0 Feb 2023), Section 3.2.
pub const EPOCH_MJD: f64 = 60_000.0;

/// One body at the reference epoch: barycentric ecliptic J2000 position (AU)
/// and velocity (AU/day), and GM (AU^3/day^2).
#[derive(Debug, Clone)]
pub struct Body {
    pub name: String,
    pub gm: f64,
    pub pos: Vector3<f64>,
    pub vel: Vector3<f64>,
}

impl Body {
    /// Mass in Earth masses.
    pub fn mass_earth(&self) -> f64 {
        self.gm / (GM_SUN * EARTH_MASS_SOLAR)
    }

    /// The IAU number of a numbered minor planet.
    pub fn number(&self) -> Option<u32> {
        self.name.split_whitespace().next()?.parse().ok()
    }
}

/// The archived solar system.
#[derive(Debug, Clone)]
pub struct SolarSystem {
    /// The Sun, then the eight planets (system barycentres) in order.
    pub massive: Vec<Body>,
    /// The Pluto system barycentre.
    pub pluto: Body,
    /// The 343 asteroids of DE430, by decreasing GM.
    pub asteroids: Vec<Body>,
    /// The fourteen large trans-Neptunian objects of Table 2 other than
    /// Pluto (positions only).
    pub tnos: Vec<Body>,
}

impl SolarSystem {
    pub fn archived() -> Self {
        let mut system = Self {
            massive: Vec::new(),
            pluto: Body {
                name: String::new(),
                gm: 0.0,
                pos: Vector3::zeros(),
                vel: Vector3::zeros(),
            },
            asteroids: Vec::new(),
            tnos: Vec::new(),
        };
        for line in BODIES_CSV.lines().filter(|l| !l.starts_with('#')) {
            let f: Vec<&str> = line.split(',').collect();
            let num = |i: usize| -> f64 { f[i].trim().parse().expect("number in bodies file") };
            let body = Body {
                name: f[1].to_string(),
                gm: num(2),
                pos: Vector3::new(num(3), num(4), num(5)),
                vel: Vector3::new(num(6), num(7), num(8)),
            };
            match f[0] {
                "sun" | "planet" => system.massive.push(body),
                "pluto" => system.pluto = body,
                "asteroid" => system.asteroids.push(body),
                "tno" => system.tnos.push(body),
                other => panic!("unknown kind {other}"),
            }
        }
        system
    }
}

/// Table 2: 1-sigma priors on the masses of the eight planets, Mercury to
/// Neptune, Earth masses ("sigma_GM / GM_earth").
pub const PLANET_MASS_PRIOR_EARTH: [f64; 8] = [
    3.0e-9, 1.5e-8, 3.3e-8, 1.3e-8, 2.1e-5, 2.8e-6, 1.1e-5, 2.5e-5,
];
/// Table 2: prior on the mass of the Pluto system, Earth masses.
pub const PLUTO_MASS_PRIOR_EARTH: f64 = 5.2e-6;
/// Table 2: priors on Ceres and Vesta, Earth masses.
pub const CERES_MASS_PRIOR_EARTH: f64 = 9.9e-10;
pub const VESTA_MASS_PRIOR_EARTH: f64 = 3.0e-11;

/// Section 3.2: "The other 18 asteroid priors are taken from the uncertainty
/// of the weighted averages from Baer & Chesley (2008), from which we only
/// leave out 189 Phthia". Asteroid number and 1-sigma mass uncertainty in
/// solar masses, from Table 3 ("Mass/density determinations and weighted
/// averages") of Baer & Chesley (2008), Celest. Mech. Dyn. Astron. 100, 27.
pub const BAER_CHESLEY_2008_SIGMA_SOLAR: [(u32, f64); 18] = [
    (2, 0.13e-10),
    (6, 1.42e-12),
    (7, 1.93e-12),
    (9, 0.24e-11),
    (10, 0.15e-11),
    (11, 0.06e-12),
    (15, 0.08e-11),
    (16, 0.17e-11),
    (17, 0.64e-13),
    (19, 0.76e-12),
    (24, 2.15e-12),
    (29, 0.35e-11),
    (52, 2.21e-12),
    (65, 1.82e-12),
    (88, 1.76e-12),
    (511, 0.30e-11),
    (704, 0.42e-11),
    (804, 1.85e-12),
];

/// Section 3.2: for the other 323 asteroids, "One general rescaling
/// parameter multiplies all the masses simultaneously ... [with] a prior
/// with standard deviation of 20% from unity. The individual masses have
/// independent priors with sigma at 50% of their value."
pub const ASTEROID_GLOBAL_PRIOR: f64 = 0.2;
pub const ASTEROID_INDIVIDUAL_PRIOR: f64 = 0.5;

/// Section 3.2: prior on the mass of each main-belt ring, Earth masses.
pub const MAIN_BELT_RING_PRIOR_EARTH: f64 = 3.3e-5;
/// Section 3.2: each Kuiper-belt ring has "a nominal mass of 1e-2 M_earth"
/// and "a Gaussian prior with a sigma of 50% of its value", Earth masses.
pub const KUIPER_RING_PRIOR_EARTH: f64 = 0.5e-2;
/// Section 3.2: "We then adopt sigma_J2 = 0.05" for a J2 of 2.2e-7. The
/// exponent is not printed; read here as 0.05e-7, the spread of the
/// helioseismic values the paper cites. Units of 1e-7.
pub const J2_PRIOR: f64 = 0.05;

/// Prior on an asteroid's mass as a fraction of its nominal mass if it is
/// one of the twenty with a measured mass, else `None` (it then shares the
/// global rescaling and has the 50% individual prior).
pub fn measured_asteroid_prior(asteroid: &Body) -> Option<f64> {
    let number = asteroid.number()?;
    let sigma_gm = match number {
        1 => CERES_MASS_PRIOR_EARTH * EARTH_MASS_SOLAR * GM_SUN,
        4 => VESTA_MASS_PRIOR_EARTH * EARTH_MASS_SOLAR * GM_SUN,
        n => {
            BAER_CHESLEY_2008_SIGMA_SOLAR
                .iter()
                .find(|(k, _)| *k == n)?
                .1
                * GM_SUN
        }
    };
    Some(sigma_gm / asteroid.gm)
}

/// Table 2: mass uncertainties of the large trans-Neptunian objects other
/// than Pluto, Earth masses, keyed by a string found in the Horizons name.
pub const TNO_MASS_SIGMA_EARTH: [(&str, f64); 14] = [
    ("Eris", 1.4e-5),
    ("Makemake", 1.0e-5),
    ("Haumea", 6.7e-6),
    ("Gonggong", 1.2e-5),
    ("Quaoar", 1.5e-5),
    ("Orcus", 3.2e-7),
    ("Sedna", 8.6e-5),
    ("2013 FY27", 3.9e-5),
    ("Varda", 1.1e-6),
    ("2014 UZ224", 2.2e-5),
    ("2002 AW197", 4.0e-5),
    ("2007 UK126", 5.5e-7),
    ("2002 TX300", 2.1e-6),
    ("Ixion", 3.1e-5),
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn archive_has_every_body_of_the_model() {
        let s = SolarSystem::archived();
        assert_eq!(s.massive.len(), 9);
        assert_eq!(s.asteroids.len(), 343);
        assert_eq!(s.tnos.len(), 14);
        assert!(s.pluto.name.starts_with("Pluto"));
        // Barycentric frame: the momentum of the nine massive bodies is
        // balanced to the level of what Pluto and the asteroids carry.
        let p: Vector3<f64> = s.massive.iter().map(|b| b.gm * b.vel).sum();
        let scale = s.massive[5].gm * s.massive[5].vel.norm();
        assert!(p.norm() / scale < 1e-4, "{}", p.norm() / scale);
        // Twenty asteroids have a measured mass.
        let measured = s
            .asteroids
            .iter()
            .filter(|a| measured_asteroid_prior(a).is_some())
            .count();
        assert_eq!(measured, 20);
        for (key, _) in TNO_MASS_SIGMA_EARTH {
            assert_eq!(s.tnos.iter().filter(|t| t.name.contains(key)).count(), 1);
        }
    }
}
