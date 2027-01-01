//! The Sect. 6.5 orbit fit, redone from the printed positions.
//!
//! Rowan-Robinson models the candidate's motion as "a parallactic ellipse
//! with major axis parallel to the ecliptic plane, semi-major axis
//! α(arcmin) = 3438/d(AU) ... and the proper motion, which we may
//! approximate as a straight line of length d^-1.5 per year, with position
//! angle (in ecliptic coordinates) θ", and reports d = 225 ± 15 AU,
//! θ = 205 ± 80°, ellipse centre (λ0, β0) = (13.62°, 71.62°) ± 1°.
//!
//! Here the same four-parameter model (d, θ, λ0, β0) is fitted to the
//! three single-HCON positions of Table 1 (B1950 RA/Dec), at the pass
//! epochs of Table 3:
//!
//! - R20593+6413 and R20592+6411 are the cross-scan split detections of one
//!   source on pass 1 (1983 June 28); R20562+6408 is pass 4 (Sept 20). The
//!   paper's "20.3 arcmin in 11.9 weeks" is the pass 1 to pass 4 interval.
//! - The parallactic ellipse is computed exactly: the body sits at
//!   heliocentric distance d in direction u(t), and is seen from Earth
//!   ([`KeplerEarth`]) along d·u(t) − r_Earth(t). This reproduces the
//!   paper's ellipse (semi-major 3438/d arcmin along the ecliptic).
//! - The drift moves u(t) along a great circle at position angle θ
//!   (from ecliptic north through increasing λ). Its rate is the circular
//!   orbital rate 2π d^-1.5 rad/yr ([`Drift::OrbitalRate`]); read literally,
//!   "d^-1.5 per year" in radians would be 2π times slower
//!   ([`Drift::LiteralRadians`]). The orbital rate is the default because
//!   it reproduces the paper's own Table 3 orbit positions to ~0.1 arcmin,
//!   against ~0.6 arcmin for the literal reading (see tests).
//! - Light time (about 1.3 days at 225 AU) and aberration are ignored: they
//!   shift all positions almost equally and are far below the arcminute
//!   scatter.
//!
//! The positional error is not printed. It is estimated from the fit
//! itself: six coordinates, four parameters, so σ² = (sum of squared
//! residuals)/2 per coordinate. In practice the residual is the 1.7 arcmin
//! split between the two pass-1 detections, which a single model point
//! cannot match. The distance interval is the profile-likelihood interval
//! Δχ² = 1 at that σ, minimising over θ and the centre at each d.

use nalgebra::{Matrix2, Vector2, Vector3};
use p9_core::coords::observer::{KeplerEarth, Timescale};
use p9_core::coords::sky::equatorial_to_ecliptic_matrix;
use starfield::constants::B1950;
use starfield::precessionlib::compute_precession;

const ARCMIN_PER_RAD: f64 = 180.0 * 60.0 / std::f64::consts::PI;
const DAYS_PER_YEAR: f64 = 365.25;

/// One single-HCON source of Table 1: name, B1950 RA and Dec (degrees), and
/// the HCON pass (1-4) on which it was detected.
#[derive(Debug, Clone, Copy)]
pub struct Sighting {
    pub name: &'static str,
    pub ra_b1950_deg: f64,
    pub dec_b1950_deg: f64,
    pub pass: usize,
}

/// Table 1 (the "1HCONs" triplet), with passes from Table 2 and Sect. 6.5.
pub const SIGHTINGS: [Sighting; 3] = [
    Sighting {
        name: "R20593+6413",
        ra_b1950_deg: 314.83499,
        dec_b1950_deg: 64.21527,
        pass: 1,
    },
    Sighting {
        name: "R20592+6411",
        ra_b1950_deg: 314.80624,
        dec_b1950_deg: 64.18917,
        pass: 1,
    },
    Sighting {
        name: "R20562+6408",
        ra_b1950_deg: 314.07373,
        dec_b1950_deg: 64.14889,
        pass: 4,
    },
];

/// The four HCON pass epochs (UTC) as printed in Table 3: 1983 June 28
/// 6.7 h, July 13 17.6 h, July 23 23.4 h, Sept 20 5.7 h.
pub const PASS_EPOCHS_UTC: [(i32, u32, u32, u32, u32, f64); 4] = [
    (1983, 6, 28, 6, 42, 0.0),
    (1983, 7, 13, 17, 36, 0.0),
    (1983, 7, 23, 23, 24, 0.0),
    (1983, 9, 20, 5, 42, 0.0),
];

/// Table 3: the paper's preferred-orbit positions (ecliptic J2000 λ, β in
/// degrees) at the four pass epochs.
pub const TABLE3_ORBIT_DEG: [(f64, f64); 4] = [
    (14.4214, 71.5869),
    (14.4063, 71.6551),
    (14.3722, 71.6913),
    (13.7554, 71.8560),
];

/// How the drift rate scales with distance.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Drift {
    /// Circular orbital angular rate, 2π d^-1.5 rad/yr.
    OrbitalRate,
    /// "d^-1.5 per year" read as radians per year.
    LiteralRadians,
}

impl Drift {
    fn rad_per_year(self, distance_au: f64) -> f64 {
        let base = distance_au.powf(-1.5);
        match self {
            Self::OrbitalRate => std::f64::consts::TAU * base,
            Self::LiteralRadians => base,
        }
    }
}

/// Model parameters: distance (AU), drift position angle θ (degrees, from
/// ecliptic north through increasing λ), and the heliocentric direction
/// (λ0, β0) (ecliptic J2000, degrees) at the pass 1 epoch.
#[derive(Debug, Clone, Copy)]
pub struct OrbitParams {
    pub distance_au: f64,
    pub theta_deg: f64,
    pub lon0_deg: f64,
    pub lat0_deg: f64,
}

/// The published fit (Sect. 6.5).
pub const PUBLISHED_FIT: OrbitParams = OrbitParams {
    distance_au: 225.0,
    theta_deg: 205.0,
    lon0_deg: 13.62,
    lat0_deg: 71.62,
};

/// An observed direction (ecliptic J2000 unit vector) at a TDB Julian date,
/// with Earth's heliocentric position (AU) at that date and the local
/// east/north unit vectors used for residuals.
#[derive(Debug, Clone, Copy)]
pub struct Observation {
    pub direction: Vector3<f64>,
    pub jd_tdb: f64,
    pub earth_au: Vector3<f64>,
    east: Vector3<f64>,
    north: Vector3<f64>,
}

impl Observation {
    pub fn new(direction: Vector3<f64>, jd_tdb: f64) -> Self {
        let direction = direction.normalize();
        let (east, north) = local_basis(&direction);
        Self {
            direction,
            jd_tdb,
            earth_au: KeplerEarth::position_at_jd(jd_tdb),
            east,
            north,
        }
    }
}

fn unit(lon_deg: f64, lat_deg: f64) -> Vector3<f64> {
    let (sl, cl) = lon_deg.to_radians().sin_cos();
    let (sb, cb) = lat_deg.to_radians().sin_cos();
    Vector3::new(cb * cl, cb * sl, sb)
}

/// Ecliptic longitude and latitude (degrees) of a vector.
pub fn lon_lat_deg(v: &Vector3<f64>) -> (f64, f64) {
    let n = v.normalize();
    (
        n.y.atan2(n.x).to_degrees().rem_euclid(360.0),
        n.z.asin().to_degrees(),
    )
}

/// Unit vectors toward increasing longitude (east) and latitude (north).
fn local_basis(dir: &Vector3<f64>) -> (Vector3<f64>, Vector3<f64>) {
    let (lon, lat) = lon_lat_deg(dir);
    let (sl, cl) = lon.to_radians().sin_cos();
    let (sb, cb) = lat.to_radians().sin_cos();
    (
        Vector3::new(-sl, cl, 0.0),
        Vector3::new(-sb * cl, -sb * sl, cb),
    )
}

/// TDB Julian date of a UTC calendar epoch.
pub fn jd_tdb(utc: (i32, u32, u32, u32, u32, f64)) -> f64 {
    Timescale::default().utc(utc).tdb()
}

/// B1950 (mean equator and equinox) RA/Dec to an ecliptic-J2000 unit
/// vector, precessing with the IAU 2006 matrix at the B1950 epoch. The FK4
/// E-terms and equinox correction (under 1 arcsec) are far below the IRAS
/// single-HCON scatter and are ignored.
pub fn b1950_to_ecliptic_j2000(ra_deg: f64, dec_deg: f64) -> Vector3<f64> {
    let eq_b1950 = unit(ra_deg, dec_deg);
    let eq_j2000 = compute_precession(B1950).transpose() * eq_b1950;
    equatorial_to_ecliptic_matrix() * eq_j2000
}

/// The Table 1 sightings as observations at their pass epochs.
pub fn table1_observations() -> Vec<Observation> {
    SIGHTINGS
        .iter()
        .map(|s| {
            Observation::new(
                b1950_to_ecliptic_j2000(s.ra_b1950_deg, s.dec_b1950_deg),
                jd_tdb(PASS_EPOCHS_UTC[s.pass - 1]),
            )
        })
        .collect()
}

/// The paper's Table 3 orbit positions as observations.
pub fn table3_observations() -> Vec<Observation> {
    TABLE3_ORBIT_DEG
        .iter()
        .zip(PASS_EPOCHS_UTC)
        .map(|(&(lon, lat), utc)| Observation::new(unit(lon, lat), jd_tdb(utc)))
        .collect()
}

/// Geocentric direction of the model body at `jd`, seen from `earth_au`,
/// with the drift measured from `jd_ref`.
pub fn predicted_direction(
    p: &OrbitParams,
    drift: Drift,
    jd: f64,
    earth_au: &Vector3<f64>,
    jd_ref: f64,
) -> Vector3<f64> {
    let (sl, cl) = p.lon0_deg.to_radians().sin_cos();
    let (sb, cb) = p.lat0_deg.to_radians().sin_cos();
    let c = Vector3::new(cb * cl, cb * sl, sb);
    let east = Vector3::new(-sl, cl, 0.0);
    let north = Vector3::new(-sb * cl, -sb * sl, cb);
    let (st, ct) = p.theta_deg.to_radians().sin_cos();
    let heading = north * ct + east * st;
    let angle = drift.rad_per_year(p.distance_au) * (jd - jd_ref) / DAYS_PER_YEAR;
    let helio = (c * angle.cos() + heading * angle.sin()) * p.distance_au;
    helio - earth_au
}

/// Residuals (arcmin; east then north per observation), model minus
/// observed, in each observation's tangent plane. The drift is measured
/// from the first observation's epoch.
pub fn residuals_arcmin(p: &OrbitParams, drift: Drift, obs: &[Observation]) -> Vec<f64> {
    let jd_ref = obs[0].jd_tdb;
    obs.iter()
        .flat_map(|o| {
            let m = predicted_direction(p, drift, o.jd_tdb, &o.earth_au, jd_ref).normalize();
            let scale = ARCMIN_PER_RAD / m.dot(&o.direction);
            [m.dot(&o.east) * scale, m.dot(&o.north) * scale]
        })
        .collect()
}

fn sum_sq(r: &[f64]) -> f64 {
    r.iter().map(|x| x * x).sum()
}

/// Gauss-Newton on the centre (λ0, β0) with d and θ held fixed.
fn solve_centre(p: &mut OrbitParams, drift: Drift, obs: &[Observation]) -> f64 {
    const STEP_DEG: f64 = 1e-4;
    for _ in 0..12 {
        let r = residuals_arcmin(p, drift, obs);
        let mut jac = [vec![0.0; r.len()], vec![0.0; r.len()]];
        for (k, col) in jac.iter_mut().enumerate() {
            let mut q = *p;
            if k == 0 {
                q.lon0_deg += STEP_DEG;
            } else {
                q.lat0_deg += STEP_DEG;
            }
            let rq = residuals_arcmin(&q, drift, obs);
            for (c, (a, b)) in col.iter_mut().zip(rq.iter().zip(&r)) {
                *c = (a - b) / STEP_DEG;
            }
        }
        let jtj = Matrix2::new(
            jac[0].iter().map(|x| x * x).sum(),
            jac[0].iter().zip(&jac[1]).map(|(a, b)| a * b).sum(),
            jac[0].iter().zip(&jac[1]).map(|(a, b)| a * b).sum(),
            jac[1].iter().map(|x| x * x).sum(),
        );
        let jtr = Vector2::new(
            jac[0].iter().zip(&r).map(|(a, b)| a * b).sum::<f64>(),
            jac[1].iter().zip(&r).map(|(a, b)| a * b).sum::<f64>(),
        );
        let Some(step) = jtj.try_inverse().map(|inv| -(inv * jtr)) else {
            break;
        };
        p.lon0_deg += step.x;
        p.lat0_deg += step.y;
        if step.abs().max() < 1e-9 {
            break;
        }
    }
    sum_sq(&residuals_arcmin(p, drift, obs))
}

/// Step (deg) of the coarse θ pass that precedes the fine θ grid.
const COARSE_THETA_DEG: f64 = 10.0;

/// Grids of the profile fit: distance (AU) and drift position angle (deg).
#[derive(Debug, Clone, Copy)]
pub struct FitGrid {
    pub d_min_au: f64,
    pub d_max_au: f64,
    pub d_step_au: f64,
    pub theta_step_deg: f64,
}

/// 150-330 AU in 0.5 AU steps, θ every 1°.
pub const DEFAULT_GRID: FitGrid = FitGrid {
    d_min_au: 150.0,
    d_max_au: 330.0,
    d_step_au: 0.5,
    theta_step_deg: 1.0,
};

/// Result of the four-parameter fit.
#[derive(Debug, Clone)]
pub struct OrbitFit {
    pub best: OrbitParams,
    /// Sum of squared residuals at the best fit (arcmin²).
    pub ss_min_arcmin2: f64,
    /// Per-coordinate scatter estimated from the fit, sqrt(ss / dof).
    pub sigma_arcmin: f64,
    /// Degrees of freedom: 2 × observations − 4.
    pub dof: usize,
    /// Profile-likelihood 68% interval on d (Δχ² ≤ 1).
    pub d_lo_au: f64,
    pub d_hi_au: f64,
    /// Profile: (d, minimum over θ and centre of the sum of squares).
    pub profile: Vec<(f64, f64)>,
    /// Best-fit residuals (arcmin; east, north per observation).
    pub residuals_arcmin: Vec<f64>,
}

/// Fit (d, θ, λ0, β0) to `obs` by profiling: at each grid d the sum of
/// squares is minimised over θ (a 10° pass, then the grid step around its
/// best) and the centre (Gauss-Newton).
pub fn fit_orbit(obs: &[Observation], drift: Drift, grid: FitGrid) -> OrbitFit {
    assert!(
        obs.len() >= 3,
        "four parameters need at least three positions"
    );
    // The centre starts at the mean observed direction and is then carried
    // over from the previous grid point (warm start).
    let (mut lon_start, mut lat_start) = lon_lat_deg(&obs.iter().map(|o| o.direction).sum());
    let n_d = ((grid.d_max_au - grid.d_min_au) / grid.d_step_au).round() as usize;
    let n_fine = (2.0 * COARSE_THETA_DEG / grid.theta_step_deg).round() as usize;
    let mut profile = Vec::with_capacity(n_d + 1);
    let mut best: Option<(f64, OrbitParams)> = None;
    for i in 0..=n_d {
        let d = grid.d_min_au + i as f64 * grid.d_step_au;
        let mut row_best: Option<(f64, OrbitParams)> = None;
        let try_theta =
            |row_best: &mut Option<(f64, OrbitParams)>, theta_deg, start: (f64, f64)| {
                let mut p = OrbitParams {
                    distance_au: d,
                    theta_deg,
                    lon0_deg: start.0,
                    lat0_deg: start.1,
                };
                let ss = solve_centre(&mut p, drift, obs);
                if row_best.is_none_or(|(s, _)| ss < s) {
                    *row_best = Some((ss, p));
                }
                (p.lon0_deg, p.lat0_deg)
            };
        // Coarse pass over θ every COARSE_THETA_DEG, then the grid step
        // within one coarse step either side of the coarse best.
        for j in 0..(360.0 / COARSE_THETA_DEG) as usize {
            let theta = j as f64 * COARSE_THETA_DEG;
            (lon_start, lat_start) = try_theta(&mut row_best, theta, (lon_start, lat_start));
        }
        let coarse = row_best.expect("theta grid is not empty").1;
        for j in 1..n_fine {
            let theta = coarse.theta_deg + j as f64 * grid.theta_step_deg - COARSE_THETA_DEG;
            try_theta(&mut row_best, theta, (coarse.lon0_deg, coarse.lat0_deg));
        }
        let (ss, mut p) = row_best.expect("theta grid is not empty");
        p.theta_deg = p.theta_deg.rem_euclid(360.0);
        profile.push((d, ss));
        if best.is_none_or(|(s, _)| ss < s) {
            best = Some((ss, p));
        }
    }
    let (ss_min, best) = best.expect("distance grid is not empty");
    let dof = 2 * obs.len() - 4;
    let sigma2 = ss_min / dof as f64;
    let inside: Vec<f64> = profile
        .iter()
        .filter(|(_, ss)| ss - ss_min <= sigma2)
        .map(|(d, _)| *d)
        .collect();
    OrbitFit {
        best,
        ss_min_arcmin2: ss_min,
        sigma_arcmin: sigma2.sqrt(),
        dof,
        d_lo_au: inside.iter().copied().fold(f64::INFINITY, f64::min),
        d_hi_au: inside.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        residuals_arcmin: residuals_arcmin(&best, drift, obs),
        profile,
    }
}

/// Largest offset (arcmin) between the paper's Table 3 positions and our
/// model evaluated at the paper's own published parameters.
pub fn table3_offset_at_published_fit(drift: Drift) -> f64 {
    let r = residuals_arcmin(&PUBLISHED_FIT, drift, &table3_observations());
    r.chunks(2).map(|c| c[0].hypot(c[1])).fold(0.0, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A coarse grid keeps the unit tests quick; the export uses the default.
    const COARSE: FitGrid = FitGrid {
        d_min_au: 150.0,
        d_max_au: 330.0,
        d_step_au: 2.0,
        theta_step_deg: 5.0,
    };

    #[test]
    fn table1_positions_land_on_the_table3_orbit() {
        // Pass 1 mean of the split pair and the pass 4 source lie within a
        // few arcmin of the paper's orbit positions for those passes.
        let obs = table1_observations();
        let t3 = table3_observations();
        let pass1 = (obs[0].direction + obs[1].direction).normalize();
        let sep = |a: &Vector3<f64>, b: &Vector3<f64>| a.angle(b) * ARCMIN_PER_RAD;
        assert!(sep(&pass1, &t3[0].direction) < 1.0);
        assert!(sep(&obs[2].direction, &t3[3].direction) < 1.0);
        // The pair is the 1.7 arcmin split and the hop is 20.3 arcmin (Table 1).
        assert!((sep(&obs[0].direction, &obs[1].direction) - 1.7).abs() < 0.05);
        assert!((sep(&obs[0].direction, &obs[2].direction) - 20.3).abs() < 0.1);
    }

    #[test]
    fn orbital_rate_reading_reproduces_table3_better_than_literal_radians() {
        let orbital = fit_orbit(&table3_observations(), Drift::OrbitalRate, COARSE);
        let literal = fit_orbit(&table3_observations(), Drift::LiteralRadians, COARSE);
        let rms = |f: &OrbitFit| (f.ss_min_arcmin2 / 8.0).sqrt();
        assert!(rms(&orbital) < 0.15, "orbital-rate rms {}", rms(&orbital));
        assert!(rms(&literal) > 3.0 * rms(&orbital));
        // The published parameters themselves put the model within 2 arcmin
        // of every Table 3 position.
        assert!(table3_offset_at_published_fit(Drift::OrbitalRate) < 2.0);
    }

    #[test]
    fn fit_recovers_a_synthetic_orbit() {
        let truth = OrbitParams {
            distance_au: 240.0,
            theta_deg: 120.0,
            lon0_deg: 14.0,
            lat0_deg: 71.6,
        };
        let jd_ref = jd_tdb(PASS_EPOCHS_UTC[0]);
        let obs: Vec<Observation> = PASS_EPOCHS_UTC
            .iter()
            .map(|&utc| {
                let jd = jd_tdb(utc);
                let earth = KeplerEarth::position_at_jd(jd);
                let dir = predicted_direction(&truth, Drift::OrbitalRate, jd, &earth, jd_ref);
                Observation::new(dir, jd)
            })
            .collect();
        let fit = fit_orbit(&obs, Drift::OrbitalRate, COARSE);
        assert!(
            (fit.best.distance_au - 240.0).abs() <= 2.0,
            "{:?}",
            fit.best
        );
        assert!(fit.ss_min_arcmin2 < 0.05);
    }

    #[test]
    fn table1_fit_interval_contains_its_best_fit() {
        let fit = fit_orbit(&table1_observations(), Drift::OrbitalRate, COARSE);
        assert_eq!(fit.dof, 2);
        assert!(fit.d_lo_au <= fit.best.distance_au && fit.best.distance_au <= fit.d_hi_au);
        // The residual floor is the 1.7 arcmin pass-1 split: 1.7²/2.
        assert!(fit.ss_min_arcmin2 > 1.3 && fit.ss_min_arcmin2 < 2.0);
    }
}
