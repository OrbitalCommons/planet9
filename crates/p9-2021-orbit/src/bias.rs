//! The detection-ensemble observational bias of Brown (2017) and Brown &
//! Batygin (2019, "BB19"), as used by Brown & Batygin (2021, Section 3).
//!
//! For each sample object j with (a, e, H)_j the bias B_j(i, varpi, Omega)
//! is the relative probability that the object would have been found with
//! those orbital angles, given the ensemble U of all known KBO detections.
//! Every catalogued KBO discovery is treated as a survey pointing that could
//! have found a "sibling" of object j: same (a, e, H), placed at the
//! discovery's heliocentric sky position, moving in any direction psi
//! around that position (uniform). The position and the direction fix the
//! sibling's orbital pole (i, Omega) and its argument of latitude; for each
//! longitude of perihelion varpi the true anomaly, the heliocentric
//! distance and so the magnitude follow. Whenever the sibling would be at
//! least as bright as the actual discovery, the discovery adds its weight to
//! the (i, varpi, Omega) cell of the sibling (BB19 Section 3; Brown 2017
//! Section 3). Because the sibling's distance depends on varpi only through
//! cos f, the detectable longitudes of perihelion for one (discovery, psi)
//! pair form a single arc, which is how the map is filled.
//!
//! Inputs and the caveats Brown (2017) and BB19 apply:
//!
//! - **Ensemble U.** The MPC List Of Transneptunian Objects as archived on
//!   2021-08-28, eight days after the paper's sample date
//!   (`data/mpc_kbo_discoveries.psv`): discovery date, site, H and the
//!   2021 orbit of every object with a >= 40 AU discovered by 2021-08-20.
//!   (Today's list adds ~1,050 such objects announced later, mostly DES;
//!   with them the chance falls from 0.94% to 0.78%.) The discovery
//!   position is the orbit propagated (two-body, heliocentric) to the
//!   discovery date; the discovery magnitude is H + 5 log10(r (r - 1)), the
//!   opposition magnitude used for the siblings too. The MPC observation
//!   records the authors read (actual discovery astrometry and photometry)
//!   are not part of the list.
//! - **Plutinos** are removed by the a >= 40 AU cut (Brown 2017).
//! - **Multi-opposition orbits only** (Brown 2017), judged on today's arcs.
//! - **Discovery distance r > 30 AU** removes near-Earth-object surveys that
//!   cannot see slow movers (Brown 2017).
//! - **Siblings beyond 90 AU are undetectable** (Brown 2017's bound on what
//!   any survey's motion window could see).
//! - **Latitude correction.** Discoveries are weighted by the inverse of
//!   the expected KBO sky density at their ecliptic latitude, computed for
//!   circular orbits from the Brown (2001) all-object inclination
//!   distribution sin i [0.83 exp(-i^2/2(2.6 deg)^2) + 0.17 exp(-i^2/2(15 deg)^2)]
//!   (Brown 2017; the 2001 Table 1 fit, as Brown 2017's refit is not
//!   printed).
//! - **Sheppard et al. (2016) survey weight.** That survey tracked only
//!   objects found beyond 50 AU, so each of its distant discoveries stands
//!   for many unreported closer ones. BB19 weight them by the ratio of all
//!   (a > 40, r > 30 AU, |beta| > 5 deg, non-DECam) discoveries to those of
//!   them found beyond 50 AU; [`sheppard_weight_ratio`] computes that ratio
//!   from the same table (BB19: 362/35 = 10 as of 2018-07-01).
//!
//! The map is binned at 2 degrees in i (0-90; retrograde siblings carry
//! prior weight below 1e-7 under the paper's sigma = 16 deg inclination
//! distribution and are dropped), varpi and Omega. The paper smooths to
//! 1 degree; 2 degrees keeps eleven maps at 64 MB.

use rayon::prelude::*;

use p9_core::constants::{DEG2RAD, GM_SUN, RAD2DEG, TWO_PI};
use p9_core::data::etno::Etno;
use p9_core::data::refresh::calendar_to_jd;
use p9_core::types::{elements_to_cartesian, OrbitalElements};

/// The archived MPC discovery table (see the file header for provenance).
const DISCOVERY_TABLE: &str = include_str!("../data/mpc_kbo_discoveries.psv");

/// Inclination bins: 2 deg wide, 0-90 deg.
pub const N_I: usize = 45;
/// varpi and Omega bins: 2 deg wide, 0-360 deg.
pub const N_ANG: usize = 180;
/// Bin width (degrees) in every dimension.
pub const BIN_DEG: f64 = 2.0;

/// The BB21 sample date: the ensemble U is the detections reported by then.
pub const BB21_CUTOFF: (i32, u32, u32) = (2021, 8, 20);
/// The BB19 ensemble date (for the Sheppard ratio check against BB19).
pub const BB19_CUTOFF: (i32, u32, u32) = (2018, 7, 1);

/// Brown (2001) Table 1, all objects: narrow-component amplitude and the
/// two Gaussian widths (degrees) of f(i) = sin i [a N(sigma1) + (1-a) N(sigma2)].
pub const BROWN_2001_ALL: (f64, f64, f64) = (0.83, 2.6, 15.0);

/// DECam first light; discoveries from CTIO (807) after this date and all
/// W84 discoveries are DECam, which BB19 exclude from the Sheppard ratio.
const DECAM_FIRST_LIGHT: (i32, u32, u32) = (2012, 9, 12);

/// One row of the MPC discovery table, with its propagated discovery
/// position.
#[derive(Debug, Clone)]
pub struct Discovery {
    pub designation: String,
    pub jd: f64,
    pub site: String,
    pub h: f64,
    pub a: f64,
    pub oppositions: u32,
    pub sheppard: bool,
    /// Heliocentric ecliptic unit vector at discovery.
    pub direction: [f64; 3],
    /// Heliocentric distance at discovery (AU).
    pub r: f64,
}

impl Discovery {
    /// Ecliptic latitude at discovery (radians).
    pub fn latitude(&self) -> f64 {
        self.direction[2].clamp(-1.0, 1.0).asin()
    }

    /// Opposition magnitude at discovery, H + 5 log10(r (r - 1)).
    pub fn magnitude(&self) -> f64 {
        opposition_magnitude(self.h, self.r)
    }

    fn is_decam(&self) -> bool {
        self.site == "W84" || (self.site == "807" && self.jd >= jd_of(DECAM_FIRST_LIGHT))
    }
}

/// Opposition magnitude of a body of absolute magnitude `h` at heliocentric
/// distance `r` (AU), with Delta = r - 1 and no phase term.
pub fn opposition_magnitude(h: f64, r: f64) -> f64 {
    h + 5.0 * (r * (r - 1.0)).log10()
}

fn jd_of(date: (i32, u32, u32)) -> f64 {
    calendar_to_jd(date.0, date.1, date.2 as f64)
}

fn parse_date(s: &str) -> (i32, u32, u32) {
    let mut it = s.split('-');
    let y = it.next().and_then(|v| v.parse().ok()).expect("year");
    let m = it.next().and_then(|v| v.parse().ok()).expect("month");
    let d = it.next().and_then(|v| v.parse().ok()).expect("day");
    (y, m, d)
}

/// All rows of the archived MPC table discovered on or before `cutoff`,
/// with their heliocentric discovery positions.
pub fn discoveries(cutoff: (i32, u32, u32)) -> Vec<Discovery> {
    let cutoff_jd = jd_of(cutoff);
    DISCOVERY_TABLE
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .filter_map(|line| {
            let f: Vec<&str> = line.split('|').collect();
            assert_eq!(f.len(), 13, "malformed discovery row: {line}");
            let num = |k: usize| -> f64 { f[k].parse().expect("numeric field") };
            let jd = jd_of(parse_date(f[1]));
            if jd > cutoff_jd {
                return None;
            }
            let epoch = f[4];
            let epoch_jd = calendar_to_jd(
                epoch[0..4].parse().expect("epoch year"),
                epoch[4..6].parse().expect("epoch month"),
                epoch[6..8].parse::<f64>().expect("epoch day"),
            );
            let a = num(5);
            let n = (GM_SUN / (a * a * a)).sqrt();
            let elements = OrbitalElements {
                a,
                e: num(6),
                i: num(7) * DEG2RAD,
                omega_big: num(8) * DEG2RAD,
                omega: num(9) * DEG2RAD,
                mean_anomaly: (num(10) * DEG2RAD + n * (jd - epoch_jd)).rem_euclid(TWO_PI),
            };
            let pos = elements_to_cartesian(&elements, GM_SUN).pos;
            let r = pos.norm();
            Some(Discovery {
                designation: f[0].to_string(),
                jd,
                site: f[2].to_string(),
                h: num(3),
                a,
                oppositions: f[11].parse().expect("oppositions"),
                sheppard: f[12] == "1",
                direction: [pos.x / r, pos.y / r, pos.z / r],
                r,
            })
        })
        .collect()
}

/// Settings of the bias construction. [`BiasConfig::paper`] is Brown
/// (2017) / BB19 as described in the module docs.
#[derive(Debug, Clone, Copy)]
pub struct BiasConfig {
    /// Directions of motion sampled around each discovery position.
    pub n_psi: usize,
    /// Minimum heliocentric distance of a usable discovery (AU).
    pub discovery_r_min: f64,
    /// Farthest detectable sibling (AU).
    pub sibling_r_max: f64,
    /// Minimum number of oppositions of a usable discovery.
    pub min_oppositions: u32,
    /// Weight discoveries by the inverse KBO sky density at their latitude.
    pub latitude_correction: bool,
    /// Weight of each distant (r > 50 AU) Sheppard et al. discovery;
    /// `None` computes the BB19 ratio from the table.
    pub sheppard_weight: Option<f64>,
    /// Weight each detectable sibling by the time it spends per unit
    /// longitude (proportional to r^2), as a uniform-in-mean-anomaly
    /// population would (Brown 2017's construction). BB19 add one per
    /// sibling (`false`, the paper setting).
    pub time_weighted: bool,
}

impl BiasConfig {
    /// Brown (2017) / BB19 settings, 0.5 deg steps in psi.
    pub fn paper() -> Self {
        Self {
            n_psi: 720,
            discovery_r_min: 30.0,
            sibling_r_max: 90.0,
            min_oppositions: 2,
            latitude_correction: true,
            sheppard_weight: None,
            time_weighted: false,
        }
    }

    /// Same physics, 2 deg steps in psi (the map bin width); for tests.
    pub fn fast() -> Self {
        Self {
            n_psi: 180,
            ..Self::paper()
        }
    }
}

/// Discoveries usable under the Brown (2017) cuts.
fn usable<'a>(d: &'a [Discovery], config: &BiasConfig) -> impl Iterator<Item = &'a Discovery> {
    let (r_min, n_opp) = (config.discovery_r_min, config.min_oppositions);
    d.iter()
        .filter(move |k| k.a >= 40.0 && k.oppositions >= n_opp && k.r > r_min)
}

/// BB19's Sheppard et al. (2016) weight: usable discoveries at |beta| > 5
/// deg, excluding DECam, divided by those of them beyond 50 AU. Returns
/// (all, distant).
pub fn sheppard_counts(d: &[Discovery], config: &BiasConfig) -> (usize, usize) {
    let sel: Vec<&Discovery> = usable(d, config)
        .filter(|k| k.latitude().abs() > 5.0 * DEG2RAD && !k.is_decam())
        .collect();
    let distant = sel.iter().filter(|k| k.r > 50.0).count();
    (sel.len(), distant)
}

/// The BB19 ratio (all / distant) from [`sheppard_counts`].
pub fn sheppard_weight_ratio(d: &[Discovery], config: &BiasConfig) -> f64 {
    let (all, distant) = sheppard_counts(d, config);
    all as f64 / distant as f64
}

/// Relative sky density of KBOs per unit solid angle at ecliptic latitude
/// `beta` (radians), for circular orbits with the Brown (2001) all-object
/// inclination distribution. Proportional to
/// integral_{|beta|}^{pi/2} f(i) / sqrt(sin^2 i - sin^2 beta) di.
pub fn kbo_sky_density(beta: f64) -> f64 {
    let (amp, s1, s2) = BROWN_2001_ALL;
    let (s1, s2) = (s1 * DEG2RAD, s2 * DEG2RAD);
    let f = |i: f64| {
        i.sin()
            * (amp * (-i * i / (2.0 * s1 * s1)).exp()
                + (1.0 - amp) * (-i * i / (2.0 * s2 * s2)).exp())
    };
    let b = beta.abs().min(0.5 * std::f64::consts::PI - 1e-9);
    let sb2 = b.sin().powi(2);
    // i = b + t^2 removes the inverse-square-root endpoint singularity.
    let t_max = (0.5 * std::f64::consts::PI - b).sqrt();
    let n = 4000;
    let dt = t_max / n as f64;
    (0..n)
        .map(|k| {
            let t = (k as f64 + 0.5) * dt;
            let i = b + t * t;
            let den = (i.sin().powi(2) - sb2).max(1e-300).sqrt();
            f(i) * 2.0 * t / den * dt
        })
        .sum()
}

/// A usable discovery with its weight and magnitude, ready for the map.
#[derive(Debug, Clone, Copy)]
pub struct WeightedDiscovery {
    pub direction: [f64; 3],
    pub r: f64,
    pub magnitude: f64,
    pub weight: f64,
}

/// The weighted ensemble U under `config` (cuts, latitude weight,
/// Sheppard weight). Also returns the Sheppard weight used.
pub fn weighted_ensemble(d: &[Discovery], config: &BiasConfig) -> (Vec<WeightedDiscovery>, f64) {
    let w_shep = config
        .sheppard_weight
        .unwrap_or_else(|| sheppard_weight_ratio(d, config));
    // Tabulate the latitude density once (0.25 deg steps, linear interp).
    let n_tab = 361;
    let tab: Vec<f64> = (0..n_tab)
        .map(|k| kbo_sky_density(k as f64 * 0.25 * DEG2RAD))
        .collect();
    let density = |beta: f64| {
        let x = (beta.abs() * RAD2DEG / 0.25).min((n_tab - 1) as f64 - 1e-9);
        let k = x.floor() as usize;
        let t = x - k as f64;
        tab[k] * (1.0 - t) + tab[k + 1] * t
    };
    let rho0 = tab[0];
    let ens = usable(d, config)
        .map(|k| {
            let mut weight = 1.0;
            if config.latitude_correction {
                weight *= rho0 / density(k.latitude());
            }
            if k.sheppard && k.r > 50.0 {
                weight *= w_shep;
            }
            WeightedDiscovery {
                direction: k.direction,
                r: k.r,
                magnitude: k.magnitude(),
                weight,
            }
        })
        .collect();
    (ens, w_shep)
}

/// Bias map B_j(i, varpi, Omega) for one object: un-normalized detection
/// weight per 2 x 2 x 2 deg cell.
#[derive(Debug, Clone)]
pub struct BiasMap {
    pub name: String,
    /// `cells[(ii * N_ANG + iw) * N_ANG + io]`: inclination bin ii,
    /// varpi bin iw, Omega bin io.
    pub cells: Vec<f32>,
    mean: f64,
}

#[inline]
pub fn cell_index(ii: usize, iw: usize, io: usize) -> usize {
    (ii * N_ANG + iw) * N_ANG + io
}

/// Bin centre (radians) of bin `k` of width [`BIN_DEG`].
#[inline]
pub fn bin_centre(k: usize) -> f64 {
    (k as f64 + 0.5) * BIN_DEG * DEG2RAD
}

impl BiasMap {
    pub fn new(name: impl Into<String>, cells: Vec<f32>) -> Self {
        assert_eq!(cells.len(), N_I * N_ANG * N_ANG);
        let mean = cells.iter().map(|&c| c as f64).sum::<f64>() / cells.len() as f64;
        Self {
            name: name.into(),
            cells,
            mean,
        }
    }

    /// Total weight.
    pub fn total(&self) -> f64 {
        self.cells.iter().map(|&c| c as f64).sum()
    }

    /// Weight at (i, varpi, Omega) radians (nearest cell), relative to the
    /// mean cell weight; 0 for retrograde i.
    pub fn relative_at(&self, i: f64, varpi: f64, omega_big: f64) -> f64 {
        let ii = (i * RAD2DEG / BIN_DEG).floor();
        if !(0.0..N_I as f64).contains(&ii) {
            return 0.0;
        }
        let ang =
            |x: f64| ((x.rem_euclid(TWO_PI) * RAD2DEG / BIN_DEG).floor() as usize).min(N_ANG - 1);
        self.cells[cell_index(ii as usize, ang(varpi), ang(omega_big))] as f64 / self.mean
    }

    /// Projection onto varpi with the inclination prior
    /// exp(-i^2 / 2 sigma_i^2) applied (the paper's Figure 1, blue), unit
    /// maximum.
    pub fn varpi_marginal(&self, sigma_i: f64) -> Vec<f64> {
        let mut out = vec![0.0; N_ANG];
        for ii in 0..N_I {
            let w = inclination_prior_weight(bin_centre(ii), sigma_i);
            for (iw, o) in out.iter_mut().enumerate() {
                let base = cell_index(ii, iw, 0);
                *o += w * self.cells[base..base + N_ANG]
                    .iter()
                    .map(|&c| c as f64)
                    .sum::<f64>();
            }
        }
        let max = out.iter().cloned().fold(0.0, f64::max);
        out.iter().map(|v| v / max).collect()
    }
}

/// The paper's significance-test inclination distribution relative to an
/// isotropic pole: sin i exp(-i^2/2 sigma^2) / sin i.
pub fn inclination_prior_weight(i: f64, sigma_i: f64) -> f64 {
    (-i * i / (2.0 * sigma_i * sigma_i)).exp()
}

/// Build the bias map of one object from a weighted ensemble.
pub fn object_bias(object: &Etno, ensemble: &[WeightedDiscovery], config: &BiasConfig) -> BiasMap {
    let mut cells = vec![0.0f32; N_I * N_ANG * N_ANG];
    let (a, e, h) = (object.a, object.e, object.h_mag);
    let p = a * (1.0 - e * e);
    let bin = BIN_DEG * DEG2RAD;
    for k in ensemble {
        // Farthest distance at which the sibling is as bright as the
        // discovery, capped at the 90 AU motion limit.
        // H + 5 log10(r (r - 1)) <= m_k  <=>  r (r - 1) <= 10^((m_k - H)/5).
        let x = 10f64.powf((k.magnitude - h) / 5.0);
        let r_lim = (0.5 * (1.0 + (1.0 + 4.0 * x).sqrt())).min(config.sibling_r_max);
        let c = (p / r_lim - 1.0) / e;
        if c > 1.0 {
            continue;
        }
        let f_max = if c <= -1.0 {
            std::f64::consts::PI
        } else {
            c.acos()
        };
        let [ux, uy, uz] = k.direction;
        let lam = uy.atan2(ux);
        let (sl, cl) = lam.sin_cos();
        let (sb, cb) = (uz, (1.0 - uz * uz).max(0.0).sqrt());
        let e_lam = [-sl, cl, 0.0];
        let e_bet = [-sb * cl, -sb * sl, cb];
        let w = k.weight as f32;
        for m in 0..config.n_psi {
            let psi = (m as f64 + 0.5) * TWO_PI / config.n_psi as f64;
            let (sp, cp) = psi.sin_cos();
            let t = [
                cp * e_lam[0] + sp * e_bet[0],
                cp * e_lam[1] + sp * e_bet[1],
                cp * e_lam[2] + sp * e_bet[2],
            ];
            // Orbit normal n = u x t.
            let n = [
                uy * t[2] - uz * t[1],
                uz * t[0] - ux * t[2],
                ux * t[1] - uy * t[0],
            ];
            if n[2] <= 0.0 {
                continue; // retrograde sibling
            }
            let i = n[2].min(1.0).acos();
            let ii = (i / bin) as usize;
            if ii >= N_I {
                continue;
            }
            let node_norm = (n[0] * n[0] + n[1] * n[1]).sqrt();
            if node_norm < 1e-12 {
                continue;
            }
            let (nx, ny) = (-n[1] / node_norm, n[0] / node_norm);
            let omega_big = n[0].atan2(-n[1]).rem_euclid(TWO_PI);
            // Argument of latitude: from the node to u, in the direction of
            // motion; (n x N) . u gives the sine.
            let cos_u = nx * ux + ny * uy;
            let nxn = [-n[2] * ny, n[2] * nx, n[0] * ny - n[1] * nx];
            let sin_u = nxn[0] * ux + nxn[1] * uy + nxn[2] * uz;
            let theta = omega_big + sin_u.atan2(cos_u);
            let io = ((omega_big / bin) as usize).min(N_ANG - 1);
            // varpi bins whose centres lie within f_max of theta.
            let (lo, hi) = if f_max >= std::f64::consts::PI {
                (0, N_ANG as i64 - 1)
            } else {
                (
                    ((theta - f_max) / bin - 0.5).ceil() as i64,
                    ((theta + f_max) / bin - 0.5).floor() as i64,
                )
            };
            for b in lo..=hi {
                let iw = b.rem_euclid(N_ANG as i64) as usize;
                let wt = if config.time_weighted {
                    // dM/dtheta is proportional to r^2: time spent per unit
                    // longitude at the sibling's true anomaly.
                    let f = theta - (b as f64 + 0.5) * bin;
                    w * (1.0 / (1.0 + e * f.cos())).powi(2) as f32
                } else {
                    w
                };
                cells[cell_index(ii, iw, io)] += wt;
            }
        }
    }
    BiasMap::new(object.name, cells)
}

/// Bias maps for every object of `sample` (parallel over objects).
pub fn sample_biases(
    sample: &[Etno],
    ensemble: &[WeightedDiscovery],
    config: &BiasConfig,
) -> Vec<BiasMap> {
    sample
        .par_iter()
        .map(|o| object_bias(o, ensemble, config))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sample::BB21_SAMPLE;

    #[test]
    fn archived_list_parses_and_holds_the_sample() {
        let d = discoveries(BB21_CUTOFF);
        assert_eq!(d.len(), 2065);
        for o in &BB21_SAMPLE {
            assert!(
                d.iter().any(|k| k.designation == o.name),
                "{} missing",
                o.name
            );
        }
        // Propagated discovery distances against the discovery papers:
        // Sedna ~90 AU (Brown et al. 2004), 2012 VP113 ~83 AU (Trujillo &
        // Sheppard 2014).
        let r = |name: &str| d.iter().find(|k| k.designation == name).unwrap().r;
        assert!(
            (r("2003 VB12") - 89.6).abs() < 1.0,
            "Sedna {}",
            r("2003 VB12")
        );
        assert!(
            (r("2012 VP113") - 83.0).abs() < 1.0,
            "VP113 {}",
            r("2012 VP113")
        );
    }

    #[test]
    fn sky_density_falls_with_latitude() {
        let at = |deg: f64| kbo_sky_density(deg * DEG2RAD);
        assert!(at(0.0) > at(2.0) && at(2.0) > at(10.0) && at(10.0) > at(30.0));
        // At the plane the integral is closed form:
        // sqrt(pi/2) [a sigma1 + (1 - a) sigma2] (radians) = 0.10298.
        let (amp, s1, s2) = BROWN_2001_ALL;
        let exact = (0.5 * std::f64::consts::PI).sqrt() * (amp * s1 + (1.0 - amp) * s2) * DEG2RAD;
        assert!(
            (at(0.0) - exact).abs() / exact < 1e-3,
            "{} vs {exact}",
            at(0.0)
        );
        assert!(at(0.0) / at(10.0) > 2.0);
    }

    /// One discovery on the ecliptic at longitude 0: a high-e sibling is
    /// only bright enough near perihelion, so its detectable perihelion
    /// longitudes cluster around 0, not 180 degrees.
    #[test]
    fn single_discovery_favours_perihelion_at_the_pointing() {
        let object = Etno {
            name: "test",
            a: 300.0,
            e: 0.85,
            i_deg: 10.0,
            omega_deg: 0.0,
            omega_big_deg: 0.0,
            h_mag: 6.0,
        };
        let disc = WeightedDiscovery {
            direction: [1.0, 0.0, 0.0],
            r: 40.0,
            magnitude: opposition_magnitude(6.0, 50.0),
            weight: 1.0,
        };
        let map = object_bias(&object, &[disc], &BiasConfig::fast());
        let near: f64 = (0..N_I)
            .flat_map(|ii| (0..N_ANG).map(move |io| (ii, io)))
            .map(|(ii, io)| {
                map.cells[cell_index(ii, 0, io)] as f64
                    + map.cells[cell_index(ii, N_ANG - 1, io)] as f64
            })
            .sum();
        let far: f64 = (0..N_I)
            .flat_map(|ii| (0..N_ANG).map(move |io| (ii, io)))
            .map(|(ii, io)| map.cells[cell_index(ii, N_ANG / 2, io)] as f64)
            .sum();
        assert!(near > 0.0 && far == 0.0, "near {near}, far {far}");
    }
}
