//! The survey simulation of Section 4: which occultations are observed,
//! how well, and what they say about a distant tide.
//!
//! For each of a sample of orbits the body's track is followed day by day.
//! Eq. (6) gives the daily occultation rate from the arc swept, the array
//! length and the density of Gaia stars. An event is kept if the Sun is
//! more than 18° below the horizon of a site at latitude 35° N, the target
//! is at airmass below 2.3 and further than 30° from a Moon more than half
//! lit, and the night is clear (70%). Its star magnitude is drawn from the
//! density law, its errors follow from [`crate::noise`] with the sky
//! brightened by the Moon and by airmass, and it is detected if
//! σ_γ < d_T / 4 on one chord. The occulters themselves are drawn from the
//! size distribution down to the LSST limit and assigned to the orbits.
//!
//! Every detected event gives two measurements, along and across the
//! track, of the body's position relative to the observer. Their
//! derivatives with respect to the body's seven parameters and the fifteen
//! shared ones ([`crate::fisher`]) come from [`crate::dynamics`].
//!
//! Inputs the paper used that are not available here, and what stands in:
//!
//! * a random subset of Minor Planet Center orbits → synthetic orbits with
//!   main-belt and Trojan element distributions ([`sample_orbit`]);
//! * the colour dimension of the paper's pixelised Gaia DR3 map → a map in
//!   position and magnitude only ([`Stars::GaiaDr3`], 5° cells), with the
//!   mean law of Section 3.3 as the alternative;
//! * the minor planets, asteroid rings and J2 among the paper's ~400 shared
//!   parameters, and the Fisher matrix of historical planetary ranging →
//!   the giant planets on fixed orbits, with the Earth's state, the solar
//!   GM, radiation pressure and two Kuiper-belt rings free;
//! * Murray (2023) albedos now use the public catalogue: conditional
//!   log-albedo mixtures in coarse (a, e, sin i) cells, with intrinsic
//!   scatter. Synthetic osculating elements proxy its proper elements;
//!   the original MPC/albedo pairing is still unavailable;
//! * stellar angular diameters (Section 4.2.4), which the paper finds
//!   unimportant → left out.

use crate::albedo::Albedo;
use crate::array::fresnel_scale_m;
use crate::dynamics::{
    earth_state, Rails, Trajectory, COL_GM_SUN, COL_RINGS, COL_TIDES, GRID_DAYS, N_COLS, N_RINGS,
    N_STATE, N_TIDES,
};
use crate::fisher::{
    BodyFisher, SharedFisher, SharedMatrix, N_LOCAL, N_ROW, SH_EARTH, SH_GM_SUN, SH_RADIATION,
    SH_RINGS, SH_TIDES,
};
use crate::noise::{
    airmass_sky_factor, apparent_magnitude, diameter_km, moon_sky_factor, sigma_gaia_along_m,
    sigma_gaia_cross_m, sigma_photon_m, sky_rate_hz, star_rate_hz, ALBEDO_DEFAULT, ALBEDO_TROJAN,
    DETECTION_RATIO, SHAPE_NOISE_MULTI_CHORD, SHAPE_NOISE_ONE_CHORD,
};
use crate::population::Population;
use crate::stars::Stars;
use nalgebra::Vector3;
use p9_core::constants::{AU_KM, AU_M, DAY_S, GM_SUN, TWO_PI, YEAR_DAYS};
use p9_core::types::{cartesian_to_elements, elements_to_cartesian, OrbitalElements, StateVector};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rand_distr::{Distribution, Poisson, StandardNormal};
use rayon::prelude::*;

/// Section 4.1: site latitude (degrees north). The longitude is arbitrary.
pub const LATITUDE_DEG: f64 = 35.0;
pub const LONGITUDE_DEG: f64 = -110.0;
/// Section 4.1: the Sun must be this far below the horizon (degrees).
pub const TWILIGHT_DEG: f64 = -18.0;
/// Table 1: maximum airmass.
pub const AIRMASS_MAX: f64 = 2.3;
/// Section 4.1: avoid a more-than-half-lit Moon within this angle.
pub const MOON_AVOIDANCE_DEG: f64 = 30.0;
/// Section 4.1: "we discard a random ≈ 30% of the nights".
pub const CLEAR_FRACTION: f64 = 0.7;
/// Table 1: minimum solar elongation of the parametric model (used here
/// only to measure the arc it refers to).
pub const ELONGATION_MIN_DEG: f64 = 50.0;
/// Time slots per day in which observability is checked.
const SLOTS_PER_DAY: usize = 48;
/// Faintest star drawn; fainter ones are never detected with these
/// telescopes except at very low shadow speeds.
const M_CAP: f64 = 20.5;
/// Obliquity of the ecliptic (degrees).
const OBLIQUITY_DEG: f64 = 23.439_291;

/// The telescope array.
#[derive(Debug, Clone, Copy)]
pub struct Array {
    /// Number of telescopes N.
    pub telescopes: f64,
    /// Telescope diameter d (m).
    pub telescope_m: f64,
    /// Spacing D (km).
    pub spacing_km: f64,
}

impl Array {
    /// Abstract and Fig. 7: 200 telescopes of 40 cm, 5 km apart.
    pub const HEADLINE: Self = Self {
        telescopes: 200.0,
        telescope_m: 0.4,
        spacing_km: 5.0,
    };
    /// Fig. 6, top left: the main-belt-only survey, 2 km apart.
    pub const MAIN_BELT_ONLY: Self = Self {
        spacing_km: 2.0,
        ..Self::HEADLINE
    };
}

/// One simulated survey.
#[derive(Debug, Clone, Copy)]
pub struct Survey {
    pub array: Array,
    /// Duration (yr).
    pub years: f64,
    /// Start (days after J2000).
    pub start_days: f64,
    /// Orbits sampled per population ("O(10³)" in Section 4.1).
    pub orbits: usize,
    /// Fraction of each population that is simulated; the Fisher matrix is
    /// scaled up by its inverse.
    pub body_fraction: f64,
    /// Stellar density model.
    pub stars: Stars,
    /// An event is detected if d_T exceeds this many σ_γ: 4 in
    /// Section 3.2 (Appendix B says "σ_γ ≳ d_T / 2 will not be reliably
    /// detected").
    pub detection_ratio: f64,
    /// Main-belt albedo model (Section 4.1); fixed 0.10 is a legacy control.
    pub main_belt_albedo: Albedo,
    pub seed: u64,
    /// Worker threads.
    pub threads: usize,
}

impl Survey {
    /// The paper-scale run: every occulter LSST will know, 1000 orbits per
    /// population, ten years from 2026.
    pub fn full(array: Array) -> Self {
        Self {
            array,
            years: 10.0,
            start_days: 26.0 * YEAR_DAYS,
            orbits: 1000,
            body_fraction: 1.0,
            stars: Stars::GaiaDr3,
            detection_ratio: DETECTION_RATIO,
            main_belt_albedo: Albedo::Murray2023,
            seed: 2410_16348,
            threads: 6,
        }
    }

    /// A subsample for quick runs: 1 body in 40 on 240 orbits.
    pub fn reduced(array: Array) -> Self {
        Self {
            orbits: 240,
            body_fraction: 1.0 / 40.0,
            threads: 4,
            ..Self::full(array)
        }
    }

    fn days(&self) -> usize {
        (self.years * YEAR_DAYS).floor() as usize
    }
}

/// What one population contributes.
#[derive(Debug, Clone, Copy)]
pub struct Outcome {
    /// Fisher matrix over the shared parameters, own parameters of every
    /// body marginalised.
    pub fisher: SharedFisher,
    /// Bodies in the population (LSST-detectable).
    pub bodies: f64,
    /// Bodies with at least one detected occultation.
    pub bodies_seen: f64,
    /// Bodies with at least four, which is where information starts.
    pub bodies_tracked: f64,
    /// Events intersecting a station before the photon-detection cut,
    /// counted once per occultation (including weather thinning).
    pub candidate_events: f64,
    /// Detected telescope-chords; one multi-station event can contribute several.
    pub chord_observations: f64,
    /// Detected occultations.
    pub events: f64,
    /// Detected occultations per hour of a clear night: the 10th, 50th and
    /// 90th percentiles over the nights of the survey.
    pub hourly_rate: [f64; 3],
    /// Mean apparent arc per body and year (degrees): all of it; the part
    /// at solar elongation above 50°, which Section 3.3 puts at
    /// 2 asin(1 AU / a_T); and the part actually observable (dark, below
    /// the airmass limit, clear of the Moon, clear weather). The ratio of
    /// the last two is the duty cycle that Section 2 takes as 0.21.
    pub arc_deg_per_year: [f64; 3],
}

fn ecliptic_to_equatorial(v: &Vector3<f64>) -> Vector3<f64> {
    let (s, c) = OBLIQUITY_DEG.to_radians().sin_cos();
    Vector3::new(v.x, c * v.y - s * v.z, s * v.y + c * v.z)
}

/// Geocentric direction of the Moon (ecliptic unit vector), from the
/// low-precision series of the Astronomical Almanac (about 0.3°).
pub fn moon_direction(t_days: f64) -> Vector3<f64> {
    let t = t_days / 36_525.0;
    let s = |a: f64, b: f64| (a + b * t).to_radians().sin();
    let lon = 218.32 + 481_267.881 * t + 6.29 * s(135.0, 477_198.87) - 1.27 * s(259.3, -413_335.36)
        + 0.66 * s(235.7, 890_534.22)
        + 0.21 * s(269.9, 954_397.74)
        - 0.19 * s(357.5, 35_999.05)
        - 0.11 * s(186.5, 966_404.03);
    let lat = 5.13 * s(93.3, 483_202.02) + 0.28 * s(228.2, 960_400.89)
        - 0.28 * s(318.3, 6_003.15)
        - 0.17 * s(217.6, -407_332.21);
    let (lon, lat) = (lon.to_radians(), lat.to_radians());
    Vector3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin())
}

/// Zenith of the site as an equatorial unit vector at `t_days` after J2000.
fn zenith(t_days: f64) -> Vector3<f64> {
    let gmst = 280.460_618_37 + 360.985_647_366_29 * t_days;
    let lst = (gmst + LONGITUDE_DEG).to_radians();
    let lat = LATITUDE_DEG.to_radians();
    Vector3::new(lat.cos() * lst.cos(), lat.cos() * lst.sin(), lat.sin())
}

/// One dark time slot.
struct Slot {
    zenith: Vector3<f64>,
    moon: Vector3<f64>,
    /// Sky brightness from the Moon, in units of the dark sky.
    moon_sky: f64,
    /// The Moon is more than half lit.
    moon_bright: bool,
}

/// Everything that does not depend on the occulter.
struct Calendar {
    rails: Rails,
    earth: Trajectory,
    /// Dark slots of each day.
    nights: Vec<Vec<Slot>>,
}

impl Calendar {
    fn new(survey: &Survey) -> Self {
        let days = survey.days();
        let duration = days as f64 + 2.0 * GRID_DAYS;
        let rails = Rails::new(survey.start_days, duration);
        let earth = Trajectory::integrate(&earth_state(survey.start_days), &rails, duration);
        let sin_twilight = TWILIGHT_DEG.to_radians().sin();
        let nights = (0..days)
            .map(|day| {
                (0..SLOTS_PER_DAY)
                    .filter_map(|slot| {
                        let t = survey.start_days
                            + day as f64
                            + (slot as f64 + 0.5) / SLOTS_PER_DAY as f64;
                        let up = zenith(t);
                        let sun_ecliptic = -earth.state(t).pos.normalize();
                        let sun = ecliptic_to_equatorial(&sun_ecliptic);
                        if sun.dot(&up) > sin_twilight {
                            return None;
                        }
                        let moon_ecliptic = moon_direction(t);
                        let moon = ecliptic_to_equatorial(&moon_ecliptic);
                        let phase = 0.5 * (1.0 - moon_ecliptic.dot(&sun_ecliptic));
                        Some(Slot {
                            zenith: up,
                            moon,
                            moon_sky: if moon.dot(&up) > 0.0 {
                                moon_sky_factor(phase)
                            } else {
                                1.0
                            },
                            moon_bright: phase > 0.5,
                        })
                    })
                    .collect()
            })
            .collect();
        Self {
            rails,
            earth,
            nights,
        }
    }
}

/// A synthetic orbit of `population` at `t_days` after J2000 (ecliptic).
///
/// Main belt: a in 2.1-2.5, 2.5-2.82 and 2.82-3.3 AU with weights 0.30,
/// 0.37 and 0.33; Rayleigh eccentricities (σ = 0.11, e < 0.35) and
/// inclinations (σ = 7°, i < 30°). Trojans: a = 5.2 ± 0.05 AU, mean
/// longitude 60° ahead of (60%) or behind Jupiter with a 10° spread,
/// Rayleigh e (σ = 0.055, e < 0.2) and i (σ = 11°, i < 40°).
/// Trans-Neptunian objects: a in 39-47 AU, Rayleigh e (σ = 0.08, e < 0.25)
/// and i (σ = 10°, i < 40°).
pub fn sample_orbit(
    population: Population,
    jupiter_longitude: f64,
    rng: &mut impl Rng,
) -> StateVector {
    let mut rayleigh = |sigma: f64, max: f64| loop {
        let u: f64 = rng.gen_range(1.0e-12..1.0);
        let x = sigma * (-2.0 * u.ln()).sqrt();
        if x < max {
            break x;
        }
    };
    let (e, i) = match population {
        Population::MainBelt => (rayleigh(0.11, 0.35), rayleigh(7.0, 30.0)),
        Population::Trojan => (rayleigh(0.055, 0.2), rayleigh(11.0, 40.0)),
        Population::Tno => (rayleigh(0.08, 0.25), rayleigh(10.0, 40.0)),
    };
    let a = match population {
        Population::MainBelt => {
            let zone: f64 = rng.gen();
            if zone < 0.30 {
                rng.gen_range(2.1..2.5)
            } else if zone < 0.67 {
                rng.gen_range(2.5..2.82)
            } else {
                rng.gen_range(2.82..3.3)
            }
        }
        Population::Trojan => {
            let z: f64 = StandardNormal.sample(rng);
            5.2 + 0.05 * z
        }
        Population::Tno => rng.gen_range(39.0..47.0),
    };
    let omega_big = rng.gen_range(0.0..TWO_PI);
    let omega = rng.gen_range(0.0..TWO_PI);
    let mean_anomaly = match population {
        Population::Trojan => {
            let side = if rng.gen::<f64>() < 0.6 { 1.0 } else { -1.0 };
            let z: f64 = StandardNormal.sample(rng);
            let longitude =
                jupiter_longitude + side * 60.0_f64.to_radians() + 10.0_f64.to_radians() * z;
            (longitude - omega_big - omega).rem_euclid(TWO_PI)
        }
        _ => rng.gen_range(0.0..TWO_PI),
    };
    elements_to_cartesian(
        &OrbitalElements {
            a,
            e,
            i: i.to_radians(),
            omega_big,
            omega,
            mean_anomaly,
        },
        GM_SUN,
    )
}

/// One day of one orbit.
struct Day {
    /// Distance from the observer and from the Sun (AU).
    distance_au: f64,
    heliocentric_au: f64,
    /// Shadow speed (m/s).
    v_perp_m_s: f64,
    /// Derivative rows of the along- and cross-track positions (m per unit
    /// parameter). The radiation slot holds the body's response to the
    /// Sun's GM, to be divided by its diameter.
    along: [f64; N_ROW],
    cross: [f64; N_ROW],
    /// Sky brightness (dark-zenith units) in each usable slot.
    slots: Vec<f32>,
    /// Cell of the star map the body is in.
    cell: usize,
}

/// An orbit prepared for event drawing.
struct Track {
    days: Vec<Day>,
    /// Cumulative of star density × arc × usable fraction / distance, the
    /// part of Eq. (6) that does not depend on the body's size (stars per
    /// km of array).
    cumulative: Vec<f64>,
    /// Arc over the survey (rad): total, at elongation above 50°, usable.
    arcs: [f64; 3],
}

impl Track {
    fn new(initial: &StateVector, calendar: &Calendar, survey: &Survey) -> Self {
        let n_days = survey.days();
        let body = Trajectory::integrate(initial, &calendar.rails, n_days as f64 + 2.0 * GRID_DAYS);
        let sin_alt_min = 1.0 / AIRMASS_MAX;
        let cos_moon = MOON_AVOIDANCE_DEG.to_radians().cos();
        let mut days = Vec::with_capacity(n_days);
        let mut cumulative = Vec::with_capacity(n_days);
        let mut total = 0.0;
        let mut arcs = [0.0; 3];
        let cos_elongation = ELONGATION_MIN_DEG.to_radians().cos();
        for day in 0..n_days {
            let t = survey.start_days + day as f64 + 0.5;
            let (target, observer) = (body.state(t), calendar.earth.state(t));
            let offset = target.pos - observer.pos;
            let distance_au = offset.norm();
            let line = offset / distance_au;
            let relative = target.vel - observer.vel;
            let transverse = relative - relative.dot(&line) * line;
            let speed = transverse.norm();
            let u_along = transverse / speed;
            let u_cross = line.cross(&u_along);
            let line_equatorial = ecliptic_to_equatorial(&line);
            let slots: Vec<f32> = calendar.nights[day]
                .iter()
                .filter_map(|slot| {
                    let sin_alt = line_equatorial.dot(&slot.zenith);
                    if sin_alt < sin_alt_min
                        || (slot.moon_bright && line_equatorial.dot(&slot.moon) > cos_moon)
                    {
                        return None;
                    }
                    let airmass = 1.0 / sin_alt;
                    Some((slot.moon_sky * airmass_sky_factor(airmass)) as f32)
                })
                .collect();
            let usable = slots.len() as f64 / SLOTS_PER_DAY as f64;
            let arc = speed / distance_au;
            arcs[0] += arc;
            if -line.dot(&observer.pos.normalize()) < cos_elongation {
                arcs[1] += arc;
            }
            arcs[2] += CLEAR_FRACTION * arc * usable;
            let (d_body, d_earth) = (body.partials_at(t), calendar.earth.partials_at(t));
            let row = |u: &Vector3<f64>| {
                let mut out = [0.0; N_ROW];
                let on_body = |c: usize| AU_M * u.dot(&d_body[c]);
                let on_earth = |c: usize| AU_M * u.dot(&d_earth[c]);
                for (c, local) in out.iter_mut().enumerate().take(N_LOCAL) {
                    *local = on_body(c);
                }
                for c in 0..N_STATE {
                    out[N_LOCAL + SH_EARTH + c] = -on_earth(c);
                }
                out[N_LOCAL + SH_GM_SUN] = on_body(COL_GM_SUN) - on_earth(COL_GM_SUN);
                out[N_LOCAL + SH_RADIATION] = on_body(COL_GM_SUN);
                for k in 0..N_RINGS {
                    out[N_LOCAL + SH_RINGS + k] = on_body(COL_RINGS + k) - on_earth(COL_RINGS + k);
                }
                for k in 0..N_TIDES {
                    out[N_LOCAL + SH_TIDES + k] = on_body(COL_TIDES + k) - on_earth(COL_TIDES + k);
                }
                out
            };
            // Eq. (6) without N D: star density times the arc swept in the
            // day over the distance, times the fraction of the day that is
            // usable.
            let cell = Stars::cell(&line);
            let stars_per_rad2 =
                survey.stars.density_deg2(cell, M_CAP) * (180.0 / std::f64::consts::PI).powi(2);
            total += stars_per_rad2 * arc / (distance_au * AU_KM) * usable;
            cumulative.push(total);
            days.push(Day {
                distance_au,
                heliocentric_au: target.pos.norm(),
                v_perp_m_s: speed * AU_M / DAY_S,
                along: row(&u_along),
                cross: row(&u_cross),
                slots,
                cell,
            });
        }
        debug_assert_eq!(N_COLS, COL_TIDES + N_TIDES);
        Self {
            days,
            cumulative,
            arcs,
        }
    }
}

/// Tally of one orbit's bodies.
struct Tally {
    candidates: f64,
    chords: f64,
    fisher: SharedMatrix,
    seen: f64,
    tracked: f64,
    /// Detected events on each day of the survey.
    events: Vec<f64>,
    /// The orbit's arcs (see [`Track`]).
    arcs: [f64; 3],
}

impl Tally {
    fn new(days: usize) -> Self {
        Self {
            fisher: SharedMatrix::zeros(),
            candidates: 0.0,
            chords: 0.0,
            seen: 0.0,
            tracked: 0.0,
            events: vec![0.0; days],
            arcs: [0.0; 3],
        }
    }
}

/// The cumulative size distribution on a grid of absolute magnitude, for
/// drawing occulters.
struct SizeTable {
    h: Vec<f64>,
    /// Fraction of the usable population brighter than each `h`.
    fraction: Vec<f64>,
}

impl SizeTable {
    fn new(population: Population) -> Self {
        let n = 3000;
        // Bodies brighter than the first grid point (a few, far above any
        // size that matters) are drawn at it.
        let (bright, faint) = (population.h_bright(), population.h_limit());
        let h: Vec<f64> = (0..=n)
            .map(|k| bright + (faint - bright) * k as f64 / n as f64)
            .collect();
        let usable = population.usable();
        let fraction = h
            .iter()
            .map(|h| population.cumulative(*h) / usable)
            .collect();
        Self { h, fraction }
    }

    fn draw(&self, rng: &mut impl Rng) -> f64 {
        let u: f64 = rng.gen();
        let i = self.fraction.partition_point(|f| *f < u);
        if i == 0 {
            return self.h[0];
        }
        let i = i.min(self.h.len() - 1);
        let (f0, f1) = (self.fraction[i - 1], self.fraction[i]);
        let w = if f1 > f0 { (u - f0) / (f1 - f0) } else { 0.0 };
        self.h[i - 1] + w * (self.h[i] - self.h[i - 1])
    }
}

impl Survey {
    /// Simulate one population and return its Fisher matrix and counts.
    pub fn run(&self, population: Population) -> Outcome {
        let calendar = Calendar::new(self);
        let sizes = SizeTable::new(population);
        let jupiter = calendar.rails.planet_state(0, self.start_days).pos;
        let jupiter_longitude = jupiter.y.atan2(jupiter.x);
        let bodies = population.usable();
        let per_orbit = (bodies * self.body_fraction / self.orbits as f64)
            .round()
            .max(1.0) as usize;
        let weight = bodies / (self.orbits * per_orbit) as f64;
        let albedo = match population {
            Population::MainBelt => self.main_belt_albedo,
            Population::Trojan => Albedo::Fixed(ALBEDO_TROJAN),
            Population::Tno => Albedo::Fixed(ALBEDO_DEFAULT),
        };
        let tag = match population {
            Population::MainBelt => 1,
            Population::Trojan => 2,
            Population::Tno => 3,
        };
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(self.threads)
            .build()
            .expect("thread pool");
        let tallies: Vec<Tally> = pool.install(|| {
            (0..self.orbits)
                .into_par_iter()
                .map(|index| {
                    let mut rng = StdRng::seed_from_u64(
                        self.seed
                            ^ (tag << 40)
                            ^ (index as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15),
                    );
                    let initial = sample_orbit(population, jupiter_longitude, &mut rng);
                    let track = Track::new(&initial, &calendar, self);
                    let elements = cartesian_to_elements(&initial, GM_SUN);
                    self.orbit_tally(&track, &sizes, (albedo, &elements), per_orbit, &mut rng)
                })
                .collect()
        });
        let mut total = Tally::new(self.days());
        for t in &tallies {
            total.fisher += t.fisher;
            total.candidates += t.candidates;
            total.chords += t.chords;
            total.seen += t.seen;
            total.tracked += t.tracked;
            for (sum, arc) in total.arcs.iter_mut().zip(&t.arcs) {
                *sum += arc;
            }
            for (sum, events) in total.events.iter_mut().zip(&t.events) {
                *sum += events;
            }
        }
        // Events per hour of a clear night: the weather loss was applied
        // as a mean thinning, so a clear night sees 1 / 0.7 of its share.
        let mut hourly: Vec<f64> = total
            .events
            .iter()
            .zip(&calendar.nights)
            .filter(|(_, night)| !night.is_empty())
            .map(|(events, night)| {
                let hours = night.len() as f64 * 24.0 / SLOTS_PER_DAY as f64;
                weight * events / (CLEAR_FRACTION * hours)
            })
            .collect();
        hourly.sort_by(f64::total_cmp);
        let quantile = |q: f64| hourly[((hourly.len() - 1) as f64 * q) as usize];
        Outcome {
            fisher: SharedFisher(weight * total.fisher),
            bodies,
            bodies_seen: weight * total.seen,
            bodies_tracked: weight * total.tracked,
            events: weight * total.events.iter().sum::<f64>(),
            candidate_events: weight * total.candidates,
            chord_observations: weight * total.chords,
            hourly_rate: [quantile(0.1), quantile(0.5), quantile(0.9)],
            arc_deg_per_year: total
                .arcs
                .map(|arc| arc.to_degrees() / (self.orbits as f64 * self.years)),
        }
    }

    fn orbit_tally(
        &self,
        track: &Track,
        sizes: &SizeTable,
        albedo_input: (Albedo, &OrbitalElements),
        bodies: usize,
        rng: &mut StdRng,
    ) -> Tally {
        let (albedo, elements) = albedo_input;
        let array = self.array;
        let mut tally = Tally::new(track.days.len());
        tally.arcs = track.arcs;
        let swept = *track.cumulative.last().expect("at least one day");
        let sky_dark = sky_rate_hz(array.telescope_m, 1.0);
        for _ in 0..bodies {
            let h = sizes.draw(rng);
            // Preserve the historical RNG stream for the fixed-albedo control.
            let p = match albedo {
                Albedo::Fixed(value) => value,
                Albedo::Murray2023 => {
                    albedo.quantile(elements.a, elements.e, elements.i.sin(), rng.gen())
                }
            };
            let d_km = diameter_km(h, p);
            let d_m = 1.0e3 * d_km;
            let width_km = array.telescopes * d_km.min(array.spacing_km);
            let mean = CLEAR_FRACTION * width_km * swept;
            if mean <= 0.0 {
                continue;
            }
            let candidates = Poisson::new(mean).expect("positive mean").sample(rng) as usize;
            tally.candidates += candidates as f64;
            let mut fisher = BodyFisher::default();
            let mut detected = 0;
            for _ in 0..candidates {
                let pick = rng.gen::<f64>() * swept;
                let day_index = track
                    .cumulative
                    .partition_point(|c| *c < pick)
                    .min(track.days.len() - 1);
                let day = &track.days[day_index];
                if day.slots.is_empty() {
                    continue;
                }
                let sky = day.slots[rng.gen_range(0..day.slots.len())];
                let m_g = self.stars.draw_magnitude(day.cell, M_CAP, rng.gen::<f64>());
                let star = star_rate_hz(m_g, array.telescope_m);
                let own = star_rate_hz(
                    apparent_magnitude(h, day.heliocentric_au, day.distance_au),
                    array.telescope_m,
                );
                let photon = sigma_photon_m(
                    d_m,
                    fresnel_scale_m(day.distance_au),
                    day.v_perp_m_s,
                    star,
                    sky_dark * sky as f64 + own,
                );
                if photon * self.detection_ratio > d_m {
                    continue;
                }
                detected += 1;
                tally.events[day_index] += 1.0;
                // Section 4.2.2: chords across a body wider than the
                // spacing; the photon noise averages down, the shape noise
                // drops to its multi-chord value.
                let chords = if d_km > array.spacing_km {
                    let x = d_km / array.spacing_km;
                    x.floor() + f64::from(rng.gen::<f64>() < x.fract())
                } else {
                    1.0
                };
                tally.chords += chords;
                let shape = d_m
                    * if chords > 1.5 {
                        SHAPE_NOISE_MULTI_CHORD
                    } else {
                        SHAPE_NOISE_ONE_CHORD
                    };
                let gaia_along = sigma_gaia_along_m(m_g, day.distance_au);
                let gaia_cross = sigma_gaia_cross_m(m_g, day.distance_au);
                let sigma_along =
                    (photon * photon / chords + shape * shape + gaia_along * gaia_along).sqrt();
                // Section 4.2.1: across the track the centre is known to
                // min(d_T, D) / sqrt(12).
                let across = 1.0e3 * d_km.min(array.spacing_km) / 12.0_f64.sqrt();
                let sigma_cross = (across * across + gaia_cross * gaia_cross).sqrt();
                let mut along = day.along;
                let mut cross = day.cross;
                along[N_LOCAL + SH_RADIATION] /= d_km;
                cross[N_LOCAL + SH_RADIATION] /= d_km;
                fisher.add(&along, sigma_along);
                fisher.add(&cross, sigma_cross);
            }
            if detected > 0 {
                tally.seen += 1.0;
            }
            // Seven parameters per body: fewer than four events (eight
            // measurements) leave nothing after marginalisation.
            if detected >= 4 {
                tally.tracked += 1.0;
                tally.fisher += fisher.marginalised();
            }
        }
        tally
    }
}
