//! Reproduction of Iorio (2013), "Perspectives on effectively constraining
//! the location of a massive trans-Plutonian object with the New Horizons
//! spacecraft: a sensitivity analysis" (arXiv:1301.3831; Celest. Mech. Dyn.
//! Astron. 116, 357).
//!
//! # What the paper does
//!
//! Section 2: integrate the Earth, a perturber PX and New Horizons "in a
//! heliocentric coordinate system" for 6 yr from 1 January 2015, with initial
//! conditions from JPL Horizons; repeat without PX; difference the two
//! Earth-New Horizons ranges. The distance at which the peak-to-peak range
//! signal falls to the 10 m tracking accuracy is taken as the closest PX can
//! be if the residuals show nothing.
//!
//! # Headline numbers (all from the paper)
//!
//! | quantity | published | where |
//! |---|---|---|
//! | 0.7 M_earth at 4,500 au | range signal "as large as about 10 m" | Section 2.1, Figs A-E |
//! | Fig. A, f_X = 0, 60, ..., 300 deg | ends at -11.0, -4.45, +5.2, +8.5, +3.75, -6.0 m | Fig. A (read off the plot) |
//! | 0.7 M_earth at 100-175 au | 1.5-7 km | Section 2.1 |
//! | 1 M_J at 10,000 au | 1 km | Section 2.2 |
//! | 5 M_J at 20,000 au | about 1.2 km | Section 2.2 |
//! | 5 M_J at 60,000 au | "of the order of 10 m or so"; Fig. F shows -140 to +105 m | Section 2.2, Fig. F |
//! | Sun-like star giving 10 m | 3e6 au | Section 2.2 |
//!
//! # What reproduces, and what it means
//!
//! The paper's numbers are reproduced by a heliocentric integration in which
//! PX pulls on the Earth and on New Horizons but **the Sun stays at the
//! origin**: the indirect term `-G m_X r_X / r_X^3`, the Sun's own fall
//! toward PX, is left out ([`SunModel::Pinned`]). Then the Earth, bound to a
//! Sun that does not move, stays put on average, while New Horizons falls
//! toward PX at the full `G m_X / d_X^2`, and the range changes by
//! `(1/2)(G m_X / d_X^2) t^2` times the cosine between PX and the spacecraft:
//! up to 11 m in 6 yr for 0.7 M_earth at 4,500 au. With that model the six
//! panels of Fig. A are reproduced to 0.15 m, and the paper's other numbers
//! follow the `m_X / d_X^2` law that only this term has: 1 M_J at 10,000 au
//! gives 1.02 km (published 1 km), 5 M_J at 20,000 au 1.28 km (1.2 km), a
//! solar mass at 3e6 au 12 m (10 m), and 5 M_J at 60,000 au the -140 m of
//! Fig. F rather than the "10 m or so" of the text.
//!
//! With the indirect term restored ([`SunModel::FreeFalling`]) the Sun, the
//! Earth and the spacecraft fall together and only the tide, `G m_X r /
//! d_X^3`, is left. The 0.7 M_earth, 4,500 au signal is then 0.15 m, not
//! 10 m, and for the Fig. A geometry with f_X = 0 the distance at which the
//! signal drops to 10 m is 1,100 au for 0.7 M_earth and 14,700 au for 5 M_J,
//! not 4,500 and 60,000 au. The paper does not write its equations of
//! motion, so "the Sun was held fixed" is our inference from the numbers,
//! not something it states.
//!
//! Not reproduced: the 150 km signals in two panels of Fig. D (omega_X = 0
//! and 180 deg), where both models give metres; "60,000 au" as the 10 m
//! distance of 5 M_J, which the pinned model puts at 226,000 au (ratio 3.8)
//! and the paper's own Fig. F contradicts; and "1.5-7 km" for 0.7 M_earth at
//! 100-175 au, where the pinned model gives 13.7-5.3 km for the Fig. A
//! geometry (the paper does not give the geometry behind this range).
//!
//! # Model
//!
//! The Earth and New Horizons move on heliocentric two-body orbits from
//! Horizons states; the effect of PX is carried as a first-order displacement
//! obeying the variational equation, so nothing is lost to the rounding of a
//! difference of two 5e12 m ranges. PX moves on its Kepler orbit. Fixed-step
//! RK4.

use nalgebra::Vector3;
use p9_core::constants::{AU_M, DEG2RAD, GM_SUN, YEAR_DAYS};
use p9_core::types::{elements_to_cartesian, true_to_mean_anomaly, OrbitalElements, StateVector};

/// Epoch of the integration: 2015-Jan-01 00:00 TDB.
pub const EPOCH_JD_TDB: f64 = 2_457_023.5;

/// Integration step, days.
const STEP_DAYS: f64 = 0.5;

/// Heliocentric state of the Earth (geocentre, 399) at [`EPOCH_JD_TDB`],
/// ecliptic and equinox of J2000, AU and AU/day. JPL Horizons, DE441,
/// retrieved 2026-12-23.
pub fn earth_2015() -> StateVector {
    StateVector::new(
        Vector3::new(
            -1.711_651_654_976_284e-1,
            9.682_993_413_207_979e-1,
            -2.976_339_460_220_266e-5,
        ),
        Vector3::new(
            -1.721_626_633_801_664e-2,
            -3.064_115_830_404_177e-3,
            6.740_859_849_935_493e-7,
        ),
    )
}

/// Heliocentric state of New Horizons (-98) at [`EPOCH_JD_TDB`], ecliptic and
/// equinox of J2000, AU and AU/day. JPL Horizons, trajectory `NH_merged`,
/// retrieved 2026-12-23.
pub fn new_horizons_2015() -> StateVector {
    StateVector::new(
        Vector3::new(
            7.379_844_514_254_117,
            -3.038_877_379_437_685e1,
            1.038_186_489_674_455,
        ),
        Vector3::new(
            3.209_623_924_069_694e-3,
            -7.806_037_811_869_294e-3,
            3.077_608_762_925_152e-4,
        ),
    )
}

/// How the Sun responds to PX in the heliocentric equations of motion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SunModel {
    /// The Sun stays at the origin: bodies feel PX's direct attraction only.
    /// Not a consistent frame, but the one that reproduces the paper.
    Pinned,
    /// The Sun falls toward PX too: direct attraction minus the Sun's own
    /// acceleration, leaving the tide.
    FreeFalling,
}

/// A distant point mass on a heliocentric Kepler orbit.
#[derive(Debug, Clone, Copy)]
pub struct Perturber {
    /// Gravitational parameter, AU^3/day^2.
    pub gm: f64,
    /// Orbit at [`EPOCH_JD_TDB`].
    pub orbit: OrbitalElements,
}

impl Perturber {
    /// PX of `mass_solar` solar masses with the paper's parameterisation:
    /// semi-major axis (AU), eccentricity, inclination, node, argument of
    /// pericentre and true anomaly at epoch (degrees).
    pub fn new(
        mass_solar: f64,
        a_au: f64,
        e: f64,
        inc_deg: f64,
        node_deg: f64,
        peri_deg: f64,
        true_anomaly_deg: f64,
    ) -> Self {
        Self {
            gm: GM_SUN * mass_solar,
            orbit: OrbitalElements {
                a: a_au,
                e,
                i: inc_deg * DEG2RAD,
                omega_big: node_deg * DEG2RAD,
                omega: peri_deg * DEG2RAD,
                mean_anomaly: true_to_mean_anomaly(e, true_anomaly_deg * DEG2RAD),
            },
        }
    }

    /// The geometry of Fig. A and Fig. F: e = 0.07, I = 35 deg, node 60 deg,
    /// pericentre 50 deg, with the true anomaly the panels vary.
    pub fn fig_a(mass_solar: f64, a_au: f64, true_anomaly_deg: f64) -> Self {
        Self::new(mass_solar, a_au, 0.07, 35.0, 60.0, 50.0, true_anomaly_deg)
    }

    /// The same body at another semi-major axis.
    pub fn at_distance(&self, a_au: f64) -> Self {
        Self {
            orbit: OrbitalElements {
                a: a_au,
                ..self.orbit
            },
            ..*self
        }
    }

    /// Heliocentric position `t_days` after the epoch, AU.
    pub fn position(&self, t_days: f64) -> Vector3<f64> {
        let mean_anomaly = self.orbit.mean_anomaly + self.orbit.mean_motion(GM_SUN) * t_days;
        elements_to_cartesian(
            &OrbitalElements {
                mean_anomaly,
                ..self.orbit
            },
            GM_SUN,
        )
        .pos
    }

    /// Acceleration PX gives a body at heliocentric `pos` (AU/day^2).
    pub fn acceleration(&self, pos: &Vector3<f64>, t_days: f64, sun: SunModel) -> Vector3<f64> {
        let r_x = self.position(t_days);
        let d = r_x - pos;
        let direct = self.gm * d / d.norm().powi(3);
        match sun {
            SunModel::Pinned => direct,
            SunModel::FreeFalling => direct - self.gm * r_x / r_x.norm().powi(3),
        }
    }
}

/// A body's reference two-body orbit and its first-order displacement.
#[derive(Debug, Clone, Copy)]
struct Track {
    pos: Vector3<f64>,
    vel: Vector3<f64>,
    dpos: Vector3<f64>,
    dvel: Vector3<f64>,
}

impl Track {
    fn new(state: StateVector) -> Self {
        Self {
            pos: state.pos,
            vel: state.vel,
            dpos: Vector3::zeros(),
            dvel: Vector3::zeros(),
        }
    }

    /// Time derivative: Kepler motion for the reference orbit, and for the
    /// displacement the Sun's gravity gradient plus PX's acceleration.
    fn derivative(&self, px: &Perturber, t: f64, sun: SunModel) -> Track {
        let r = self.pos.norm();
        let r_hat = self.pos / r;
        let k = GM_SUN / r.powi(3);
        Track {
            pos: self.vel,
            vel: -k * self.pos,
            dpos: self.dvel,
            dvel: -k * (self.dpos - 3.0 * r_hat * r_hat.dot(&self.dpos))
                + px.acceleration(&self.pos, t, sun),
        }
    }

    fn advanced(&self, d: &Track, h: f64) -> Track {
        Track {
            pos: self.pos + h * d.pos,
            vel: self.vel + h * d.vel,
            dpos: self.dpos + h * d.dpos,
            dvel: self.dvel + h * d.dvel,
        }
    }

    fn rk4_step(&mut self, px: &Perturber, t: f64, h: f64, sun: SunModel) {
        let k1 = self.derivative(px, t, sun);
        let k2 = self.advanced(&k1, 0.5 * h).derivative(px, t + 0.5 * h, sun);
        let k3 = self.advanced(&k2, 0.5 * h).derivative(px, t + 0.5 * h, sun);
        let k4 = self.advanced(&k3, h).derivative(px, t + h, sun);
        let sum = |f: fn(&Track) -> Vector3<f64>| f(&k1) + 2.0 * f(&k2) + 2.0 * f(&k3) + f(&k4);
        self.pos += h / 6.0 * sum(|k| k.pos);
        self.vel += h / 6.0 * sum(|k| k.vel);
        self.dpos += h / 6.0 * sum(|k| k.dpos);
        self.dvel += h / 6.0 * sum(|k| k.dvel);
    }
}

/// The PX-induced change of the Earth-New Horizons range against time.
#[derive(Debug, Clone)]
pub struct RangeSignal {
    /// Years since [`EPOCH_JD_TDB`].
    pub t_years: Vec<f64>,
    /// Range with PX minus range without, metres.
    pub delta_rho_m: Vec<f64>,
}

impl RangeSignal {
    /// Maximum minus minimum of the signal, metres: the paper's
    /// "peak-to-peak amplitude".
    pub fn peak_to_peak_m(&self) -> f64 {
        let hi = self.delta_rho_m.iter().copied().fold(f64::MIN, f64::max);
        let lo = self.delta_rho_m.iter().copied().fold(f64::MAX, f64::min);
        hi - lo
    }

    /// Signal at the end of the span, metres.
    pub fn last_m(&self) -> f64 {
        *self.delta_rho_m.last().unwrap()
    }
}

/// Integrate the Earth and New Horizons for `years` from the 2015 epoch and
/// return the range signal of `px`, sampled every step.
pub fn range_signal(px: &Perturber, sun: SunModel, years: f64) -> RangeSignal {
    let mut earth = Track::new(earth_2015());
    let mut probe = Track::new(new_horizons_2015());
    let n_steps = (years * YEAR_DAYS / STEP_DAYS).round() as usize;

    let mut signal = RangeSignal {
        t_years: Vec::with_capacity(n_steps + 1),
        delta_rho_m: Vec::with_capacity(n_steps + 1),
    };
    for step in 0..=n_steps {
        let t = step as f64 * STEP_DAYS;
        let line_of_sight = (probe.pos - earth.pos).normalize();
        signal.t_years.push(t / YEAR_DAYS);
        signal
            .delta_rho_m
            .push(line_of_sight.dot(&(probe.dpos - earth.dpos)) * AU_M);
        if step < n_steps {
            earth.rk4_step(px, t, STEP_DAYS, sun);
            probe.rk4_step(px, t, STEP_DAYS, sun);
        }
    }
    signal
}

/// Semi-major axis (AU) at which the peak-to-peak range signal of `px` over
/// `years` equals `threshold_m`, by bisection in log distance between
/// `lo_au` and `hi_au`. The signal falls monotonically with distance once PX
/// is far outside the spacecraft's path.
pub fn distance_for_signal(
    px: &Perturber,
    sun: SunModel,
    years: f64,
    threshold_m: f64,
    (lo_au, hi_au): (f64, f64),
) -> f64 {
    let amplitude = |a: f64| range_signal(&px.at_distance(a), sun, years).peak_to_peak_m();
    let (mut lo, mut hi) = (lo_au.ln(), hi_au.ln());
    assert!(
        amplitude(lo_au) > threshold_m && amplitude(hi_au) < threshold_m,
        "threshold not bracketed"
    );
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if amplitude(mid.exp()) > threshold_m {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (0.5 * (lo + hi)).exp()
}

/// Numbers from arXiv:1301.3831v4, with where each is.
pub mod published {
    /// Abstract and Section 1: New Horizons range accuracy, metres.
    pub const RANGE_ACCURACY_M: f64 = 10.0;
    /// Section 2: length of the integration, years.
    pub const SPAN_YEARS: f64 = 6.0;
    /// Section 2.1: mass of the rock-ice PX, Earth masses.
    pub const ROCK_ICE_MASS_EARTH: f64 = 0.7;
    /// Section 2.1 and Figs A-E: distance at which its signal is about 10 m,
    /// AU.
    pub const ROCK_ICE_DISTANCE_AU: f64 = 4500.0;
    /// Section 2.2: mass of the Tyche-type PX, Jupiter masses.
    pub const TYCHE_MASS_JUPITER: f64 = 5.0;
    /// Section 2.2 and Figs F-J: distance at which the text says its signal
    /// is "of the order of 10 m or so", AU.
    pub const TYCHE_DISTANCE_AU: f64 = 60_000.0;

    /// Fig. A: true anomaly of each panel (degrees) and the signal at the
    /// end of the 6 yr, metres, read off the plotted curves (rendered at
    /// 220 dpi) to about 0.2 m.
    pub const FIG_A_END_M: [(f64, f64); 6] = [
        (0.0, -11.0),
        (60.0, -4.45),
        (120.0, 5.2),
        (180.0, 8.5),
        (240.0, 3.75),
        (300.0, -6.0),
    ];
    /// Fig. D: panels with omega_X = 0 and 180 deg (f_X = 0, I_X = 120 deg,
    /// node 60 deg, e_X = 0.07) swing between about -100 and +150 km.
    pub const FIG_D_OUTLIER_M: f64 = 150_000.0;
    /// Fig. F, first panel (f_X = 0): the signal ends near -140 m, read to
    /// about 5 m.
    pub const FIG_F_END_F0_M: f64 = -140.0;

    /// Section 2.1: 0.7 M_earth at 100-175 au gives 1.5-7 km.
    pub const ROCK_ICE_NEAR_AU: (f64, f64) = (100.0, 175.0);
    pub const ROCK_ICE_NEAR_SIGNAL_M: (f64, f64) = (1500.0, 7000.0);
    /// Section 2.2: 1 M_J at 10,000 au gives 1 km.
    pub const JUPITER_AT_10K_AU_M: f64 = 1000.0;
    /// Section 2.2: 5 M_J at 20,000 au gives about 1.2 km.
    pub const TYCHE_AT_20K_AU_M: f64 = 1200.0;
    /// Section 2.2: distance at which a Sun-like star gives about 10 m, AU.
    pub const SUN_LIKE_DISTANCE_AU: f64 = 3.0e6;
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use p9_core::constants::EARTH_MASS_SOLAR;

    /// Two-body range from a plain RK4 integration with PX's acceleration
    /// added to the equations of motion, minus the same without PX.
    fn brute_force_last_m(px: &Perturber, sun: SunModel, years: f64) -> f64 {
        let run = |with_px: bool| {
            let mut bodies = [earth_2015(), new_horizons_2015()];
            let acc = |s: &StateVector, t: f64| {
                let kepler = -GM_SUN * s.pos / s.pos.norm().powi(3);
                if with_px {
                    kepler + px.acceleration(&s.pos, t, sun)
                } else {
                    kepler
                }
            };
            let n = (years * YEAR_DAYS / STEP_DAYS).round() as usize;
            for step in 0..n {
                let t = step as f64 * STEP_DAYS;
                let h = STEP_DAYS;
                for s in bodies.iter_mut() {
                    let (p0, v0) = (s.pos, s.vel);
                    let a1 = acc(s, t);
                    let s2 = StateVector::new(p0 + 0.5 * h * v0, v0 + 0.5 * h * a1);
                    let a2 = acc(&s2, t + 0.5 * h);
                    let s3 = StateVector::new(p0 + 0.5 * h * s2.vel, v0 + 0.5 * h * a2);
                    let a3 = acc(&s3, t + 0.5 * h);
                    let s4 = StateVector::new(p0 + h * s3.vel, v0 + h * a3);
                    let a4 = acc(&s4, t + h);
                    s.pos = p0 + h / 6.0 * (v0 + 2.0 * s2.vel + 2.0 * s3.vel + s4.vel);
                    s.vel = v0 + h / 6.0 * (a1 + 2.0 * a2 + 2.0 * a3 + a4);
                }
            }
            (bodies[1].pos - bodies[0].pos).norm()
        };
        (run(true) - run(false)) * AU_M
    }

    /// The first-order displacement agrees with differencing two full
    /// integrations when the signal is large enough to survive the
    /// subtraction (a solar-mass PX at 30,000 au: tens of kilometres).
    #[test]
    fn variational_signal_matches_differenced_integrations() {
        let px = Perturber::fig_a(1.0, 30_000.0, 0.0);
        for sun in [SunModel::Pinned, SunModel::FreeFalling] {
            let linear = range_signal(&px, sun, 6.0).last_m();
            let brute = brute_force_last_m(&px, sun, 6.0);
            assert_relative_eq!(linear, brute, max_relative = 2e-3);
        }
    }

    /// The signal is linear in the mass of PX.
    #[test]
    fn signal_is_linear_in_mass() {
        let one = Perturber::fig_a(EARTH_MASS_SOLAR, 4500.0, 0.0);
        let ten = Perturber::fig_a(10.0 * EARTH_MASS_SOLAR, 4500.0, 0.0);
        let s1 = range_signal(&one, SunModel::FreeFalling, 6.0).last_m();
        let s10 = range_signal(&ten, SunModel::FreeFalling, 6.0).last_m();
        assert_relative_eq!(s10 / s1, 10.0, max_relative = 1e-9);
    }

    /// Far from the spacecraft's path the pinned-Sun signal falls as d^-2
    /// and the free-falling one as d^-3.
    #[test]
    fn distance_scalings() {
        let near = Perturber::fig_a(EARTH_MASS_SOLAR, 5_000.0, 0.0);
        let far = near.at_distance(10_000.0);
        let ratio = |sun| {
            range_signal(&near, sun, 6.0).peak_to_peak_m()
                / range_signal(&far, sun, 6.0).peak_to_peak_m()
        };
        assert_relative_eq!(ratio(SunModel::Pinned), 4.0, max_relative = 0.02);
        assert_relative_eq!(ratio(SunModel::FreeFalling), 8.0, max_relative = 0.02);
    }
}
