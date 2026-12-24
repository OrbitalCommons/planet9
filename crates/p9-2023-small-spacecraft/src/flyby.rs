//! The flyby geometries of Figs. 3-4 and the deflection a perturbing
//! acceleration produces on the Sun-bound nominal trajectory.
//!
//! # Choices the paper leaves open
//!
//! * **Side of passage.** Planet Nine moves counter-clockwise. In case A
//!   it sits above the horizontal track (y = −5 AU + ρ) and so recedes from
//!   it; in case B the spacecraft is aimed to pass on the side Planet Nine
//!   is moving towards. These are the choices under which the paper's
//!   explanation of Figs. 5-6 holds ("the distance ... is larger at the
//!   flyby" in A, "smaller" in B).
//! * **Angular displacement.** Eq. (14) defines it as Δv_y / v_x. Here
//!   [`Deflection::transverse`] is the change, over the measurement window,
//!   of the velocity deviation perpendicular to the nominal velocity,
//!   divided by the nominal speed; [`Deflection::total`] uses the full
//!   vector change, which also counts speeding up or slowing down.
//! * **Window.** As in Section 3, measurement starts 150 AU before the
//!   point of closest approach of the straight-line track and lasts twice
//!   the time needed to cover that distance.
//!
//! # Method
//!
//! The nominal trajectory obeys r̈ = −μ_S r/r³ (Eq. 20). The deviation δ of
//! the perturbed trajectory is integrated alongside it,
//! δ̈ = T(r) δ + a_pert(t, r + δ, v + δ̇), with T the solar tidal tensor
//! (Encke's method, linearised: |δ|/r stays below 1e-3). Fixed-step RK4.

use crate::orders::{au_per_year, GM_P9};
use crate::reference::{A_P9_AU, START_AU, WINDOW_AU};
use nalgebra::{Matrix2, Vector2};
use p9_core::constants::GM_SUN;

/// A perturbing acceleration (AU/day²) as a function of time since release
/// (days), position (AU) and velocity (AU/day), heliocentric and planar.
pub type Perturbation<'a> = &'a dyn Fn(f64, &Vector2<f64>, &Vector2<f64>) -> Vector2<f64>;

/// The two initial configurations of Section 3.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Case {
    /// Fig. 3: launched along x̄; Planet Nine's initial phase set by ρ.
    A,
    /// Fig. 4: Planet Nine initially on the x̄ axis; launch direction set
    /// by ρ.
    B,
}

/// One flyby: initial state, Planet Nine's initial phase and the window.
#[derive(Debug, Clone, Copy)]
pub struct Flyby {
    pub case: Case,
    /// Impact parameter of the straight-line track (AU).
    pub impact_au: f64,
    /// Launch speed (AU/day).
    pub speed: f64,
    pub r0: Vector2<f64>,
    pub v0: Vector2<f64>,
    /// Planet Nine's orbital phase at release (rad).
    pub p9_phase: f64,
    /// Start and end of the measurement (days since release).
    pub t_start: f64,
    pub t_end: f64,
}

impl Flyby {
    pub fn new(case: Case, impact_au: f64, speed_au_yr: f64) -> Self {
        let speed = au_per_year(speed_au_yr);
        let r0 = Vector2::new(START_AU.0, START_AU.1);
        let (v0, p9_phase, to_closest) = match case {
            Case::A => {
                let phase = ((r0.y + impact_au) / A_P9_AU).asin();
                (
                    Vector2::new(speed, 0.0),
                    phase,
                    A_P9_AU * phase.cos() - r0.x,
                )
            }
            Case::B => {
                let to_p9 = Vector2::new(A_P9_AU, 0.0) - r0;
                let dist = to_p9.norm();
                let aim = to_p9.y.atan2(to_p9.x) + (impact_au / dist).asin();
                (
                    speed * Vector2::new(aim.cos(), aim.sin()),
                    0.0,
                    (dist * dist - impact_au * impact_au).sqrt(),
                )
            }
        };
        let t_start = (to_closest - WINDOW_AU) / speed;
        Self {
            case,
            impact_au,
            speed,
            r0,
            v0,
            p9_phase,
            t_start,
            t_end: t_start + 2.0 * WINDOW_AU / speed,
        }
    }

    /// Mean motion of the Sun-Planet Nine pair (rad/day).
    pub fn p9_mean_motion() -> f64 {
        ((GM_SUN + GM_P9) / A_P9_AU.powi(3)).sqrt()
    }

    /// Deflection by `perturbation` over the measurement window.
    pub fn deflection(&self, perturbation: Perturbation) -> Deflection {
        self.deflection_between(perturbation, self.t_start, self.t_end)
    }

    /// Deflection accumulated between `t_from` and `t_to` (days since
    /// release).
    pub fn deflection_between(
        &self,
        perturbation: Perturbation,
        t_from: f64,
        t_to: f64,
    ) -> Deflection {
        let step = 0.1;
        let mut state = State {
            r: self.r0,
            v: self.v0,
            dr: Vector2::zeros(),
            dv: Vector2::zeros(),
        };
        let mut t = 0.0;
        let mut advance = |state: &mut State, until: f64| {
            let n = ((until - t) / step).ceil().max(1.0) as usize;
            let h = (until - t) / n as f64;
            for _ in 0..n {
                *state = rk4(state, t, h, perturbation);
                t += h;
            }
        };
        if t_from > 0.0 {
            advance(&mut state, t_from);
        }
        let dv_from = state.dv;
        advance(&mut state, t_to);
        let change = state.dv - dv_from;
        let speed = state.v.norm();
        let normal = Vector2::new(-state.v.y, state.v.x) / speed;
        Deflection {
            transverse: change.dot(&normal).abs() / speed,
            total: change.norm() / speed,
        }
    }
}

/// Change of the velocity deviation over a window, over the nominal speed
/// (rad).
#[derive(Debug, Clone, Copy)]
pub struct Deflection {
    /// Component perpendicular to the nominal velocity: a change of
    /// direction.
    pub transverse: f64,
    /// Magnitude of the whole change.
    pub total: f64,
}

#[derive(Debug, Clone, Copy)]
struct State {
    r: Vector2<f64>,
    v: Vector2<f64>,
    dr: Vector2<f64>,
    dv: Vector2<f64>,
}

/// Solar tidal tensor μ_S (3 r rᵀ − r² I) / r⁵.
fn solar_tide(r: &Vector2<f64>) -> Matrix2<f64> {
    let r2 = r.norm_squared();
    (3.0 * r * r.transpose() - r2 * Matrix2::identity()) * (GM_SUN / (r2 * r2 * r2.sqrt()))
}

fn derivative(s: &State, t: f64, perturbation: Perturbation) -> State {
    let r3 = s.r.norm().powi(3);
    State {
        r: s.v,
        v: -GM_SUN * s.r / r3,
        dr: s.dv,
        dv: solar_tide(&s.r) * s.dr + perturbation(t, &(s.r + s.dr), &(s.v + s.dv)),
    }
}

fn shifted(s: &State, k: &State, h: f64) -> State {
    State {
        r: s.r + h * k.r,
        v: s.v + h * k.v,
        dr: s.dr + h * k.dr,
        dv: s.dv + h * k.dv,
    }
}

fn rk4(s: &State, t: f64, h: f64, perturbation: Perturbation) -> State {
    let k1 = derivative(s, t, perturbation);
    let k2 = derivative(&shifted(s, &k1, 0.5 * h), t + 0.5 * h, perturbation);
    let k3 = derivative(&shifted(s, &k2, 0.5 * h), t + 0.5 * h, perturbation);
    let k4 = derivative(&shifted(s, &k3, h), t + h, perturbation);
    let mix = |a: Vector2<f64>, b: Vector2<f64>, c: Vector2<f64>, d: Vector2<f64>| {
        (a + 2.0 * b + 2.0 * c + d) * (h / 6.0)
    };
    State {
        r: s.r + mix(k1.r, k2.r, k3.r, k4.r),
        v: s.v + mix(k1.v, k2.v, k3.v, k4.v),
        dr: s.dr + mix(k1.dr, k2.dr, k3.dr, k4.dr),
        dv: s.dv + mix(k1.dv, k2.dv, k3.dv, k4.dv),
    }
}
