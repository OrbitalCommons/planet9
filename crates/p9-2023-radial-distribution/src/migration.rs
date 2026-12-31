//! The four giant planets and Neptune's Stage 1 migration.
//!
//! The paper adopts "the migration model s10/30j from Nesvorný et al. (2020)
//! ... (e.g., tau = 10 Myr for t < 10 Myr and instability at t = 10 Myr)"
//! (Sect. 2). Table 1 of Nesvorný et al. (2020, arXiv:2006.01806) gives
//! `a_N,0 = 24 au`, `tau_1 = 10 Myr`, a 0.4 au jump at the transition,
//! `tau_2 = 30 Myr` and a final `a_N = 30.1 au`; Neptune "migrates on a
//! circular orbit before the instability". Only Stage 1 (t < 10 Myr, the
//! Sun's residence time in the cluster) is integrated here.
//!
//! As in the paper's modified `swift_rmvs4`, the planets are integrated as an
//! N-body system and artificial forces drive the migration and damp the ice
//! giants' eccentricities. Not published, and chosen here: the Stage 1
//! asymptote (30.1 au, which puts Neptune at 27.9 au at 10 Myr, the "≃ 28 au"
//! of Sect. 1), Uranus's start (17 au, migrating to an asymptote of 19.2 au on
//! the same timescale), the eccentricity-damping time (1 Myr), and Jupiter and
//! Saturn on their present orbits.

use p9_core::constants::{GM_SUN, YEAR_DAYS};
use p9_core::initial_conditions::planets::{
    jupiter_j2000, neptune_j2000, saturn_j2000, uranus_j2000,
};
use p9_core::types::{cartesian_to_elements, elements_to_cartesian, MassiveBody};

/// Neptune's initial semimajor axis, au (Nesvorný et al. 2020, Table 1).
pub const A_NEPTUNE_START_AU: f64 = 24.0;
/// Asymptote of Neptune's Stage 1 exponential migration, au.
pub const A_NEPTUNE_ASYMPTOTE_AU: f64 = 30.1;
/// Uranus's initial semimajor axis, au (not published; see module doc).
pub const A_URANUS_START_AU: f64 = 17.0;
/// Asymptote of Uranus's migration, au.
pub const A_URANUS_ASYMPTOTE_AU: f64 = 19.2;
/// Stage 1 e-folding migration time, Myr (Sect. 2).
pub const TAU_MIGRATION_MYR: f64 = 10.0;
/// Eccentricity-damping time of the ice giants, Myr (not published).
pub const TAU_ECC_DAMP_MYR: f64 = 1.0;
/// Initial eccentricity of the ice giants.
pub const ICE_GIANT_E0: f64 = 0.005;

/// Index of Uranus and Neptune in [`initial_planets`].
pub const URANUS: usize = 2;
pub const NEPTUNE: usize = 3;

/// Prescribed semimajor axis `a0 + (a_inf - a0)(1 - exp(-t/tau))`, au.
pub fn prescribed_a(a0: f64, a_inf: f64, t_days: f64) -> f64 {
    let tau = TAU_MIGRATION_MYR * 1.0e6 * YEAR_DAYS;
    a0 + (a_inf - a0) * (1.0 - (-t_days / tau).exp())
}

/// Neptune's prescribed Stage 1 semimajor axis at `t_days`, au.
pub fn neptune_prescribed_a(t_days: f64) -> f64 {
    prescribed_a(A_NEPTUNE_START_AU, A_NEPTUNE_ASYMPTOTE_AU, t_days)
}

fn replaced_orbit(mut body: MassiveBody, a: f64, e: f64) -> MassiveBody {
    let gm = GM_SUN + body.gm;
    let mut el = cartesian_to_elements(&body.state, gm);
    el.a = a;
    el.e = e;
    body.state = elements_to_cartesian(&el, gm);
    body
}

/// Jupiter and Saturn on their J2000 orbits; Uranus and Neptune at their
/// pre-migration semimajor axes on near-circular orbits, keeping their J2000
/// orientation.
pub fn initial_planets() -> Vec<MassiveBody> {
    vec![
        jupiter_j2000(),
        saturn_j2000(),
        replaced_orbit(uranus_j2000(), A_URANUS_START_AU, ICE_GIANT_E0),
        replaced_orbit(neptune_j2000(), A_NEPTUNE_START_AU, ICE_GIANT_E0),
    ]
}

/// Artificial migration and damping forces on Uranus and Neptune over `dt`
/// days at time `t_days`. An along-track acceleration `v (da/dt) / (2 a)`
/// changes the semimajor axis at the prescribed rate; a radial acceleration
/// `-2 (v.r) r / (r^2 tau_e)` damps the eccentricity without changing `a` to
/// first order.
pub fn migration_kick(planets: &mut [MassiveBody], t_days: f64, dt: f64) {
    let tau = TAU_MIGRATION_MYR * 1.0e6 * YEAR_DAYS;
    let tau_e = TAU_ECC_DAMP_MYR * 1.0e6 * YEAR_DAYS;
    let decay = (-t_days / tau).exp();
    for (idx, a0, a_inf) in [
        (URANUS, A_URANUS_START_AU, A_URANUS_ASYMPTOTE_AU),
        (NEPTUNE, A_NEPTUNE_START_AU, A_NEPTUNE_ASYMPTOTE_AU),
    ] {
        let a_now = prescribed_a(a0, a_inf, t_days);
        let a_dot = (a_inf - a0) / tau * decay;
        let s = &mut planets[idx].state;
        let radial = s.pos * (s.vel.dot(&s.pos) / s.pos.norm_squared());
        s.vel += s.vel * (0.5 * a_dot / a_now * dt) - radial * (2.0 * dt / tau_e);
    }
}
