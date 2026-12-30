//! Rodriguez-Moris & Docobo (2024), The Discovery of Neptune Revisited,
//! arXiv:2405.06310v1, https://arxiv.org/abs/2405.06310.
//!
//! Section 4/Figure 5 starts all planets at 2024-01-01 TDB and integrates
//! backward one Neptune period to 1859. Removing Pluto-Charon changes the
//! geocentric position of Neptune by milliarcseconds (Figure 5 reaches roughly
//! 16 mas in RA*cos Dec and 4.8 mas in Dec). We reproduce
//! that paired N-body experiment with p9-core's Wisdom-Holman integrator.
//! Initial heliocentric ecliptic-J2000 AU/AU-day barycentre vectors are from
//! Horizons DE441; raw responses, request URLs, and parsed rows are archived
//! in data/ (download 2026-12-23). GMs are p9-core constants. The Earth-Moon
//! barycentre replaces Earth's centre; no lunar/relativistic/light-time terms.
//! Unlike the paper's ~0.0058-day step, use 1/2-day steps and test convergence
//! of the paired perturbation, not the absolute trajectory. Eq.10 defines raw
//! RA; Figure 5 actually plots RA*cos Dec, so output uses that projection.
//! The historical Uranus experiments and hypothetical 77.2 AU mass threshold
//! are follow-ups, not inferred from the Pluto experiment.
use nalgebra::Vector3;
use p9_core::constants::{
    GM_EARTH_MOON, GM_JUPITER, GM_MARS, GM_MERCURY, GM_NEPTUNE, GM_PLUTO, GM_SATURN, GM_SUN,
    GM_URANUS, GM_VENUS, YEAR_DAYS,
};
use p9_core::coords::sky::ecliptic_vec_to_equatorial_deg;
use p9_core::integrator::whm::WhmIntegrator;
use p9_core::types::{MassiveBody, SimConfig, StateVector};
use serde::Deserialize;
#[derive(Deserialize)]
struct Row {
    body: usize,
    state: [f64; 6],
}
fn initial_bodies() -> Vec<MassiveBody> {
    let rows: Vec<Row> = serde_json::from_str(include_str!("../data/states-2024.json")).unwrap();
    let gm = [
        GM_MERCURY,
        GM_VENUS,
        GM_EARTH_MOON,
        GM_MARS,
        GM_JUPITER,
        GM_SATURN,
        GM_URANUS,
        GM_NEPTUNE,
        GM_PLUTO,
    ];
    rows.into_iter()
        .map(|r| MassiveBody {
            name: format!("NAIF barycentre {}", r.body),
            gm: gm[r.body - 1],
            mass: gm[r.body - 1] / GM_SUN,
            radius_au: 0.0,
            state: StateVector::new(
                Vector3::new(r.state[0], r.state[1], r.state[2]),
                Vector3::new(r.state[3], r.state[4], r.state[5]),
            ),
        })
        .collect()
}
#[derive(Debug, Clone, Copy)]
pub struct Perturbation {
    /// Maximum absolute RA*cos(declination) residual, Figure 5 convention.
    pub max_ra_mas: f64,
    pub max_dec_mas: f64,
    /// Signed RA*cos(declination) residual at the final (earliest) epoch.
    pub final_ra_mas: f64,
    pub final_dec_mas: f64,
}
pub fn pluto_perturbation(years: f64, step_days: f64) -> Perturbation {
    assert!(years > 0.0 && step_days > 0.0 && step_days <= 2.0);
    let mut with = initial_bodies();
    let mut without = with[..8].to_vec();
    let integrator = WhmIntegrator::new();
    let config = SimConfig::standard_4gyr();
    let steps = (years * YEAR_DAYS / step_days).ceil() as usize;
    let dt = -years * YEAR_DAYS / steps as f64;
    let mut out = Perturbation {
        max_ra_mas: 0.0,
        max_dec_mas: 0.0,
        final_ra_mas: 0.0,
        final_dec_mas: 0.0,
    };
    for _ in 0..steps {
        integrator.step(&mut with, &mut [], &mut [], dt, &config);
        integrator.step(&mut without, &mut [], &mut [], dt, &config);
        let (a, d) = ecliptic_vec_to_equatorial_deg(&(with[7].state.pos - with[2].state.pos));
        let (aa, dd) =
            ecliptic_vec_to_equatorial_deg(&(without[7].state.pos - without[2].state.pos));
        let dra = ((aa - a + 180.0).rem_euclid(360.0) - 180.0) * d.to_radians().cos() * 3_600_000.0;
        let ddec = (dd - d) * 3_600_000.0;
        out.max_ra_mas = out.max_ra_mas.max(dra.abs());
        out.max_dec_mas = out.max_dec_mas.max(ddec.abs());
        out.final_ra_mas = dra;
        out.final_dec_mas = ddec;
    }
    out
}
