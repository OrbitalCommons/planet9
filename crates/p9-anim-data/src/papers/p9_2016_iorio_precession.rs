//! Fig. 1 fixed-direction tide, not a direction-averaged ring at r(f).
use p9_2016_iorio_precession::directional::{
    MASSES, NODE_BOUNDS, NODE_RANGE, PERIHELION_BOUNDS, PUBLISHED_ALLOWED_DEG, SaturnTide,
    allowed_map,
};
use p9_core::data::ephemeris_constraint::brown_batygin_orbit;
use serde_json::{Value, json};

pub fn export() -> Value {
    let orbit = brown_batygin_orbit();
    let maps: Vec<_> = MASSES.iter().map(|m| allowed_map(*m, 0.5)).collect();
    let tide = SaturnTide::default();
    let f_deg: Vec<f64> = (0..=360).map(|i| 90.0 + i as f64 * 0.5).collect();
    let rates: Vec<_> = f_deg.iter().map(|f| tide.rates(&orbit, *f)).collect();
    json!({
        "orbit": {"mass_earth": orbit.mass_earth, "a_au": orbit.a, "e": orbit.e,
                  "i_deg": orbit.i.to_degrees(), "omega_deg": orbit.omega.to_degrees(),
                  "node_deg": orbit.omega_big.to_degrees()},
        "frame": "equatorial J2000",
        "saturn_state": "DE440 J2000; exact Saturn inputs for paper Fig. 1 unprinted",
        "method": "fixed-direction quadrupole, Saturn orbit averaged, both INPOP10a bounds",
        "grid_step_deg": 0.5,
        "node_range_deg": NODE_RANGE,
        "maps": maps,
        "saturn": {
            "f_deg": f_deg,
            "perihelion_mas_cy": rates.iter().map(|r| r.perihelion_mas_cy).collect::<Vec<_>>(),
            "node_mas_cy": rates.iter().map(|r| r.node_mas_cy).collect::<Vec<_>>(),
            "perihelion_bounds_mas_cy": PERIHELION_BOUNDS,
            "node_bounds_mas_cy": NODE_BOUNDS,
        },
        "allowed_from_deg": maps[0].envelope_deg[0],
        "allowed_to_deg": maps[0].envelope_deg[1],
        "published": {"allowed_from_deg": PUBLISHED_ALLOWED_DEG[0],
                      "allowed_to_deg": PUBLISHED_ALLOWED_DEG[1],
                      "meaning": "approximate abstract range, not a digitized Fig. 1 envelope"},
    })
}
