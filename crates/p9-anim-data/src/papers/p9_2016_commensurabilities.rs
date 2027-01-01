//! Film export for the reduced commensurabilities stability diagnostic.
use p9_2016_commensurabilities::clustering::grouping_of;
use p9_2016_commensurabilities::integration::{
    RunOptions, SIX, SNAPSHOT_MYR, T_MYR, Track, UNSTABLE_EXCURSION, integrate, nominal_planet,
};
use p9_core::constants::RAD2DEG;
use serde_json::{Value, json};
use std::thread;

pub fn export() -> Value {
    let tracks: Vec<Track> = thread::scope(|s| {
        let handles: Vec<_> = SIX
            .iter()
            .map(|&name| s.spawn(move || integrate(name, &RunOptions::default())))
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    // Grouping of the arguments of perihelion of whichever objects are still
    // in the run, snapshot by snapshot.
    let n_snap = tracks.iter().map(|t| t.t_myr.len()).max().unwrap_or(0);
    let mut group_t = Vec::new();
    let mut group_r = Vec::new();
    let mut group_n = Vec::new();
    for k in 0..n_snap {
        let angles: Vec<f64> = tracks
            .iter()
            .filter(|t| k < t.omega_rad.len())
            .map(|t| t.omega_rad[k])
            .collect();
        if angles.len() < 2 {
            break;
        }
        group_t.push(k as f64 * SNAPSHOT_MYR);
        group_r.push(grouping_of(&angles).r_bar);
        group_n.push(angles.len());
    }

    let n_unstable = tracks.iter().filter(|t| t.unstable_myr().is_some()).count();
    let objects: Vec<Value> = tracks
        .iter()
        .map(|t| {
            json!({
                "name": t.name,
                "t_myr": t.t_myr,
                "a_au": t.a_au,
                "q_au": t.q_au,
                "i_deg": t.i_deg,
                "omega_deg": t.omega_rad.iter().map(|w| w * RAD2DEG).collect::<Vec<_>>(),
                "lost_myr": t.lost_myr,
                "unstable_myr": t.unstable_myr(),
                "a_excursion": t.excursion(),
                "varpi0_deg": t.varpi0_deg,
                "e0": t.e0,
            })
        })
        .collect();

    let p9 = nominal_planet();
    json!({
        "t_myr": T_MYR,
        "planet": {
            "mass_earth": p9.mass_earth,
            "a_au": p9.a,
            "e": p9.e,
            "i_deg": p9.i * RAD2DEG,
            "varpi_deg": ((p9.omega + p9.omega_big) * RAD2DEG).rem_euclid(360.0),
        },
        "objects": objects,
        "n_objects": SIX.len(),
        "n_unstable": n_unstable,
        "n_stable": SIX.len() - n_unstable,
        "unstable_excursion": UNSTABLE_EXCURSION,
        "omega_grouping": {"t_myr": group_t, "r_bar": group_r, "n": group_n},
        "omega_r_bar_start": group_r.first(),
        "omega_r_bar_end": group_r.last(),
    })
}
