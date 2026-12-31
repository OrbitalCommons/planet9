//! Text reports of the three simulations, ours against the paper's numbers.
//! Used by the binary and printed by `tests/headline.rs`.

use std::fmt::Write;

use p9_core::constants::RAD2DEG;

use crate::backward::S1Result;
use crate::capture::CaptureResult;
use crate::injection::S2Result;
use crate::published::{
    S1_CLONES, S1_FINAL_PARTICLES_MIN, S2_APPROACHES_NUSJ, S2_SLOTS, S2_SPAN_YR, S2_TRAJECTORIES,
    S3_CAPTURED, S3_CLONES, S3_MEDIAN_LIBRATION_YR,
};

/// The paper's lower bound on the S1 particle count, scaled to a run with
/// `originals` initial clones instead of 6200.
pub fn scaled_final_particles_min(originals: usize) -> f64 {
    S1_FINAL_PARTICLES_MIN as f64 * originals as f64 / S1_CLONES as f64
}

/// S1 summary.
pub fn s1_report(result: &S1Result) -> String {
    let mut out = String::new();
    let _ = writeln!(
        out,
        "S1: {} original clones, {:.3e} yr backward, {} trajectories in all (paper: > \
         {S1_FINAL_PARTICLES_MIN} from {S1_CLONES}, i.e. > {:.0} at this scale)",
        result.originals,
        result.span_yr,
        result.trajectories,
        scaled_final_particles_min(result.originals)
    );
    let _ = writeln!(
        out,
        "    removed: {} ejected, {} hit the Sun; {} originals left; re-cloned {} times ({} \
         starved outputs); unresolved encounters {}",
        result.ejected,
        result.hit_sun,
        result.original_survivors,
        result.reclone_events,
        result.reclone_starved_outputs,
        result.bs_failures
    );
    let _ = match result.median_lifetime_yr() {
        Some(t) => writeln!(
            out,
            "    median lifetime of the original clones: {t:.3e} yr"
        ),
        None => writeln!(
            out,
            "    more than half of the original clones survive the span"
        ),
    };
    for snapshot in &result.snapshots {
        if snapshot.orbits.is_empty() {
            let _ = writeln!(out, "  t = {:.0e} yr: no live particles", snapshot.time_yr);
            continue;
        }
        let s = snapshot.stats();
        let _ = writeln!(
            out,
            "  t = {:.0e} yr: {} live ({} bound), original survival {:.3}",
            s.time_yr,
            s.live,
            s.bound,
            result.original_survival_fraction(s.time_yr)
        );
        let _ = writeln!(
            out,
            "    q in 5-10 AU {:.3}   q in 5-20 AU {:.3}   median q {:.2} AU   median a {:.1} AU",
            s.frac_q_5_10, s.frac_q_5_20, s.median_q_au, s.median_a_au
        );
        let _ = writeln!(
            out,
            "    q < 10 AU {:.3}; of the {} with a > a_Neptune: q in 5-10 AU {:.3}   q in 5-20 AU \
             {:.3}   median q {:.2} AU",
            s.frac_q_below_10,
            s.outer,
            s.outer_frac_q_5_10,
            s.outer_frac_q_5_20,
            s.outer_median_q_au
        );
        let _ = writeln!(
            out,
            "    i in 90-135 {:.3}   i > 135 {:.3}   prograde {:.3}   polar corridor {:.3}   \
             median i {:.1} (quartiles {:.1}-{:.1})",
            s.frac_i_90_135,
            s.frac_i_above_135,
            s.frac_prograde,
            s.frac_polar_corridor,
            s.median_i_deg,
            s.i_quartiles_deg.0,
            s.i_quartiles_deg.1
        );
        let _ = writeln!(
            out,
            "    a > a_Neptune {:.3}   in a Batygin & Brown (2016) region {:.3}",
            s.frac_trans_neptunian, s.frac_bb16_region
        );
    }
    let _ = writeln!(
        out,
        "    average time per visitor: polar ice-giant region {:.3e} yr ({} visitors), \
         retrograde near-ecliptic region {:.3e} yr ({} visitors)",
        result.polar_ice_giant.mean_time_yr(),
        result.polar_ice_giant.visitors,
        result.retrograde_ecliptic.mean_time_yr(),
        result.retrograde_ecliptic.visitors
    );
    out
}

/// Mean time a trajectory spends in the paper's S2 (years): 2000 x 1 Ga / 51135.
pub fn published_s2_mean_trajectory_time_yr() -> f64 {
    S2_SLOTS as f64 * S2_SPAN_YR / S2_TRAJECTORIES as f64
}

/// The paper's S2 approaches per trajectory (Neptune, Uranus, Saturn, Jupiter).
pub fn published_s2_approach_fractions() -> [f64; 4] {
    S2_APPROACHES_NUSJ.map(|n| n as f64 / S2_TRAJECTORIES as f64)
}

/// S2 summary.
pub fn s2_report(result: &S2Result) -> String {
    let mut out = String::new();
    let _ = writeln!(
        out,
        "S2 (stand-in source population): {:.3e} particle-years, {:.3e} of the paper's",
        result.particle_years,
        result.particle_years / (S2_SLOTS as f64 * S2_SPAN_YR)
    );
    let _ = writeln!(
        out,
        "    trajectories {} -> mean time in the simulation {:.3e} yr (paper {:.3e} yr)",
        result.trajectories,
        result.mean_trajectory_time_yr(),
        published_s2_mean_trajectory_time_yr()
    );
    let _ = writeln!(
        out,
        "    removed: {} ejected, {} inside 4 AU, {} with q > 30.1 AU; unresolved encounters {}",
        result.ejected, result.hit_sun, result.perihelion_lifted, result.bs_failures
    );
    let ours = result.approach_fractions();
    let published = published_s2_approach_fractions();
    for (k, name) in ["Neptune", "Uranus", "Saturn", "Jupiter"]
        .iter()
        .enumerate()
    {
        let _ = writeln!(
            out,
            "    approach {name:8} {:5} trajectories = {:.3e} per trajectory (paper {} = {:.3e}, \
             ratio {:.2})",
            result.approaches_nusj[k],
            ours[k],
            S2_APPROACHES_NUSJ[k],
            published[k],
            ours[k] / published[k]
        );
    }
    for arrival in &result.jupiter_arrivals {
        let _ = writeln!(
            out,
            "    Jupiter arrival at {:.3e} yr: a = {:.3} AU, e = {:.3}, i = {:.1} deg",
            arrival.time_yr,
            arrival.elements.a,
            arrival.elements.e,
            arrival.elements.i * RAD2DEG
        );
    }
    out
}

/// S3-style capture summary.
pub fn capture_report(label: &str, result: &CaptureResult) -> String {
    let captured = result.captured_retrograde();
    format!(
        "{label}: {} of {} librate in 1:-1 for >= {} yr = {:.3} (paper {S3_CAPTURED} of \
         {S3_CLONES} = {:.3}); median {} yr (paper {S3_MEDIAN_LIBRATION_YR}); prograde 1:1 \
         captures {}; censored {}; unresolved encounters {}\n",
        captured.len(),
        result.outcomes.len(),
        result.min_libration_yr,
        result.retrograde_capture_fraction(),
        S3_CAPTURED as f64 / S3_CLONES as f64,
        result
            .median_retrograde_libration_yr()
            .map_or("n/a".to_string(), |t| format!("{t:.0}")),
        result.captured_prograde().len(),
        result.outcomes.iter().filter(|o| o.censored).count(),
        result.bs_failures
    )
}
