//! Exploratory Kuiper replay using real DES exposures, not footprint boxes.
//! Original per-object colour inputs and clone seed/count are not supplied in
//! the Y6 article. This uses journal H_r and later released colours, plus
//! Keplerian propagation and mean CCD polygons: no graded paper comparison.
use crate::catalog::{Angle, DesTno, DES_EXTREME_TNOS};
use nalgebra::Vector3;
use p9_2022_des::observed::{observations_for_orbit, recoverable_at_distance};
use p9_core::analysis::circular::kuiper_statistic;
use p9_core::constants::{
    GM_SUN, MASS_JUPITER_SOLAR, MASS_NEPTUNE_SOLAR, MASS_SATURN_SOLAR, MASS_URANUS_SOLAR,
};
use p9_core::types::{cartesian_to_elements, OrbitalElements, StateVector};
use rand::{rngs::StdRng, Rng, SeedableRng};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::f64::consts::TAU;
use std::sync::LazyLock;

#[derive(Deserialize)]
struct Frame {
    epoch_jd: f64,
    sun_barycentric_ecliptic_au: [f64; 3],
    sun_barycentric_ecliptic_au_day: [f64; 3],
}
static FRAME: LazyLock<Frame> =
    LazyLock::new(|| serde_json::from_str(include_str!("../data/source.json")).unwrap());

#[derive(Serialize, Deserialize)]
pub struct CloneSample {
    pub name: String,
    pub attempted: usize,
    pub detected: usize,
    pub histograms: Vec<Vec<usize>>,
}
#[derive(Serialize, Deserialize)]
pub struct KuiperResult {
    pub angle: String,
    pub statistic: f64,
    pub p: f64,
    pub published_p: f64,
}
#[derive(Serialize, Deserialize)]
pub struct Replay {
    pub seed: u64,
    pub clones_per_object: usize,
    pub null_draws: usize,
    pub objects: Vec<CloneSample>,
    pub kuiper: Vec<KuiperResult>,
}
/// Fixed-budget run archived with its inputs and limitations in data/README.md.
/// Loading this result does not rerun sixteen million clones during film export.
pub fn archived_replay() -> Replay {
    serde_json::from_str(include_str!("../data/replay.json")).expect("valid archived DES replay")
}

const ANGLES: [Angle; 3] = [Angle::ArgPeri, Angle::Node, Angle::Varpi];

fn draw_object(o: &DesTno, count: usize, seed: u64) -> CloneSample {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut result = CloneSample {
        name: o.name.clone(),
        attempted: count,
        detected: 0,
        histograms: vec![vec![0; 360]; 3],
    };
    let gm_total = GM_SUN
        * (1.0 + MASS_JUPITER_SOLAR + MASS_SATURN_SOLAR + MASS_URANUS_SOLAR + MASS_NEPTUNE_SOLAR);
    for _ in 0..count {
        let omega = rng.gen::<f64>() * TAU;
        let node = rng.gen::<f64>() * TAU;
        let bary = OrbitalElements {
            a: o.a,
            e: o.e,
            i: o.i_deg.to_radians(),
            omega,
            omega_big: node,
            mean_anomaly: rng.gen::<f64>() * TAU,
        }
        .to_state_vector(gm_total);
        let helio = StateVector::new(
            bary.pos - Vector3::from(FRAME.sun_barycentric_ecliptic_au),
            bary.vel - Vector3::from(FRAME.sun_barycentric_ecliptic_au_day),
        );
        let el = cartesian_to_elements(&helio, GM_SUN);
        let obs = observations_for_orbit(
            &el,
            FRAME.epoch_jd,
            o.h_mag + o.g_minus_r,
            [
                0.,
                o.g_minus_r,
                o.g_minus_r + o.r_minus_i,
                o.g_minus_r + o.r_minus_z,
            ],
        );
        let times: Vec<_> = obs
            .iter()
            .filter(|x| rng.gen::<f64>() < x.probability)
            .map(|x| x.jd)
            .collect();
        // Use the first detected epoch as the discovery-distance convention.
        // The original run's exact distance-bin convention is not archived.
        let dt = times.first().copied().unwrap_or(FRAME.epoch_jd) - FRAME.epoch_jd;
        let mut at_discovery = el;
        at_discovery.mean_anomaly += (GM_SUN / el.a.powi(3)).sqrt() * dt;
        let distance = at_discovery.to_state_vector(GM_SUN).pos.norm();
        if recoverable_at_distance(&times, distance) {
            result.detected += 1;
            for (k, a) in [omega, node, (omega + node).rem_euclid(TAU)]
                .into_iter()
                .enumerate()
            {
                result.histograms[k][(a.to_degrees().floor() as usize).min(359)] += 1;
            }
        }
    }
    result
}

/// Equal object weights, as in the inverse-detection-probability correction
/// of Bernardinelli 2020 Eq. 1. Pooling raw detections would overweight bright
/// objects. Piecewise-uniform one-degree bins; no target p-value used.
fn mixture_cdf(objects: &[CloneSample], k: usize) -> Vec<f64> {
    assert!(
        objects.iter().all(|x| x.detected > 0),
        "increase clones: empty conditional sample"
    );
    let mut cdf = vec![0.0; 361];
    for b in 0..360 {
        cdf[b + 1] = cdf[b]
            + objects
                .iter()
                .map(|o| o.histograms[k][b] as f64 / o.detected as f64)
                .sum::<f64>()
                / objects.len() as f64;
    }
    cdf[360] = 1.;
    cdf
}
fn probability_integral(angle: f64, cdf: &[f64]) -> f64 {
    let d = angle.rem_euclid(TAU).to_degrees();
    let b = (d.floor() as usize).min(359);
    (cdf[b] + (d - b as f64) * (cdf[b + 1] - cdf[b])) * TAU
}
/// Run with a fixed count/seed, never stopping when a published p-value is hit.
pub fn run(clones_per_object: usize, null_draws: usize, seed: u64) -> Replay {
    let objects: Vec<_> = DES_EXTREME_TNOS
        .par_iter()
        .enumerate()
        .map(|(j, o)| draw_object(o, clones_per_object, seed.wrapping_add(j as u64)))
        .collect();
    let mut rng = StdRng::seed_from_u64(seed.wrapping_add(1000));
    let mut kuiper = Vec::new();
    for (k, angle) in ANGLES.iter().enumerate() {
        let cdf = mixture_cdf(&objects, k);
        let u: Vec<_> = DES_EXTREME_TNOS
            .iter()
            .map(|o| probability_integral(angle.of(o), &cdf))
            .collect();
        let v = kuiper_statistic(&u);
        let larger = (0..null_draws)
            .filter(|_| {
                let x: Vec<_> = (0..u.len()).map(|_| rng.gen::<f64>() * TAU).collect();
                kuiper_statistic(&x) >= v
            })
            .count();
        kuiper.push(KuiperResult {
            angle: angle.label().into(),
            statistic: v,
            p: (larger + 1) as f64 / (null_draws + 1) as f64,
            published_p: [0.9224, 0.9514, 0.8788][k],
        });
    }
    Replay {
        seed,
        clones_per_object,
        null_draws,
        objects,
        kuiper,
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn clone_nodes_use_the_ecliptic_input_not_object_or_equatorial_angles() {
        for node_deg in [0.0_f64, 0.001, 45.0, 90.0, 180.0, 359.999, 360.0] {
            let el = OrbitalElements {
                a: 170.,
                e: 0.7,
                i: 20_f64.to_radians(),
                omega: 0.37,
                omega_big: node_deg.to_radians(),
                mean_anomaly: 0.61,
            };
            let s = el.to_state_vector(GM_SUN);
            let h = s.pos.cross(&s.vel);
            // Ascending node points along z cross h, independently of extraction.
            let direct = h.x.atan2(-h.y);
            let roundtrip = cartesian_to_elements(&s, GM_SUN).omega_big;
            let delta = |x: f64| (x + std::f64::consts::PI).rem_euclid(TAU) - std::f64::consts::PI;
            assert!(delta(direct - el.omega_big).abs() < 1e-12);
            assert!(delta(roundtrip - el.omega_big).abs() < 1e-12);
        }
    }
    #[test]
    fn archive_has_full_conditional_samples() {
        let r = archived_replay();
        assert_eq!(r.objects.len(), DES_EXTREME_TNOS.len());
        for (o, input) in r.objects.iter().zip(DES_EXTREME_TNOS.iter()) {
            assert_eq!(o.name, input.name);
            assert_eq!(o.attempted, r.clones_per_object);
            assert!(o.detected > 0 && o.detected <= o.attempted);
            assert_eq!(o.histograms.len(), 3);
            for bins in &o.histograms {
                assert_eq!(bins.len(), 360);
                assert_eq!(bins.iter().sum::<usize>(), o.detected);
            }
        }
        assert_eq!(r.kuiper.len(), 3);
        assert!(r.kuiper.iter().all(|k| (0.0..=1.0).contains(&k.p)));
        // Detect an archive copied from a different catalogue or CDF convention.
        for (k, angle) in ANGLES.iter().enumerate() {
            let cdf = mixture_cdf(&r.objects, k);
            let u: Vec<_> = DES_EXTREME_TNOS
                .iter()
                .map(|o| probability_integral(angle.of(o), &cdf))
                .collect();
            assert!((kuiper_statistic(&u) - r.kuiper[k].statistic).abs() < 1e-12);
        }
    }
    #[test]
    fn conditional_mixture_weights_objects_not_raw_counts() {
        let mut a = CloneSample {
            name: "a".into(),
            attempted: 1000,
            detected: 100,
            histograms: vec![vec![0; 360]],
        };
        a.histograms[0][0] = 100;
        let mut b = CloneSample {
            name: "b".into(),
            attempted: 1000,
            detected: 1,
            histograms: vec![vec![0; 360]],
        };
        b.histograms[0][359] = 1;
        let c = mixture_cdf(&[a, b], 0);
        assert!((c[1] - 0.5).abs() < 1e-14);
        assert_eq!(c[360], 1.);
    }
    #[test]
    fn probability_integral_is_identity_for_uniform_selection() {
        let c: Vec<_> = (0..=360).map(|x| x as f64 / 360.).collect();
        for d in [0., 0.2, 143.7, 359.9] {
            let a = d * TAU / 360.;
            assert!((probability_integral(a, &c) - a).abs() < 1e-14);
        }
    }
}
