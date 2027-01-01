//! Exact averaging over a 50^3 finite-clone variant and a labelled
//! selection variant from the cited dlFM synthetic-population method.
use crate::elements::TRIPLET;
use crate::metric::{triplet_distance, Aei, Metric};
use p9_2017_binary_stripping::chance::{
    perigee, A_RANGE_AU, EARTH_A_AU, EARTH_E, E_RANGE, I_RANGE_DEG, MAX_ABS_DEC_DEG,
    MAX_DISTANCE_AU, MIN_Q_AU,
};
use p9_core::types::OrbitalElements;
use rand::{rngs::StdRng, Rng, SeedableRng};
use rand_distr::{Distribution, Normal};

/// A finite-pool interpretation of the 125,000 distinct combinations in
/// Section 3.2. The paper does not explicitly specify 50 clones per object;
/// this is a sensitivity variant, not a recovered author setting.
pub const CLONES_PER_OBJECT: usize = 50;
pub fn marginal_clones(n: usize, seed: u64) -> [Vec<Aei>; 3] {
    let mut rng = StdRng::seed_from_u64(seed);
    TRIPLET.map(|o| {
        let distributions = [
            Normal::new(o.a, o.sigma_a).unwrap(),
            Normal::new(o.e, o.sigma_e).unwrap(),
            Normal::new(o.i_deg, o.sigma_i_deg).unwrap(),
        ];
        (0..n)
            .map(|_| distributions.map(|d| d.sample(&mut rng)))
            .collect()
    })
}
/// Exact Cartesian-product average, reduced to pair sums because each term
/// of Eq. 1 depends on just two objects and one element. Within-object
/// cross-element correlations cannot change this mean with fixed marginals.
pub fn clone_average(clones: &[Vec<Aei>; 3], metric: Metric) -> f64 {
    assert!(clones.iter().all(|c| !c.is_empty()));
    let terms = if metric == Metric::Full { 3 } else { 1 };
    let mut sum = 0.;
    for j in 0..3 {
        for k in 0..3 {
            if j == k {
                continue;
            }
            for t in 0..terms {
                let pair_sum: f64 = clones[j]
                    .iter()
                    .flat_map(|x| {
                        clones[k].iter().map(move |y| {
                            let ratio = (x[t] - y[t]) / (0.5 * (x[t] + y[t]));
                            ratio * ratio
                        })
                    })
                    .sum();
                sum += pair_sum / (clones[j].len() * clones[k].len()) as f64;
            }
        }
    }
    sum
}
/// Cited dlFM source's observable-population variant: perigee and declination
/// cuts. Khain's description does not unambiguously say it used this selected
/// set instead of the initial uniform population, so this is NOT the baseline.
pub fn selected_population(n: usize, seed: u64) -> Vec<Aei> {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut out = Vec::with_capacity(n);
    while out.len() < n {
        let a = rng.gen_range(A_RANGE_AU.0..A_RANGE_AU.1);
        let e = rng.gen_range(E_RANGE.0..E_RANGE.1);
        let q = a * (1. - e);
        if q <= MIN_Q_AU || q > MAX_DISTANCE_AU + EARTH_A_AU * (1. + EARTH_E) {
            continue;
        }
        let i: f64 = rng.gen_range(I_RANGE_DEG.0..I_RANGE_DEG.1);
        let orbit = OrbitalElements {
            a,
            e,
            i: i.to_radians(),
            omega_big: rng.gen_range(0.0..std::f64::consts::TAU),
            omega: rng.gen_range(0.0..std::f64::consts::TAU),
            mean_anomaly: 0.,
        };
        let p = perigee(&orbit);
        if p.distance_au < MAX_DISTANCE_AU && p.declination_deg().abs() < MAX_ABS_DEC_DEG {
            out.push([a, e, i]);
        }
    }
    out
}
pub fn population_fraction(
    pop: &[Aei],
    threshold: f64,
    n: usize,
    metric: Metric,
    seed: u64,
) -> f64 {
    assert!(pop.len() >= 3 && n > 0);
    let mut rng = StdRng::seed_from_u64(seed);
    let mut hits = 0;
    for _ in 0..n {
        let a = rng.gen_range(0..pop.len());
        let mut b = rng.gen_range(0..pop.len());
        while b == a {
            b = rng.gen_range(0..pop.len());
        }
        let mut c = rng.gen_range(0..pop.len());
        while c == a || c == b {
            c = rng.gen_range(0..pop.len());
        }
        hits += usize::from(triplet_distance(&[pop[a], pop[b], pop[c]], metric) < threshold);
    }
    hits as f64 / n as f64
}
/// All three recipes are reported; none is chosen to fit the paper's count.
pub fn audit() -> serde_json::Value {
    use crate::covariance::{qv89_clones, qv89_nominal};
    use crate::metric::{
        dlfm_fraction_below, triplet_mean_distance, PAPER_TRIALS, PUBLISHED_DLFM_A_ONLY_FRACTION,
        PUBLISHED_DLFM_FULL_FRACTION,
    };
    use serde_json::json;
    let n = 20 * PAPER_TRIALS;
    let clones = marginal_clones(CLONES_PER_OBJECT, 1);
    let mut later = clones.clone();
    later[1] = qv89_clones(CLONES_PER_OBJECT, 1);
    let selected = selected_population(50_000, 7);
    let rows: Vec<_> = [
        (Metric::Full, "a, e, i", PUBLISHED_DLFM_FULL_FRACTION),
        (
            Metric::SemiMajorAxisOnly,
            "a only",
            PUBLISHED_DLFM_A_ONLY_FRACTION,
        ),
    ]
    .into_iter()
    .map(|(metric, label, published)| {
        let threshold = clone_average(&clones, metric);
        let later_threshold = clone_average(&later, metric);
        let legacy = triplet_mean_distance(PAPER_TRIALS, metric, 1);
        json!({"metric":label,"threshold":threshold,"later_threshold":later_threshold,
            "fraction":dlfm_fraction_below(legacy,n,metric,2),"published":published,
            "finite_clone_fraction":dlfm_fraction_below(threshold,n,metric,2),
            "legacy_fraction":dlfm_fraction_below(legacy,n,metric,2),
            "later_fraction":dlfm_fraction_below(later_threshold,n,metric,2),
            "selected_fraction":population_fraction(&selected,threshold,n,metric,2)})
    })
    .collect();
    let thresholds: Vec<_> = (0..20)
        .map(|seed| {
            let c = marginal_clones(CLONES_PER_OBJECT, seed);
            [
                clone_average(&c, Metric::Full),
                clone_average(&c, Metric::SemiMajorAxisOnly),
            ]
        })
        .collect();
    json!({"metrics":rows,"threshold_seed_trials":thresholds,"qv89_nominal":qv89_nominal(),
        "clones_per_object":CLONES_PER_OBJECT,"control_trials":n,"selected_population_size":selected.len(),
        "available_covariances":1,"triplet_members":3})
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pair_average_equals_all_combinations_and_ignores_cross_element_pairing() {
        let c = marginal_clones(7, 4);
        let mut explicit = 0.0;
        for a in &c[0] {
            for b in &c[1] {
                for z in &c[2] {
                    explicit += triplet_distance(&[*a, *b, *z], Metric::Full);
                }
            }
        }
        explicit /= 343.0;
        assert!((clone_average(&c, Metric::Full) - explicit).abs() < 1e-13);
        let mut permuted = c.clone();
        for group in &mut permuted {
            let e: Vec<_> = group.iter().map(|x| x[1]).rev().collect();
            for (row, value) in group.iter_mut().zip(e) {
                row[1] = value;
            }
        }
        assert!(
            (clone_average(&c, Metric::Full) - clone_average(&permuted, Metric::Full)).abs()
                < 1e-13
        );
    }
}
