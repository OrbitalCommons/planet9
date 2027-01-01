use p9_2018_similar_orbits::elements::{
    ae_max_fractional_deviation, angle_range_deg, diameter_km, mean_pairwise_angle_separation_deg,
    small_mass_fractions, ASSUMED_ALBEDO, P9_ANTIALIGNED_A_AU, P9_TEST_E,
    PUBLISHED_ANGLE_RANGE_DEG, PUBLISHED_ANGLE_VARIATION_DEG, PUBLISHED_NEPTUNE_2_27_A_AU,
    PUBLISHED_P9_ANTIALIGNED_Q_AU, PUBLISHED_SMALL_MASS_FRACTION, TRIPLET,
};
use p9_2018_similar_orbits::metric::{
    dlfm_fraction_below, triplet_best_fit, triplet_distance, triplet_mean_distance, Metric,
    PAPER_TRIALS, PUBLISHED_DLFM_A_ONLY_FRACTION, PUBLISHED_DLFM_FULL_FRACTION,
};
use p9_core::analysis::resonance::resonance_semi_major_axis;
use p9_core::constants::A_NEPTUNE_AU;

fn main() {
    println!("Khain et al. (2018), arXiv:1810.10084: ours vs published\n");

    println!("Table 1: perihelion / aphelion from (a, e)");
    for o in &TRIPLET {
        println!(
            "  {:10} q = {:7.3} (pub {:7.3})  Q = {:7.2} (pub {:7.2})",
            o.name,
            o.perihelion(),
            o.published_q,
            o.aphelion(),
            o.published_aphelion
        );
    }

    let mean = mean_pairwise_angle_separation_deg();
    let range = angle_range_deg();
    println!("\nAngular spread (i, ω, Ω) in degrees");
    println!("  mean pairwise: {mean:5.1?}  (abstract {PUBLISHED_ANGLE_VARIATION_DEG:?})");
    println!("  full range:    {range:5.1?}  (Sec. 5 {PUBLISHED_ANGLE_RANGE_DEG:?})");
    let (da, de) = ae_max_fractional_deviation();
    println!(
        "  max |x - mean|/mean: a {:.2}%, e {:.2}%  (pub 'less than about 2 percent')",
        100.0 * da,
        100.0 * de
    );

    println!("\nSizes at albedo {ASSUMED_ALBEDO} (Sec. 2.2)");
    for o in &TRIPLET {
        println!(
            "  {:10} D = {:5.1} km (pub {:.0})",
            o.name,
            diameter_km(o.h_mag, ASSUMED_ALBEDO),
            o.published_diameter_km
        );
    }
    let m = small_mass_fractions();
    println!(
        "  mass / M(QV89): UH15 {:.3}, QU89 {:.3}, combined {:.3}  (pub 'about {PUBLISHED_SMALL_MASS_FRACTION}')",
        m[0],
        m[1],
        m[0] + m[1]
    );

    println!("\nResonance locations");
    println!(
        "  Neptune 2:27: a = {:.1} AU (pub 'about {PUBLISHED_NEPTUNE_2_27_A_AU}')",
        resonance_semi_major_axis(27, 2, A_NEPTUNE_AU)
    );
    println!(
        "  P9 (a9 = {P9_ANTIALIGNED_A_AU}) 5:2: a = {:.1} AU; q9 = {:.1} AU (pub '∼{PUBLISHED_P9_ANTIALIGNED_Q_AU}')",
        resonance_semi_major_axis(2, 5, P9_ANTIALIGNED_A_AU),
        P9_ANTIALIGNED_A_AU * (1.0 - P9_TEST_E)
    );

    println!("\nSection 3.2: dlFM control triplets more similar than the observed triplet");
    let n = 20 * PAPER_TRIALS;
    for (metric, label, published) in [
        (
            Metric::Full,
            "Eq. 1 (a, e, i)",
            PUBLISHED_DLFM_FULL_FRACTION,
        ),
        (
            Metric::SemiMajorAxisOnly,
            "Eq. 2 (a only)  ",
            PUBLISHED_DLFM_A_ONLY_FRACTION,
        ),
    ] {
        let d = triplet_mean_distance(PAPER_TRIALS, metric, 1);
        let f = dlfm_fraction_below(d, n, metric, 2);
        println!(
            "  {label}: d_triplet = {d:.5}, fraction = {:.4}% (pub {:.4}%, ratio {:.2})",
            100.0 * f,
            100.0 * published,
            f / published
        );
        let d0 = triplet_distance(&triplet_best_fit(), metric);
        let f0 = dlfm_fraction_below(d0, n, metric, 2);
        println!(
            "    best fit, no clones: d = {d0:.5}, fraction = {:.4}% (ratio {:.2})",
            100.0 * f0,
            f0 / published
        );
    }
}
