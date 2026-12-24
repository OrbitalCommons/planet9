//! Prints the reproduced numbers of de la Fuente Marcos & de la Fuente Marcos
//! (2021, arXiv:2102.02220) next to the published ones.
//!
//! `cargo run --release -p p9-2021-close-encounters [-- <trials>]`; the
//! default is 10⁸ trials per experiment (about 15 s each on 20 cores), the
//! paper used 2×10¹⁰.

use p9_2021_close_encounters::data::TABLE_B1;
use p9_2021_close_encounters::search::{medians, random_search};
use p9_2021_close_encounters::{
    pericentre_hill_radius, period_years, PUBLISHED_APHELION_COUNTS, PUBLISHED_E_RANGE,
    PUBLISHED_HILL, PUBLISHED_MEDIANS_200, PUBLISHED_MEDIANS_300, PUBLISHED_MEDIANS_400,
    PUBLISHED_PERIOD_RANGE_YR, PUBLISHED_RATIO_300_400, PUBLISHED_TRIALS, Q200, Q300, Q400, Q500,
    Q600,
};

fn main() {
    let trials: u64 = std::env::args()
        .nth(1)
        .map(|s| s.parse().expect("trials must be an integer"))
        .unwrap_or(100_000_000);

    println!("Table B.1 census (39 ETNOs)");
    for (q, n) in PUBLISHED_APHELION_COUNTS {
        let ours = TABLE_B1.iter().filter(|r| r.aphelion() < q).count();
        println!("  Q < {q:.0} AU: ours {ours:2}, published {n:2}");
    }
    let e_min = TABLE_B1.iter().map(|r| r.e).fold(f64::INFINITY, f64::min);
    let e_max = TABLE_B1.iter().map(|r| r.e).fold(0.0, f64::max);
    println!(
        "  e range: ours {e_min:.4}-{e_max:.4}, published {:.2}-{:.2}",
        PUBLISHED_E_RANGE.0, PUBLISHED_E_RANGE.1
    );
    let a_min = TABLE_B1.iter().map(|r| r.a).fold(f64::INFINITY, f64::min);
    let a_max = TABLE_B1.iter().map(|r| r.a).fold(0.0, f64::max);
    println!(
        "  period range: ours {:.0}-{:.0} yr, published {:.0}-{:.0} yr",
        period_years(a_min),
        period_years(a_max),
        PUBLISHED_PERIOD_RANGE_YR.0,
        PUBLISHED_PERIOD_RANGE_YR.1
    );

    println!("Hill radii at pericentre");
    for (m, a, e, r) in PUBLISHED_HILL {
        println!(
            "  {m} M_E, a={a}, e={e}: ours {:.2} AU, published {r} AU",
            pericentre_hill_radius(m, a, e)
        );
    }

    println!("Random searches, {trials} trials each (counts rescaled to 2e10)");
    let mut scaled = Vec::new();
    for p in [Q300, Q400, Q500, Q600, Q200] {
        let out = random_search(p.experiment, &TABLE_B1, trials, 1);
        let s = out.hits_scaled_to(PUBLISHED_TRIALS);
        scaled.push(s);
        let m = medians(&out.hits);
        println!(
            "  q_p > {:.0} AU, < {} AU: {} hits -> {s:.0}, published {} (ratio {:.2}); \
             medians a={:.0} e={:.2} i={:.0} node={:.0} peri={:.0}",
            p.experiment.q_min_au,
            p.experiment.threshold_au,
            out.hits.len(),
            p.recorded,
            s / p.recorded as f64,
            m[0],
            m[1],
            m[2],
            m[3],
            m[4]
        );
    }
    println!("  published medians q_p>300 {PUBLISHED_MEDIANS_300:?}");
    println!("  published medians q_p>400 {PUBLISHED_MEDIANS_400:?}");
    println!("  published medians q_p>200 {PUBLISHED_MEDIANS_200:?}");
    println!(
        "  ratio N(300)/N(400): ours {:.2}, published {PUBLISHED_RATIO_300_400}",
        scaled[0] / scaled[1]
    );
}
