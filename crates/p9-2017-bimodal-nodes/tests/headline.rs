//! Headline tests for de la Fuente Marcos & de la Fuente Marcos (2017),
//! arXiv:1706.06981. One test per published number or claim; each states its
//! tolerance and why.

use p9_2017_bimodal_nodes::analysis::{
    centaurs_passing_cut, counts_after_named_exclusions, etnos_passing_cut,
    freedman_diaconis_width, planet_for_interior_resonance, AVOIDED_RANGE_AU, PAPER_EXCLUDED,
};
use p9_2017_bimodal_nodes::nodes::{elements, monte_carlo_nodes, nodal_distances, MC_INSTANCES};
use p9_2017_bimodal_nodes::tables::{Published, TABLE1, TABLE2};

/// Half a unit in the last printed digit of a published centre value (the
/// five poorly determined orbits are printed to whole au, the rest to 0.01 au
/// or better), plus 1e-4 of the distance for the rounding of the tabulated
/// elements themselves: e printed to 1e-5 moves 1 − e² by up to 1e-4 of its
/// value at e = 0.93 (2013 SY99), and r+ of 1996 PW (1 + e cos ω = 0.010) is
/// as sensitive to its six-decimal e.
fn centre_tol(name: &str, published: f64) -> f64 {
    let digit = if PAPER_EXCLUDED.contains(&name) {
        0.5
    } else {
        0.005
    };
    digit + 1e-4 * published.abs()
}

fn check_centre(name: &str, label: &str, ours: f64, published: Published) {
    let tol = centre_tol(name, published.mean);
    assert!(
        (ours - published.mean).abs() <= tol,
        "{name} {label}: Eq. (1) gives {ours:.4}, Table publishes {:.4} (tol {tol})",
        published.mean
    );
}

/// Published σ is printed to two significant figures (up to 5 % rounding);
/// a 2 500-draw sample standard deviation has 1/√(2·2500) = 1.4 % scatter,
/// and the tabulated element σ are themselves rounded. 10 % plus half a
/// printed 0.01 digit covers all three.
fn check_sigma(name: &str, label: &str, ours: f64, published: Published) {
    let tol = 0.10 * published.sigma + 0.005;
    assert!(
        (ours - published.sigma).abs() <= tol,
        "{name} {label}: MC σ {ours:.4} vs published {:.4} (tol {tol:.4})",
        published.sigma
    );
}

#[test]
fn table1_nodal_distances_are_eq1_at_nominal_elements() {
    for r in &TABLE1 {
        let (hp, hm) = nodal_distances(&elements(r.a, r.e, r.i_deg, r.omega_deg));
        let (bp, bm) = nodal_distances(&elements(r.a_b, r.e_b, r.i_b_deg, r.omega_b_deg));
        check_centre(r.name, "helio r+", hp, r.pub_r_asc);
        check_centre(r.name, "helio r-", hm, r.pub_r_desc);
        check_centre(r.name, "bary r+", bp, r.pub_rb_asc);
        check_centre(r.name, "bary r-", bm, r.pub_rb_desc);
    }
}

#[test]
fn table2_nodal_distances_are_eq1_at_nominal_elements() {
    // Includes the retrograde-label switch of Section 2 (e.g. 336756, i = 141°).
    for r in &TABLE2 {
        let (rp, rm) = nodal_distances(&elements(r.a, r.e, r.i_deg, r.omega_deg));
        check_centre(r.name, "r+", rp, r.pub_r_asc);
        check_centre(r.name, "r-", rm, r.pub_r_desc);
    }
}

#[test]
fn table1_uncertainties_from_monte_carlo() {
    // The five σ_a/a > 50 % orbits are heavy-tailed (e can exceed 1) and their
    // sample σ is seed-dependent; they are not compared.
    for (k, r) in TABLE1.iter().enumerate() {
        if PAPER_EXCLUDED.contains(&r.name) {
            continue;
        }
        let seed = k as u64;
        let (hp, hm) = monte_carlo_nodes(
            r.a,
            r.sigma_a,
            r.e,
            r.sigma_e,
            r.i_deg,
            r.omega_deg,
            r.sigma_omega_deg,
            MC_INSTANCES,
            seed,
        );
        // Section 3: barycentric runs use the Table 1 (heliocentric) σ.
        let (bp, bm) = monte_carlo_nodes(
            r.a_b,
            r.sigma_a,
            r.e_b,
            r.sigma_e,
            r.i_b_deg,
            r.omega_b_deg,
            r.sigma_omega_deg,
            MC_INSTANCES,
            seed + 1000,
        );
        check_sigma(r.name, "helio r+", hp.sigma, r.pub_r_asc);
        check_sigma(r.name, "helio r-", hm.sigma, r.pub_r_desc);
        check_sigma(r.name, "bary r+", bp.sigma, r.pub_rb_asc);
        check_sigma(r.name, "bary r-", bm.sigma, r.pub_rb_desc);
    }
}

#[test]
fn table2_uncertainties_from_monte_carlo() {
    for (k, r) in TABLE2.iter().enumerate() {
        let (Some(sa), Some(se), Some(sw)) = (r.sigma_a, r.sigma_e, r.sigma_omega_deg) else {
            continue; // 2006 UL321: no published σ
        };
        if PAPER_EXCLUDED.contains(&r.name) {
            continue;
        }
        let (p, m) = monte_carlo_nodes(
            r.a,
            sa,
            r.e,
            se,
            r.i_deg,
            r.omega_deg,
            sw,
            MC_INSTANCES,
            2000 + k as u64,
        );
        check_sigma(r.name, "r+", p.sigma, r.pub_r_asc);
        check_sigma(r.name, "r-", m.sigma, r.pub_r_desc);
    }
}

#[test]
fn only_the_most_uncertain_etnos_have_ascending_nodes_beyond_200_au() {
    // Section 3, barycentric (Fig. 2). Exact set comparison.
    let mut far: Vec<&str> = TABLE1
        .iter()
        .filter(|r| {
            let (bp, _) = nodal_distances(&elements(r.a_b, r.e_b, r.i_b_deg, r.omega_b_deg));
            bp > 200.0
        })
        .map(|r| r.name)
        .collect();
    far.sort_unstable();
    assert_eq!(far, ["2003 SS422", "2014 FE72"]);
}

#[test]
fn sample_size_after_quality_cut() {
    // Section 5: "41 objects (20 ETNOs and 21 extreme Centaurs)". Exact counts.
    let published = (20, 21);
    assert_eq!(counts_after_named_exclusions(), published);
    // The σ_a/a > 50 % rule of Section 4 applied literally also drops
    // 2013 FS28 (98.78/196.70 = 0.502): 40 objects, ratio 40/41 = 0.976.
    let etnos = etnos_passing_cut();
    assert_eq!((etnos.len(), centaurs_passing_cut().len()), (19, 21));
    assert!(!etnos.iter().any(|r| r.name == "2013 FS28"));
}

#[test]
fn avoided_nodes_imply_planet_near_300_or_360_au() {
    // Section 5: 3:2 → "close to 300 au", 2:1 → "nearly 360 au". The paper
    // does not say which node distance it inverted; we use the centre of the
    // (200, 250) au gap and allow 3 %, the width of "close to"/"nearly".
    let (lo, hi) = AVOIDED_RANGE_AU;
    let mid = 0.5 * (lo + hi);
    let a32 = planet_for_interior_resonance(mid, 3, 2);
    let a21 = planet_for_interior_resonance(mid, 2, 1);
    assert!(
        (a32 / 300.0 - 1.0).abs() < 0.03,
        "3:2 planet at {a32:.1} au"
    );
    assert!(
        (a21 / 360.0 - 1.0).abs() < 0.03,
        "2:1 planet at {a21:.1} au"
    );
    // The published values themselves lie inside the gap edges.
    for (j, k, a) in [(3, 2, 300.0), (2, 1, 360.0)] {
        let lo_p = planet_for_interior_resonance(lo, j, k);
        let hi_p = planet_for_interior_resonance(hi, j, k);
        assert!(
            (lo_p..hi_p).contains(&a),
            "{j}:{k}: {a} not in ({lo_p:.0}, {hi_p:.0})"
        );
    }
}

#[test]
fn figure5_bin_width_is_100_au() {
    // Fig. 5 caption: IQR = 244.5 au, n = 118. Section 5 compares bins centred
    // at 150, 250, 350 and 550 au, i.e. 100 au bins. 1 %: the caption IQR is
    // given to four figures; the paper presumably rounded the width.
    let w = freedman_diaconis_width(244.5, 118);
    assert!((w / 100.0 - 1.0).abs() < 0.01, "FD width {w:.2} au");
}

#[test]
fn few_nodes_in_the_gap_have_similar_inclinations() {
    // Sections 3–5 (qualitative, no number published): of the 41 objects with
    // i < 50° (the range of Fig. 4), the nodes in (200, 250) au "have
    // associated values of the inclination within a rather narrow range".
    // Our computation finds two: 2013 FT28 r− (17.3°) and 87269 r+ (20.1°).
    let (lo, hi) = AVOIDED_RANGE_AU;
    let mut incs = Vec::new();
    for r in TABLE1.iter().filter(|r| !PAPER_EXCLUDED.contains(&r.name)) {
        let (p, m) = nodal_distances(&elements(r.a, r.e, r.i_deg, r.omega_deg));
        incs.extend(
            [p, m]
                .into_iter()
                .filter(|d| *d > lo && *d < hi)
                .map(|_| r.i_deg),
        );
    }
    for r in TABLE2
        .iter()
        .filter(|r| !PAPER_EXCLUDED.contains(&r.name) && r.i_deg < 50.0)
    {
        let (p, m) = nodal_distances(&elements(r.a, r.e, r.i_deg, r.omega_deg));
        incs.extend(
            [p, m]
                .into_iter()
                .filter(|d| *d > lo && *d < hi)
                .map(|_| r.i_deg),
        );
    }
    assert_eq!(incs.len(), 2, "nodes in gap: {incs:?}");
    let spread = incs.iter().cloned().fold(f64::MIN, f64::max)
        - incs.iter().cloned().fold(f64::MAX, f64::min);
    assert!(spread < 3.0, "inclination spread {spread:.2}°");
}
