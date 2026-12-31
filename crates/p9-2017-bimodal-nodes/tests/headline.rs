//! Headline tests for de la Fuente Marcos & de la Fuente Marcos (2017),
//! arXiv:1706.06981. One test per published number or claim; each states its
//! tolerance and why.

use p9_2017_bimodal_nodes::analysis::{
    centaurs_passing_cut, counts_after_named_exclusions, etnos_passing_cut,
    freedman_diaconis_width, planet_for_interior_resonance, AVOIDED_RANGE_AU, PAPER_EXCLUDED,
};
use p9_2017_bimodal_nodes::comets::{
    deepest_dip, fig1_bottom_bins, fig1_bottom_sample, fig1_top_bins, fig1_top_sample, fig5_bins,
    fig5_first_dip_significance, fig5_sample, fig5_second_dip_significance, interquartile_range,
    long_axis_comets, short_axis_comets, Caption, FEB_2017, FIG1_BOTTOM_BINS, FIG1_BOTTOM_CAPTION,
    FIG1_TOP_BINS, FIG1_TOP_CAPTION, FIG5_BINS, FIG5_CAPTION, NOV_2017, PUBLISHED_COMETS_A_GT_150,
    PUBLISHED_COMETS_A_LT_1000,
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

// The comet tests below use the archived JPL comet element file. The paper's
// list is dated 2017 June 5; the two Wayback captures of 2017 are 123 days
// before and 156 days after. A published count is "bracketed" when it lies
// between the two captures' values: that needs no tolerance and is what four
// months of newly catalogued comets predicts.

fn bracketed(published: usize, before: usize, after: usize) -> bool {
    before <= published && published <= after
}

#[test]
fn comet_counts_bracket_the_published_ones() {
    // Section 2: 1 120 comets with a < 1 000 au. Section 4: 389 with
    // a > 150 au (e < 1). The nearer capture is also within 2 %, the
    // growth of the catalogue over those 123 days (3 447 to 3 494 comets
    // in 279 days is 1.4 %).
    let (feb, nov) = (FEB_2017.comets(), NOV_2017.comets());
    let short = (short_axis_comets(&feb).len(), short_axis_comets(&nov).len());
    let long = (long_axis_comets(&feb).len(), long_axis_comets(&nov).len());
    assert_eq!(short, (1103, 1130));
    assert_eq!(long, (386, 398));
    assert!(bracketed(PUBLISHED_COMETS_A_LT_1000, short.0, short.1));
    assert!(bracketed(PUBLISHED_COMETS_A_GT_150, long.0, long.1));
    assert!((short.0 as f64 / PUBLISHED_COMETS_A_LT_1000 as f64 - 1.0).abs() < 0.02);
    assert!((long.0 as f64 / PUBLISHED_COMETS_A_GT_150 as f64 - 1.0).abs() < 0.02);
}

/// Fig. 1 caption: sample size bracketed by the two captures; IQR within
/// 0.01 au of the caption for the nearer capture (the caption prints two
/// decimals, and the paper does not name its quartile convention).
fn check_fig1_caption(feb: &[f64], nov: &[f64], caption: Caption) {
    assert!(
        bracketed(caption.n, feb.len(), nov.len()),
        "n {} not between {} and {}",
        caption.n,
        feb.len(),
        nov.len()
    );
    let iqr = interquartile_range(feb);
    assert!(
        (iqr - caption.iqr_au).abs() < 0.01,
        "IQR {iqr:.3} au vs published {}",
        caption.iqr_au
    );
}

/// Each bar within one Poisson error (√n) of the published bar. The bars
/// are not independent draws, so this is a bound on a catalogue that differs
/// by 1.5 % in size, not a statistical test; the largest difference is 9
/// nodes in a bar of 174.
fn check_bins(ours: &[usize], published: &[usize]) {
    assert_eq!(ours.len(), published.len());
    for (k, (o, p)) in ours.iter().zip(published).enumerate() {
        let tol = (*p as f64).sqrt();
        assert!(
            (*o as f64 - *p as f64).abs() <= tol,
            "bin {k}: ours {o}, published {p} (tol {tol:.1})"
        );
    }
}

#[test]
fn figure1_top_panel_from_the_archived_comets() {
    // Caption: IQR = 2.91 au, n = 1 716 (both nodes, inside 6 au).
    let (feb, nov) = (FEB_2017.comets(), NOV_2017.comets());
    check_fig1_caption(
        &fig1_top_sample(&feb),
        &fig1_top_sample(&nov),
        FIG1_TOP_CAPTION,
    );
    check_bins(&fig1_top_bins(&feb), &FIG1_TOP_BINS);
    // The published bars are a transcription of the figure: they must sum
    // to the caption's n.
    assert_eq!(FIG1_TOP_BINS.iter().sum::<usize>(), FIG1_TOP_CAPTION.n);
}

#[test]
fn figure1_bottom_panel_from_the_archived_comets() {
    // Caption: IQR = 2.33 au, n = 1 002 (node closest to Jupiter).
    let (feb, nov) = (FEB_2017.comets(), NOV_2017.comets());
    check_fig1_caption(
        &fig1_bottom_sample(&feb),
        &fig1_bottom_sample(&nov),
        FIG1_BOTTOM_CAPTION,
    );
    check_bins(&fig1_bottom_bins(&feb), &FIG1_BOTTOM_BINS);
    assert_eq!(
        FIG1_BOTTOM_BINS.iter().sum::<usize>(),
        FIG1_BOTTOM_CAPTION.n
    );
}

#[test]
fn comet_nodes_are_bimodal_at_more_than_8_sigma() {
    // Section 2: "statistically significant (> 8σ), if we consider the
    // associated Poisson uncertainties". The paper does not name the bins;
    // we take the dip between the two peaks of the top panel against the
    // lower peak, in units of the dip's √n. One-sided, as published.
    let dip = deepest_dip(&fig1_top_bins(&FEB_2017.comets()));
    assert_eq!((dip.left_peak, dip.dip, dip.right_peak), (198, 107, 192));
    assert!(dip.significance() > 8.0, "{:.2}σ", dip.significance());
    // The same reading of the published bars: (194 − 105)/√105 = 8.69σ.
    let published = deepest_dip(&FIG1_TOP_BINS);
    assert_eq!(
        (published.left_peak, published.dip, published.right_peak),
        (199, 105, 194)
    );
    assert!(published.significance() > 8.0);
}

#[test]
fn figure5_sample_needs_a_cut_the_paper_does_not_state() {
    // Caption: n = 118, IQR = 244.5 au. The sample the text describes (41
    // objects plus every comet with a > 150 au and e < 1, farthest node)
    // has 427 members: 41 + 386. The published bars sum to 118, so 37, not
    // 330, sit inside 100 au. This is a miss, asserted so it stays visible.
    let comets = FEB_2017.comets();
    let sample = fig5_sample(&comets);
    assert_eq!(sample.len(), 427);
    assert_eq!(FIG5_BINS.iter().sum::<usize>(), FIG5_CAPTION.n);
    let ours = fig5_bins(&comets);
    assert_eq!(ours[0], 330);
    assert_eq!(FIG5_BINS[0], 37);
    let iqr = interquartile_range(&sample);
    assert!(iqr < 0.5 * FIG5_CAPTION.iqr_au, "IQR {iqr:.1} au");
    // Beyond 100 au no unstated cut is needed: every bar is within one
    // object of the published one (exact counts; the tolerance is one
    // object because three bars differ by exactly one and we cannot say
    // which object moved between the February capture and June).
    for k in 1..ours.len() {
        assert!(
            ours[k].abs_diff(FIG5_BINS[k]) <= 1,
            "bin {k}: ours {}, published {}",
            ours[k],
            FIG5_BINS[k]
        );
    }
}

#[test]
fn figure5_dip_significances() {
    let ours = fig5_bins(&FEB_2017.comets());
    // Section 5: 350 au bin over the 550 au bin "about 3.7σ". Ours 3.75σ;
    // 0.1σ is the rounding of "about 3.7".
    let second = fig5_second_dip_significance(&ours);
    assert!((second - 3.7).abs() < 0.1, "{second:.2}σ");
    // Section 5: 150 au bin over the 250 au bin "over 4σ". Ours is 3.61σ:
    // bars of 30 and 13 against the published 31 and 12 (4.16σ). One object
    // on each side of the 200 au edge is the whole difference. A miss.
    let first = fig5_first_dip_significance(&ours);
    assert_eq!((ours[1], ours[2]), (30, 13));
    assert!((first - 3.61).abs() < 0.005, "{first:.3}σ");
    assert!(first < 4.0);
    let published = fig5_first_dip_significance(&FIG5_BINS);
    assert!(published > 4.0 && (published - 4.16).abs() < 0.005);
}
