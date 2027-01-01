//! The comet sample of Sections 2, 4 and 5, from JPL's bulk comet element
//! file as archived by the Wayback Machine, and the histograms built on it.
//!
//! The paper took its comets from JPL's Small-Body Database "as of 2017
//! June 5" and does not tabulate them. JPL publishes the same elements as one
//! fixed-width file, `ELEMENTS.COMET`. The Wayback Machine holds two
//! captures of it from 2017 and none nearer the paper's date:
//!
//! | capture | days from 2017 June 5 | comets | raw sha256 |
//! |---|---:|---:|---|
//! | 2017-02-02 | −123 | 3 447 | `5d51fe05…e479e7` |
//! | 2017-11-08 | +156 | 3 494 | `e45a9740…e72a09` |
//!
//! The February capture is the nearer one and is the sample used for every
//! number compared with the paper; the November capture is kept to show
//! which differences are just the four months of new comets.
//!
//! `data/jpl_comets_elliptic_<date>.csv` holds the rows with e < 1 (the paper
//! only uses comets with a defined semimajor axis), reduced to designation,
//! q, e, i and ω with the digits copied verbatim. Each file's header gives
//! the source URL, the fetch and reduction commands and the raw file's
//! sha256. The reduced files' own sha256 are
//! `2794cb818e62a88771830b4578f65a9528a8b858ad2dc3de1019d46a2e5a2c4c`
//! (February) and
//! `a20210a94acc79e2b57ef308a68ffe3e57d92e783b6b0975e291ac4b18cebcf9`
//! (November).
//!
//! # What is the paper's and what is ours
//!
//! Stated in the paper: the cuts a < 1 000 au (Fig. 1) and a > 150 au with
//! e < 1 (Figs 4, 5), Equation (1), "node closest to Jupiter" (5.2 au),
//! "only the node located farthest from the Sun" (Fig. 5), Poisson errors
//! with the Gehrels approximation below n = 21, and the Freedman–Diaconis
//! bin width.
//!
//! Read off the paper's figures, not stated in its text:
//!
//! - The bin counts in [`FIG1_TOP_BINS`], [`FIG1_BOTTOM_BINS`] and
//!   [`FIG5_BINS`]. The figures in the arXiv source are gnuplot vector
//!   files (`fJUPcometN2.eps`, `fEWC.eps`); each bar's height divided by the
//!   axis scale is an integer, and the bars sum to the caption's n (1 716,
//!   1 002 and 118).
//! - [`FIG1_MAX_NODE_AU`]: Fig. 1 only counts nodes inside 6 au. Its last
//!   top-panel bar stops at the plot edge and holds 33 nodes, which is the
//!   count between that bin's lower edge and 6.0 au; 1 716 is far short of
//!   the 2 240 nodes of 1 120 comets.
//!
//! Ours: the quartile convention for the IQR (linear interpolation between
//! order statistics; the paper names none).

use crate::analysis::{freedman_diaconis_width, kept_by_named_exclusions};
use crate::nodes::{elements, nodal_distances};
use crate::tables::{TABLE1, TABLE2};

/// One archived capture of JPL's comet element file, reduced to e < 1.
#[derive(Debug, Clone, Copy)]
pub struct Snapshot {
    /// Capture date (UTC).
    pub date: &'static str,
    /// Days from the paper's stated data date, 2017 June 5.
    pub days_from_paper: i32,
    csv: &'static str,
}

/// Wayback capture 20170202084656: the nearest one to 2017 June 5.
pub const FEB_2017: Snapshot = Snapshot {
    date: "2017-02-02",
    days_from_paper: -123,
    csv: include_str!("../data/jpl_comets_elliptic_20170202.csv"),
};

/// Wayback capture 20171108190454: the next one, after the paper.
pub const NOV_2017: Snapshot = Snapshot {
    date: "2017-11-08",
    days_from_paper: 156,
    csv: include_str!("../data/jpl_comets_elliptic_20171108.csv"),
};

/// A comet on an elliptical orbit.
#[derive(Debug, Clone)]
pub struct Comet {
    pub name: String,
    /// Perihelion distance, au.
    pub q: f64,
    pub e: f64,
    pub i_deg: f64,
    pub omega_deg: f64,
}

impl Comet {
    /// Semimajor axis q/(1 − e), au.
    pub fn a(&self) -> f64 {
        self.q / (1.0 - self.e)
    }

    /// Equation (1) at the catalogued elements: (r+, r−) in au.
    pub fn nodes(&self) -> (f64, f64) {
        nodal_distances(&elements(self.a(), self.e, self.i_deg, self.omega_deg))
    }

    /// The node farther from the Sun (Fig. 5).
    pub fn farthest_node(&self) -> f64 {
        let (p, m) = self.nodes();
        p.max(m)
    }

    /// The node nearer to `r` (Fig. 1, bottom panel, with r = 5.2 au).
    pub fn node_closest_to(&self, r: f64) -> f64 {
        let (p, m) = self.nodes();
        if (p - r).abs() < (m - r).abs() {
            p
        } else {
            m
        }
    }
}

impl Snapshot {
    /// Every comet in the reduced file (all have e < 1).
    pub fn comets(&self) -> Vec<Comet> {
        self.csv
            .lines()
            .filter(|l| !l.starts_with('#') && !l.is_empty())
            .map(|l| {
                let f: Vec<&str> = l.split(',').collect();
                assert_eq!(f.len(), 5, "malformed comet row: {l}");
                let num = |s: &str| s.parse::<f64>().expect("numeric comet element");
                Comet {
                    name: f[0].to_string(),
                    q: num(f[1]),
                    e: num(f[2]),
                    i_deg: num(f[3]),
                    omega_deg: num(f[4]),
                }
            })
            .collect()
    }
}

/// Section 2: Fig. 1 uses "comets with a < 1 000 au".
pub const FIG1_MAX_A_AU: f64 = 1000.0;

/// Sections 3, 4: "comets with a > 150 au and e < 1".
pub const FIG5_MIN_A_AU: f64 = 150.0;

/// Section 2: the primary peak sits "near the present-day value of the
/// semimajor axis of Jupiter (5.2 au)".
pub const JUPITER_A_AU: f64 = 5.2;

/// Outer limit of the nodes counted in Fig. 1, read off the figure (see the
/// module documentation); the paper's text does not state it.
pub const FIG1_MAX_NODE_AU: f64 = 6.0;

/// Section 2: "the number of comets with a < 1 000 au stands at 1 120".
pub const PUBLISHED_COMETS_A_LT_1000: usize = 1120;

/// Section 4: "the number of comets with a > 150 au is 389".
pub const PUBLISHED_COMETS_A_GT_150: usize = 389;

/// A published histogram sample size and interquartile range (a caption).
#[derive(Debug, Clone, Copy)]
pub struct Caption {
    pub n: usize,
    pub iqr_au: f64,
}

/// Fig. 1 caption, top panel: "IQR=2.91 au, n=1 716".
pub const FIG1_TOP_CAPTION: Caption = Caption {
    n: 1716,
    iqr_au: 2.91,
};

/// Fig. 1 caption, bottom panel: "IQR=2.33 au, n=1 002".
pub const FIG1_BOTTOM_CAPTION: Caption = Caption {
    n: 1002,
    iqr_au: 2.33,
};

/// Fig. 5 caption: "IQR=244.5 au, n=118".
pub const FIG5_CAPTION: Caption = Caption {
    n: 118,
    iqr_au: 244.5,
};

/// Fig. 1, top panel: bar heights of `fJUPcometN2.eps`, from 0 au in steps of
/// the Freedman–Diaconis width of the caption (0.486 au).
pub const FIG1_TOP_BINS: [usize; 13] = [
    53, 153, 133, 199, 177, 174, 122, 105, 112, 194, 138, 123, 33,
];

/// Fig. 1, bottom panel: bar heights, from 0 au in steps of 0.466 au.
pub const FIG1_BOTTOM_BINS: [usize; 13] = [20, 32, 43, 63, 55, 63, 61, 69, 92, 135, 163, 148, 58];

/// Fig. 5: bar heights of `fEWC.eps`, bins centred on 50, 150, … 950 au.
pub const FIG5_BINS: [usize; 10] = [37, 31, 12, 14, 10, 3, 5, 2, 4, 0];

/// Fig. 5 bin width, au. Section 5 names the bins by their centres (150,
/// 250, 350, 550 au); the caption's IQR and n give 99.7 au.
pub const FIG5_BIN_WIDTH_AU: f64 = 100.0;

/// Section 2: Poisson error bar σ = √n, with the Gehrels (1986)
/// approximation σ ≈ 1 + √(0.75 + n) "when n < 21".
pub fn count_sigma(n: usize) -> f64 {
    let n_f = n as f64;
    if n < 21 {
        1.0 + (0.75 + n_f).sqrt()
    } else {
        n_f.sqrt()
    }
}

/// Section 5: difference between two bins in units of "the σ-value at the
/// dip".
pub fn dip_significance(high: usize, dip: usize) -> f64 {
    (high as f64 - dip as f64) / count_sigma(dip)
}

/// Interquartile range, with quartiles linearly interpolated between order
/// statistics at rank (n − 1)p.
pub fn interquartile_range(values: &[f64]) -> f64 {
    let mut v = values.to_vec();
    v.sort_by(f64::total_cmp);
    let quantile = |p: f64| {
        let h = (v.len() - 1) as f64 * p;
        let lo = h.floor() as usize;
        let hi = (lo + 1).min(v.len() - 1);
        v[lo] + (h - lo as f64) * (v[hi] - v[lo])
    };
    quantile(0.75) - quantile(0.25)
}

/// Counts in `bins` equal bins of `width` starting at zero; values at or
/// beyond the last edge are dropped.
pub fn histogram(values: &[f64], width: f64, bins: usize) -> Vec<usize> {
    let mut h = vec![0; bins];
    for v in values {
        let k = (v / width).floor();
        if k >= 0.0 && (k as usize) < bins {
            h[k as usize] += 1;
        }
    }
    h
}

/// Comets with a < 1 000 au (Section 2).
pub fn short_axis_comets(comets: &[Comet]) -> Vec<&Comet> {
    comets.iter().filter(|c| c.a() < FIG1_MAX_A_AU).collect()
}

/// Comets with a > 150 au and e < 1 (Sections 3, 4).
pub fn long_axis_comets(comets: &[Comet]) -> Vec<&Comet> {
    comets.iter().filter(|c| c.a() > FIG5_MIN_A_AU).collect()
}

/// Fig. 1, top panel: both nodes of every a < 1 000 au comet, inside 6 au.
pub fn fig1_top_sample(comets: &[Comet]) -> Vec<f64> {
    short_axis_comets(comets)
        .iter()
        .flat_map(|c| {
            let (p, m) = c.nodes();
            [p, m]
        })
        .filter(|r| *r < FIG1_MAX_NODE_AU)
        .collect()
}

/// Fig. 1, bottom panel: for every a < 1 000 au comet the node closest to
/// Jupiter's orbit, inside 6 au.
pub fn fig1_bottom_sample(comets: &[Comet]) -> Vec<f64> {
    short_axis_comets(comets)
        .iter()
        .map(|c| c.node_closest_to(JUPITER_A_AU))
        .filter(|r| *r < FIG1_MAX_NODE_AU)
        .collect()
}

/// Fig. 5 as its text describes it: the node farthest from the Sun of each
/// ETNO and extreme Centaur kept by Section 4 (heliocentric elements) and of
/// each comet with a > 150 au and e < 1.
///
/// The paper's histogram holds 118 objects, so it applies a further cut it
/// does not state: this sample has several hundred, nearly all of the excess
/// being comets whose farthest node lies inside 100 au. Beyond 100 au the two
/// agree to within one object per bin.
pub fn fig5_sample(comets: &[Comet]) -> Vec<f64> {
    let farthest = |a: f64, e: f64, i_deg: f64, omega_deg: f64| {
        let (p, m) = nodal_distances(&elements(a, e, i_deg, omega_deg));
        p.max(m)
    };
    let etnos = TABLE1
        .iter()
        .filter(|r| kept_by_named_exclusions(r.name))
        .map(|r| farthest(r.a, r.e, r.i_deg, r.omega_deg));
    let centaurs = TABLE2
        .iter()
        .filter(|r| kept_by_named_exclusions(r.name))
        .map(|r| farthest(r.a, r.e, r.i_deg, r.omega_deg));
    let comet_nodes = long_axis_comets(comets)
        .into_iter()
        .map(Comet::farthest_node);
    etnos.chain(centaurs).chain(comet_nodes).collect()
}

/// Our Fig. 1 top panel in the paper's bins (the Freedman–Diaconis width of
/// its caption), so the two can be compared bar by bar.
pub fn fig1_top_bins(comets: &[Comet]) -> Vec<usize> {
    let width = freedman_diaconis_width(FIG1_TOP_CAPTION.iqr_au, FIG1_TOP_CAPTION.n);
    histogram(&fig1_top_sample(comets), width, FIG1_TOP_BINS.len())
}

/// Our Fig. 1 bottom panel in the paper's bins.
pub fn fig1_bottom_bins(comets: &[Comet]) -> Vec<usize> {
    let width = freedman_diaconis_width(FIG1_BOTTOM_CAPTION.iqr_au, FIG1_BOTTOM_CAPTION.n);
    histogram(&fig1_bottom_sample(comets), width, FIG1_BOTTOM_BINS.len())
}

/// Our Fig. 5 in the paper's bins.
pub fn fig5_bins(comets: &[Comet]) -> Vec<usize> {
    histogram(&fig5_sample(comets), FIG5_BIN_WIDTH_AU, FIG5_BINS.len())
}

/// The deepest dip between two peaks of a histogram.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dip {
    pub left_peak: usize,
    pub dip: usize,
    pub right_peak: usize,
}

impl Dip {
    /// The lower of the two peaks against the dip, in units of the dip's
    /// Poisson error.
    pub fn significance(&self) -> f64 {
        dip_significance(self.left_peak.min(self.right_peak), self.dip)
    }
}

/// The interior bin that lies deepest below the lower of the highest bin on
/// its left and the highest bin on its right.
///
/// Section 2 calls the bimodality of Fig. 1 "statistically significant
/// (> 8σ), if we consider the associated Poisson uncertainties" without
/// naming the bins compared. This is our reading: the dip between the two
/// peaks of the top panel against the lower peak.
pub fn deepest_dip(bins: &[usize]) -> Dip {
    (1..bins.len() - 1)
        .map(|k| Dip {
            left_peak: *bins[..k].iter().max().expect("bins left of the dip"),
            dip: bins[k],
            right_peak: *bins[k + 1..].iter().max().expect("bins right of the dip"),
        })
        .max_by_key(|d| d.left_peak.min(d.right_peak) as i64 - d.dip as i64)
        .expect("at least three bins")
}

/// Section 5: "the difference between the bin centred at 150 au and the one
/// at 250 au is over 4σ". From the published bars (31 and 12) it is 4.16σ.
pub fn fig5_first_dip_significance(bins: &[usize]) -> f64 {
    dip_significance(bins[1], bins[2])
}

/// Section 5: "the excess of the bin centred at 350 au with respect to the
/// one at 550 au is about 3.7σ". From the published bars (14 and 3): 3.75σ.
pub fn fig5_second_dip_significance(bins: &[usize]) -> f64 {
    dip_significance(bins[3], bins[5])
}
