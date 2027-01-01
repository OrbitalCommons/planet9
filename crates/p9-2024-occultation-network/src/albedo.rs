//! Main-belt visible albedo from Murray (2023), DOI 10.5281/zenodo.7796841.
//!
//! The catalogue supplies predicted log10(pV) and intrinsic belt scatter.
//! The archived CDF mixes those conditional distributions in coarse proper
//! (a, e, sin i) cells. Synthetic osculating elements select the cell; this
//! is an explicit approximation, not the paper's unavailable MPC sample.
//! See `data/albedo-source.md` and `tools/albedo_table.py` for provenance.

use std::sync::OnceLock;

/// Main-belt albedo prescription. The fixed value preserves the old control.
#[derive(Debug, Clone, Copy)]
pub enum Albedo {
    Fixed(f64),
    Murray2023,
}

struct Cell {
    cdf: Vec<f64>,
    count: usize,
}

fn cells() -> &'static Vec<Cell> {
    static CELLS: OnceLock<Vec<Cell>> = OnceLock::new();
    CELLS.get_or_init(|| {
        include_str!("../data/murray_albedo_cdf.csv")
            .lines()
            .filter(|line| !line.starts_with('#'))
            .enumerate()
            .map(|(index, line)| {
                let mut fields = line.split(',');
                for expected in [index / 9, index / 3 % 3, index % 3] {
                    assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), expected);
                }
                let count = fields.next().unwrap().parse().unwrap();
                let cdf: Vec<f64> = fields.map(|s| s.parse().unwrap()).collect();
                assert_eq!(cdf.len(), 257);
                assert_eq!(cdf[0], 0.0);
                assert_eq!(cdf[256], 1.0);
                assert!(cdf.windows(2).all(|w| w[0] <= w[1]));
                Cell { cdf, count }
            })
            .collect()
    })
}

/// Catalogue entries retained within the synthetic orbit support.
pub fn catalogue_count() -> usize {
    cells().iter().map(|cell| cell.count).sum()
}

impl Albedo {
    /// Inverse-CDF draw at a supplied uniform quantile, for the initial
    /// synthetic orbit. No survey-output calibration enters the table.
    pub fn quantile(self, a: f64, e: f64, sin_i: f64, u: f64) -> f64 {
        assert!((0.0..=1.0).contains(&u));
        if let Self::Fixed(value) = self {
            assert!(value > 0.0 && value <= 1.0);
            return value;
        }
        assert!((2.1..3.3).contains(&a));
        assert!((0.0..0.35).contains(&e));
        assert!((0.0..0.5 + 1e-12).contains(&sin_i));
        let ai = usize::from(a >= 2.5) + usize::from(a >= 2.82);
        let ei = usize::from(e >= 0.1) + usize::from(e >= 0.2);
        let ii = usize::from(sin_i >= 5_f64.to_radians().sin())
            + usize::from(sin_i >= 15_f64.to_radians().sin());
        let cdf = &cells()[9 * ai + 3 * ei + ii].cdf;
        let upper = cdf.partition_point(|p| *p <= u).clamp(1, 256);
        let lower = upper - 1;
        let width = cdf[upper] - cdf[lower];
        let f = if width > 0.0 {
            (u - cdf[lower]) / width
        } else {
            0.0
        };
        10_f64.powf(-6.0 + (lower as f64 + f) * 6.0 / 256.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn catalogue_cdf_is_physical_and_ordered() {
        assert_eq!(cells().len(), 27);
        assert!(catalogue_count() > 500_000);
        for a in [2.3, 2.65, 3.0] {
            for e in [0.05, 0.15, 0.25] {
                for sin_i in [0.03, 0.15, 0.35] {
                    let mut previous = 0.0;
                    for k in 0..=1000 {
                        let p = Albedo::Murray2023.quantile(a, e, sin_i, k as f64 / 1000.0);
                        assert!(p > 0.0 && p <= 1.0 && p >= previous);
                        previous = p;
                    }
                }
            }
        }
    }

    #[test]
    fn source_distribution_retains_dark_outer_belt() {
        let inner = Albedo::Murray2023.quantile(2.3, 0.15, 0.15, 0.5);
        let outer = Albedo::Murray2023.quantile(3.0, 0.15, 0.15, 0.5);
        assert!(outer < inner, "inner={inner}, outer={outer}");
        assert_eq!(Albedo::Fixed(0.1).quantile(2.3, 0.1, 0.1, 0.7), 0.1);
    }
}
