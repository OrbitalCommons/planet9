//! Clustering statistics for the Sheppard & Trujillo (2016) extreme TNOs.
//!
//! New discoveries and the contemporaneous Table 3, q>35 AU subset.
//! The pooled unimodal varpi test is not the paper's bimodal significance.

use crate::sample::clustering_sample;
use p9_core::analysis::circular::{
    circular_mean, circular_std, mean_resultant_length, rayleigh_p_value, wrap_to_pi,
};
use p9_core::constants::{DEG2RAD, RAD2DEG};
use p9_core::data::etno::Etno;
use p9_core::units::{degrees, Angle};

use crate::discoveries::{clustering_subset, SHEPPARD_2016_DISCOVERIES};

/// Circular-statistics summary of one angular sample.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ClusterStats {
    /// Number of objects.
    pub n: usize,
    /// Circular mean (degrees, [0, 360)). `None` if the resultant vanishes.
    pub mean_deg: Option<f64>,
    /// Mean resultant length R̄ ∈ [0, 1].
    pub r_bar: f64,
    /// Circular standard deviation (degrees).
    pub std_deg: f64,
    /// Rayleigh test p-value (vs uniformity, small-n corrected).
    pub rayleigh_p: f64,
}

impl ClusterStats {
    /// Circular mean as a dimension-checked [`Angle`]. `None` when the
    /// resultant vanishes (mirrors [`ClusterStats::mean_deg`]).
    pub fn mean(&self) -> Option<Angle> {
        self.mean_deg.map(degrees)
    }

    /// Circular standard deviation as a dimension-checked [`Angle`].
    pub fn std(&self) -> Angle {
        degrees(self.std_deg)
    }
}

/// Compute the circular summary of a set of angles given in radians.
pub fn summarize(angles: &[f64]) -> ClusterStats {
    ClusterStats {
        n: angles.len(),
        mean_deg: circular_mean(angles).map(|m| m * RAD2DEG),
        r_bar: mean_resultant_length(angles),
        std_deg: circular_std(angles) * RAD2DEG,
        rayleigh_p: rayleigh_p_value(angles),
    }
}

/// Arguments of perihelion ω (radians) of a slice of objects.
pub fn arguments_of_perihelion(objs: &[Etno]) -> Vec<f64> {
    objs.iter().map(|o| o.omega_deg * DEG2RAD).collect()
}

/// Longitudes of perihelion ϖ = ω + Ω (radians) of a slice of objects.
pub fn longitudes_of_perihelion(objs: &[Etno]) -> Vec<f64> {
    objs.iter().map(|o| o.longitude_of_perihelion()).collect()
}

/// Signed separation in longitude of perihelion of one object from a reference
/// mean direction (degrees, in (−180, 180]). Used to flag anti-aligned bodies.
pub fn varpi_separation_deg(obj: &Etno, mean_varpi_rad: f64) -> f64 {
    wrap_to_pi(obj.longitude_of_perihelion() - mean_varpi_rad) * RAD2DEG
}

/// The four headline clustering summaries requested by the reproduction:
///   - ω and ϖ for the new objects alone, and
///   - ω and ϖ for the Table 3 q>35 AU sample.
#[derive(Debug, Clone, Copy)]
pub struct Headline {
    /// ω stats for the new objects in the paper's clustering sample
    /// (a > 150 AU, q > 35 AU; here 2014 SR349 and 2013 FT28).
    pub omega_new_subset: ClusterStats,
    /// ω stats for all six new objects.
    pub omega_new_all: ClusterStats,
    /// ϖ stats for all six new objects.
    pub varpi_new_all: ClusterStats,
    /// ω stats for the combined sample.
    pub omega_combined: ClusterStats,
    /// ϖ stats for the combined sample.
    pub varpi_combined: ClusterStats,
}

/// Compute every headline statistic from the encoded elements.
pub fn headline() -> Headline {
    let subset = clustering_subset();
    let combined = clustering_sample();
    Headline {
        omega_new_subset: summarize(&arguments_of_perihelion(&subset)),
        omega_new_all: summarize(&arguments_of_perihelion(&SHEPPARD_2016_DISCOVERIES)),
        varpi_new_all: summarize(&longitudes_of_perihelion(&SHEPPARD_2016_DISCOVERIES)),
        omega_combined: summarize(
            &combined
                .iter()
                .map(|o| o.omega_deg.to_radians())
                .collect::<Vec<_>>(),
        ),
        varpi_combined: summarize(
            &combined
                .iter()
                .map(|o| (o.omega_deg + o.node_deg).to_radians())
                .collect::<Vec<_>>(),
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::discoveries::{clustering_subset, published, ANTI_ALIGNED_NAME};
    use crate::discoveries::{CLUSTERING_SUBSET_NEW_NAMES, OUTER_OORT_NAME};
    use approx::assert_relative_eq;

    #[test]
    fn clustering_subset_membership_matches_label() {
        let names: Vec<&str> = clustering_subset().iter().map(|o| o.name).collect();
        assert_eq!(names.len(), CLUSTERING_SUBSET_NEW_NAMES.len());
        for n in CLUSTERING_SUBSET_NEW_NAMES {
            assert!(names.contains(&n), "missing clustering-subset object {n}");
        }
        // The outer Oort cloud body is excluded even though its q > 35 AU.
        assert!(!names.contains(&OUTER_OORT_NAME));
    }

    #[test]
    fn typed_cluster_stats_accessors_match_f64() {
        let stats = headline().omega_combined;
        assert_relative_eq!(
            (stats.std() / degrees(1.0)).value,
            stats.std_deg,
            max_relative = 1e-12
        );
        assert_relative_eq!(
            (stats.mean().unwrap() / degrees(1.0)).value,
            stats.mean_deg.unwrap(),
            max_relative = 1e-12
        );
    }

    #[test]
    fn discoveries_perihelia_are_beyond_neptune() {
        for o in &SHEPPARD_2016_DISCOVERIES {
            assert!(
                o.perihelion() > 30.0,
                "{}: q = {:.1}",
                o.name,
                o.perihelion()
            );
        }
    }

    #[test]
    fn combined_omega_clusters_near_published_340() {
        // Headline reproduction: with the new high-q objects folded in, the
        // combined sample's argument-of-perihelion clusters near the published
        // ~340°, well within the stated spread.
        let h = headline();
        let stats = h.omega_combined;
        assert_eq!(stats.n, 14);
        assert!(
            stats.r_bar > 0.3,
            "combined ω R̄ = {:.3} (want elevated)",
            stats.r_bar
        );
        let mean = stats.mean_deg.expect("combined ω has a defined mean");
        let sep = (wrap_to_pi((mean - published::CLUSTERED_OMEGA_DEG) * DEG2RAD) * RAD2DEG).abs();
        assert!(
            sep < published::CLUSTERED_OMEGA_SPREAD_DEG,
            "combined ω mean {mean:.1}° is {sep:.1}° from published {}° (spread {}°)",
            published::CLUSTERED_OMEGA_DEG,
            published::CLUSTERED_OMEGA_SPREAD_DEG
        );
    }

    #[test]
    fn new_subset_object_sits_near_340() {
        // 2014 SR349 (the aligned new clustering-sample object) is within a
        // few degrees of the published 340° center; 2013 FT28 is the
        // anti-aligned one (~180° off in ϖ).
        let sr349 = SHEPPARD_2016_DISCOVERIES
            .iter()
            .find(|o| o.name == "2014 SR349")
            .unwrap();
        assert_relative_eq!(sr349.omega_deg, 341.3, epsilon = 1e-9);
        let sep = (wrap_to_pi((sr349.omega_deg - published::CLUSTERED_OMEGA_DEG) * DEG2RAD)
            * RAD2DEG)
            .abs();
        assert!(sep < 5.0, "2014 SR349 ω is {sep:.1}° from 340°");
    }

    #[test]
    fn pooled_varpi_is_not_a_significant_unimodal_detection() {
        // Table 3, q>35: the old duplicated mixture gave p=0.0477.
        // The correct sample misses that claim; do not widen a passing gate.
        // This is distinct from the paper's bimodal/correlated-angle test.
        let stats = headline().varpi_combined;
        assert_eq!(stats.n, 14);
        assert!(stats.rayleigh_p > 0.05);
        assert_relative_eq!(stats.rayleigh_p, 0.312881145455, epsilon = 1e-9);
    }

    #[test]
    fn anti_aligned_object_is_opposite_the_mean() {
        // 2013 FT28 sits ~180° from the combined ϖ mean direction.
        let combined = clustering_sample();
        let mean_varpi = circular_mean(
            &combined
                .iter()
                .map(|o| (o.omega_deg + o.node_deg).to_radians())
                .collect::<Vec<_>>(),
        )
        .expect("combined ϖ has a mean direction");
        let ft28 = SHEPPARD_2016_DISCOVERIES
            .iter()
            .find(|o| o.name == ANTI_ALIGNED_NAME)
            .unwrap();
        let sep = varpi_separation_deg(ft28, mean_varpi).abs();
        assert!(
            sep > 120.0,
            "{ANTI_ALIGNED_NAME} is only {sep:.1}° from the mean ϖ (expected ~180°)"
        );
    }

    #[test]
    fn table3_membership_is_unique_and_uses_printed_q() {
        let selected = clustering_sample();
        assert_eq!(selected.len(), 14);
        let names: std::collections::HashSet<_> = selected.iter().map(|o| o.name).collect();
        assert_eq!(names.len(), selected.len());
        assert!(names.contains("2013 GP136"));
        assert!(!names.contains("2013 UH15")); // printed q=35, strict cut
        assert!(!names.contains("2014 FE72")); // outer Oort, not Table 3
        assert!(!names.contains("2013 SY99")); // discovered after this paper
    }

    #[test]
    fn computed_table3_statistics_match_independent_trigonometric_sum() {
        // Independently summed printed Table 3 angles (14 objects).
        // Supersedes 16-entry mixture: omega 344.40/R=.4501/p=.0365;
        // varpi 41.80/R=.4324/p=.0477, which double-counted FT28/SR349.
        let h = headline();
        assert_relative_eq!(
            h.omega_combined.mean_deg.unwrap(),
            345.1939660073,
            epsilon = 1e-8
        );
        assert_relative_eq!(h.omega_combined.r_bar, 0.783541728455, epsilon = 1e-10);
        assert_relative_eq!(
            h.varpi_combined.mean_deg.unwrap(),
            26.8244236834,
            epsilon = 1e-8
        );
        assert_relative_eq!(h.varpi_combined.r_bar, 0.290307715290, epsilon = 1e-10);
        assert_eq!(h.omega_new_subset.n, 2);
        assert_relative_eq!(h.omega_new_subset.r_bar, 0.8708, epsilon = 1e-3);
    }

    #[test]
    fn summary_fields_are_self_consistent() {
        let h = headline();
        // circular_std should be finite and positive for a clustered set.
        assert!(h.varpi_combined.std_deg.is_finite());
        assert!(h.varpi_combined.std_deg > 0.0);
        // Rayleigh p is a probability.
        for s in [
            h.omega_new_subset,
            h.omega_new_all,
            h.varpi_new_all,
            h.omega_combined,
            h.varpi_combined,
        ] {
            assert!((0.0..=1.0).contains(&s.rayleigh_p));
            assert!((0.0..=1.0).contains(&s.r_bar));
        }
    }
}
