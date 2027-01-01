//! Brown (2017) sample membership from Section IV / Figures 1–2.
//! The canonical core table carries the source and reference-element caveats.

use p9_core::constants::DEG2RAD;
use p9_core::data::etno::{Etno, BROWN_2017_SAMPLE};

/// Paper sample semimajor-axis cut (AU); no CR105 exception.
pub const SAMPLE_A_MIN_AU: f64 = 230.0;

/// The 10 KBOs used in the paper's primary analysis (Brown 2017, Section IV).
pub fn paper_sample_a230() -> Vec<Etno> {
    BROWN_2017_SAMPLE.to_vec()
}

/// Extract longitude of perihelion ϖ = ω + Ω for each KBO (in radians).
pub fn longitudes_of_perihelion(kbos: &[Etno]) -> Vec<f64> {
    kbos.iter().map(|k| k.longitude_of_perihelion()).collect()
}

/// Extract arguments of perihelion ω for each KBO (in radians).
pub fn arguments_of_perihelion(kbos: &[Etno]) -> Vec<f64> {
    kbos.iter().map(|k| k.omega_deg * DEG2RAD).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use p9_core::analysis::circular::mean_resultant_length;

    #[test]
    fn test_sample_size() {
        let kbos = paper_sample_a230();
        assert_eq!(kbos.len(), 10);
    }

    #[test]
    fn test_all_distant() {
        for kbo in &paper_sample_a230() {
            assert!(kbo.a > SAMPLE_A_MIN_AU, "{}: a={}", kbo.name, kbo.a);
        }
    }

    #[test]
    fn test_all_eccentric() {
        for kbo in &paper_sample_a230() {
            assert!(
                kbo.e > 0.6,
                "{} has e = {:.2} (expected > 0.6)",
                kbo.name,
                kbo.e
            );
        }
    }

    #[test]
    fn test_varpi_clustering() {
        let kbos = paper_sample_a230();
        let varpis = longitudes_of_perihelion(&kbos);
        let r_bar = mean_resultant_length(&varpis);
        assert!(
            r_bar > 0.3,
            "R̄ = {:.3} should indicate clustering (> 0.3)",
            r_bar
        );
    }
}
