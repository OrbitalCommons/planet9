//! Five independent directions used to parameterize a distant mass's tidal field.
//!
//! Gomes et al. (arXiv:2212.09594), Table 1; also used by the occultation
//! network forecast. Coordinates are ecliptic, and ordering fixes the five
//! mass columns of the consumers' Fisher matrices.

use nalgebra::Vector3;

/// Unit vectors toward the five canonical Planet X masses, in Table 1 order.
pub fn canonical_directions() -> [Vector3<f64>; 5] {
    let s = 1.0 / 3.0_f64.sqrt();
    [
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
        Vector3::new(s, s, -s),
        Vector3::new(s, -s, s),
        Vector3::new(-s, s, s),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use nalgebra::SMatrix;

    #[test]
    fn unit_directions_span_the_trace_free_tidal_tensor() {
        let directions = canonical_directions();
        for n in directions {
            assert!((n.norm() - 1.0).abs() < 1e-15);
        }
        // Five independent entries of 3 n n^T - I; zz follows from zero trace.
        let basis = SMatrix::<f64, 5, 5>::from_fn(|row, col| {
            let n = directions[col];
            [
                3.0 * n.x * n.x - 1.0,
                3.0 * n.y * n.y - 1.0,
                3.0 * n.x * n.y,
                3.0 * n.x * n.z,
                3.0 * n.y * n.z,
            ][row]
        });
        assert!(basis.determinant().abs() > 1.0);
    }
}
