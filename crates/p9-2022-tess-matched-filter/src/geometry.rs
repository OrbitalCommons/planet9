//! Public Sector 5 geometry, independently projected onto the detector.
//!
//! Compact MAST TESSCut WCS + JPL Horizons astrometric endpoints. No flux
//! images or catalogue are archived. See data/README.md for the exact query,
//! time selection and limitations. The paper does not publish its time mask;
//! we use first/last quality-zero frames, without tuning to Table 1.
use serde::{Deserialize, Serialize};

#[derive(Debug, Deserialize, Serialize)]
pub struct Geometry {
    pub target: String,
    pub epochs_jd_tt: [f64; 2],
    pub coordinates_deg: [[f64; 2]; 2],
    pub wcs_reference_deg: [f64; 2],
    pub wcs_matrix_deg_per_pixel: [[f64; 2]; 2],
    pub published_shift_px: [f64; 2],
    pub astropy_check_shift_px: [f64; 2],
}

pub fn archived_geometry() -> Vec<Geometry> {
    serde_json::from_str(include_str!("../data/sector5_geometry.json"))
        .expect("archived Sector 5 derived geometry")
}

/// FITS TAN projection. The reference pixel cancels in endpoint differences.
/// Return offsets in degrees on the tangent plane, not RA*cos(dec) angles.
pub fn tangent_plane_deg(reference: [f64; 2], position: [f64; 2]) -> [f64; 2] {
    let [ra0, dec0] = reference.map(f64::to_radians);
    let [ra, dec] = position.map(f64::to_radians);
    let dra = ra - ra0;
    let denominator = dec0.sin() * dec.sin() + dec0.cos() * dec.cos() * dra.cos();
    assert!(
        denominator > 0.0,
        "position outside forward tangent hemisphere"
    );
    [
        (dec.cos() * dra.sin() / denominator).to_degrees(),
        ((dec0.cos() * dec.sin() - dec0.sin() * dec.cos() * dra.cos()) / denominator).to_degrees(),
    ]
}

impl Geometry {
    /// Project both independent sky endpoints and invert the observed WCS.
    pub fn displacement_pixels(&self) -> [f64; 2] {
        let start = tangent_plane_deg(self.wcs_reference_deg, self.coordinates_deg[0]);
        let end = tangent_plane_deg(self.wcs_reference_deg, self.coordinates_deg[1]);
        let u = end[0] - start[0];
        let v = end[1] - start[1];
        let [[a, b], [c, d]] = self.wcs_matrix_deg_per_pixel;
        let determinant = a * d - b * c;
        assert!(determinant.abs() > 0.0);
        [
            (d * u - b * v) / determinant,
            (-c * u + a * v) / determinant,
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn tangent_projection_has_correct_origin_axes_and_ra_wrap() {
        assert_eq!(tangent_plane_deg([0.0, 0.0], [0.0, 0.0]), [0.0, 0.0]);
        let v = tangent_plane_deg([0.0, 0.0], [1.0, 0.0]);
        assert!((v[0] - 1_f64.to_radians().tan().to_degrees()).abs() < 1e-12);
        let wrap = tangent_plane_deg([359.0, 0.0], [0.0, 0.0]);
        assert!((wrap[0] - v[0]).abs() < 1e-12);
    }
    #[test]
    fn projected_tracks_match_independent_astropy_and_paper() {
        for g in archived_geometry() {
            for (axis, value) in g.displacement_pixels().iter().enumerate() {
                assert!((value - g.astropy_check_shift_px[axis]).abs() < 1e-7);
                // Published integer nominal endpoints; actual time mask absent.
                assert!(
                    (value - g.published_shift_px[axis]).abs() < 1.0,
                    "{} axis {axis}: {value}",
                    g.target
                );
            }
        }
    }
}
