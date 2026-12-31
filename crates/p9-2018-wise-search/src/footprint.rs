//! Actual published WISE tile selection, independently integrated on the sphere.
//! See data/README.md for source, flags and unreproduced sub-tile masks.
use p9_core::analysis::survey_footprint::{PolygonFootprint, SphericalPolygon};
use std::sync::LazyLock;

/// Meisner et al. §3.1: unWISE tiles have 2048 pixels at 2.75 arcsec/pixel.
pub const TILE_SIDE_DEG: f64 = 2048.0 * 2.75 / 3600.0;
pub const AREA_SAMPLES: usize = 1_000_000;
pub const PUBLISHED_SKY_FRACTION: f64 = 0.763;
pub const PUBLISHED_AREA_DEG2: f64 = 31_480.0;

/// Columns: coadd_id, equatorial J2000 RA/Dec degrees, selection flags.
/// Flags: 1 high ecliptic latitude, 2 dense background, 4 variable dust.
pub static TILES: LazyLock<Vec<(String, f64, f64, u8)>> = LazyLock::new(|| {
    serde_json::from_str(include_str!("../data/tiles.json")).expect("archived WISE tile metadata")
});

pub static FOOTPRINT: LazyLock<PolygonFootprint> = LazyLock::new(|| {
    PolygonFootprint::new(
        TILES
            .iter()
            .filter(|t| t.3 == 0)
            .map(|t| SphericalPolygon::tangent_rectangle(t.1, t.2, TILE_SIDE_DEG, TILE_SIDE_DEG))
            .collect(),
    )
});

pub static SKY_FRACTION: LazyLock<f64> =
    LazyLock::new(|| FOOTPRINT.coverage_fraction(AREA_SAMPLES));

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn actual_tile_union_converges_and_keeps_the_area_residual() {
        let coarse = FOOTPRINT.coverage_fraction(100_000);
        let fine = FOOTPRINT.coverage_fraction(400_000);
        assert!((coarse - fine).abs() < 0.0001);
        // Independent NumPy tangent projection + KD-tree, 1M sky directions.
        assert!((*SKY_FRACTION - 0.767651).abs() < 0.00002);
        assert!((*SKY_FRACTION - PUBLISHED_SKY_FRACTION).abs() > 0.004);
        assert!((*SKY_FRACTION - PUBLISHED_SKY_FRACTION).abs() < 0.005);
    }
    #[test]
    fn selected_centres_and_ecliptic_pole() {
        assert!(FOOTPRINT.contains(0.0, 0.0));
        assert!(!FOOTPRINT.contains(270.0, 66.56));
        assert_eq!(TILES.len(), 18240);
        assert_eq!(TILES.iter().filter(|t| t.3 == 0).count(), 13919);
    }
}
