//! Sky density of occultable Gaia stars.
//!
//! Section 3.3 uses a mean law for the ecliptic, n_G(<m) = 3500 ×
//! 10^(0.3 (m − 18)) deg⁻², which "does not count as useful those Gaia
//! stars in crowded low-Galactic-latitude regions". Section 4.1 instead
//! builds "a pixelized sky map of the local stellar density ... from the
//! Gaia DR3 catalog", which the paper does not publish.
//!
//! [`Stars::GaiaDr3`] is such a map, rebuilt from the Gaia archive: counts
//! of a 1% random sample of `gaiadr3.gaia_source` in 5° × 5° ecliptic
//! cells within 45° of the ecliptic and in one-magnitude bins (the query
//! is in the header of `data/gaia_dr3_ecliptic_counts.csv`). Within 10° of
//! the ecliptic it averages 8300 deg⁻² brighter than G = 18, with a median
//! of 1900 and a peak of 1.0e5 where the ecliptic crosses the Galactic
//! bulge: the paper's 3500 is what is left when the crossings are set
//! aside. The paper's map was also binned in colour, which only matters
//! for the stellar angular diameters that it finds unimportant.

use crate::array::gaia_density_deg2;
use crate::reference::GAIA_SLOPE;
use nalgebra::Vector3;
use std::sync::OnceLock;

const CELL_DEG: f64 = 5.0;
const N_LON: usize = 72;
const N_LAT: usize = 18;
const LAT_MIN_DEG: f64 = -45.0;
/// Magnitudes at which the cumulative counts are tabulated.
const N_MAG: usize = 10;
const MAG_FIRST: f64 = 12.0;

/// Which stellar density the survey simulation uses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stars {
    /// The mean law of Section 3.3, the same everywhere.
    MeanLaw,
    /// The Gaia DR3 counts in the direction observed.
    GaiaDr3,
}

/// log10 of the cumulative counts per square degree, one row per cell.
fn map() -> &'static Vec<[f64; N_MAG]> {
    static MAP: OnceLock<Vec<[f64; N_MAG]>> = OnceLock::new();
    MAP.get_or_init(|| {
        let mut cells = vec![[0.0; N_MAG]; N_LON * N_LAT];
        for line in include_str!("../data/gaia_dr3_ecliptic_counts.csv").lines() {
            if line.starts_with('#') {
                continue;
            }
            let mut fields = line.split(',');
            let mut index = || -> usize {
                fields
                    .next()
                    .and_then(|f| f.parse().ok())
                    .expect("cell index")
            };
            let (lat, lon) = (index(), index());
            for (slot, field) in cells[lat * N_LON + lon].iter_mut().zip(fields) {
                let count: f64 = field.parse().expect("star count");
                // An empty bright bin in a sparse cell: half a star in the
                // sample keeps the logarithm finite.
                *slot = count.max(0.05).log10();
            }
        }
        cells
    })
}

impl Stars {
    /// Index of the map cell containing an ecliptic direction (clamped to
    /// the 45° band).
    pub fn cell(direction: &Vector3<f64>) -> usize {
        let lon = direction
            .y
            .atan2(direction.x)
            .to_degrees()
            .rem_euclid(360.0);
        let lat = (direction.z / direction.norm()).asin().to_degrees();
        let i_lon = ((lon / CELL_DEG) as usize).min(N_LON - 1);
        let i_lat = (((lat - LAT_MIN_DEG) / CELL_DEG).max(0.0) as usize).min(N_LAT - 1);
        i_lat * N_LON + i_lon
    }

    /// Stars per square degree brighter than `m_g` in map cell `cell`.
    pub fn density_deg2(self, cell: usize, m_g: f64) -> f64 {
        match self {
            Stars::MeanLaw => gaia_density_deg2(m_g),
            Stars::GaiaDr3 => {
                let logs = &map()[cell];
                let x = m_g - MAG_FIRST;
                if x <= 0.0 {
                    return 10.0_f64.powf(logs[0] + GAIA_SLOPE * x);
                }
                let i = (x as usize).min(N_MAG - 2);
                let u = x - i as f64;
                10.0_f64.powf((1.0 - u) * logs[i] + u * logs[i + 1])
            }
        }
    }

    /// Magnitude of a star drawn from those brighter than `m_cap` in
    /// `cell`, for a uniform deviate `u`.
    pub fn draw_magnitude(self, cell: usize, m_cap: f64, u: f64) -> f64 {
        match self {
            Stars::MeanLaw => m_cap + u.log10() / GAIA_SLOPE,
            Stars::GaiaDr3 => {
                let target = (u * self.density_deg2(cell, m_cap)).max(1.0e-300).log10();
                let logs = &map()[cell];
                if target <= logs[0] {
                    return MAG_FIRST + (target - logs[0]) / GAIA_SLOPE;
                }
                let i = (0..N_MAG - 2)
                    .find(|i| target <= logs[i + 1])
                    .unwrap_or(N_MAG - 2);
                let rise = (logs[i + 1] - logs[i]).max(1.0e-9);
                (MAG_FIRST + i as f64 + (target - logs[i]) / rise).min(m_cap)
            }
        }
    }

    /// Mean density brighter than `m_g` within `half_width_deg` of the
    /// ecliptic (deg⁻²), weighted by area.
    pub fn ecliptic_mean_deg2(self, m_g: f64, half_width_deg: f64) -> f64 {
        let (mut sum, mut area) = (0.0, 0.0);
        for i_lat in 0..N_LAT {
            let south = LAT_MIN_DEG + CELL_DEG * i_lat as f64;
            if south < -half_width_deg - 1.0e-9 || south + CELL_DEG > half_width_deg + 1.0e-9 {
                continue;
            }
            let band = (south + CELL_DEG).to_radians().sin() - south.to_radians().sin();
            for i_lon in 0..N_LON {
                sum += band * self.density_deg2(i_lat * N_LON + i_lon, m_g);
                area += band;
            }
        }
        sum / area
    }
}
