//! Chance of many isotropic directions falling in one band of sky, when the
//! band may take any orientation (Sec. 4.1 and 4.2).
//!
//! For each random sample the best-filled band is found exactly, not on a
//! grid: a best band can always be moved until sample points sit on its edges,
//! so only the finitely many bands pinned by sample points need checking.

use nalgebra::Vector3;
use rand::rngs::StdRng;
use rand::SeedableRng;
use rand_distr::{Distribution, UnitSphere};
use rayon::prelude::*;
use std::f64::consts::{PI, TAU};

/// Shape of a band that is symmetric about a great circle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Band {
    /// Everything within `half_width` radians of the great circle. Covers
    /// `sin(half_width)` of the sky. Murray's "within 30 degrees".
    Zone { half_width: f64 },
    /// Everything within `half_width` radians of longitude of a meridian and
    /// of the one opposite, so the band narrows to points at two poles. Covers
    /// `2 half_width / pi` of the sky. Matese et al.'s galactic-longitude cut,
    /// `120 <= l <= 150` or `300 <= l <= 330`.
    Lune { half_width: f64 },
}

impl Band {
    pub fn sky_fraction(self) -> f64 {
        match self {
            Band::Zone { half_width } => half_width.sin(),
            Band::Lune { half_width } => 2.0 * half_width / PI,
        }
    }

    /// Largest number of `points` any orientation of the band can hold.
    pub fn max_count(self, points: &[Vector3<f64>]) -> usize {
        if points.len() < 3 {
            return points.len();
        }
        match self {
            Band::Zone { half_width } => max_in_zone(points, half_width.sin()),
            Band::Lune { half_width } => max_in_lune(points, 2.0 * half_width),
        }
    }
}

/// Zones pinned by two points: the pole `p` has `p.a = ±s` and `p.b = s`.
fn max_in_zone(points: &[Vector3<f64>], s: f64) -> usize {
    let mut best = 2;
    for (i, a) in points.iter().enumerate() {
        for (j, b) in points.iter().enumerate().skip(i + 1) {
            let c = a.dot(b);
            let cross = a.cross(b);
            let det = cross.norm_squared();
            for sign in [1.0, -1.0] {
                let (pa, pb) = (sign * s, s);
                let in_plane = (a * (pa - c * pb) + b * (pb - c * pa)) / det;
                let rest = 1.0 - in_plane.norm_squared();
                if rest < 0.0 {
                    continue;
                }
                let out = cross * (rest / det).sqrt();
                for p in [in_plane + out, in_plane - out] {
                    let n = points
                        .iter()
                        .enumerate()
                        .filter(|(k, x)| *k != i && *k != j && p.dot(x).abs() <= s)
                        .count();
                    best = best.max(n + 2);
                }
            }
        }
    }
    best
}

/// Lunes with two points on one bounding plane, which fixes its normal `n1`.
/// The other normal lies on a cone of half-angle `width` about `n1`; sweeping
/// around the cone, each remaining point enters and leaves at known angles.
fn max_in_lune(points: &[Vector3<f64>], width: f64) -> usize {
    let (sin_w, cos_w) = width.sin_cos();
    let mut best = 2;
    let mut events: Vec<(f64, i32)> = Vec::with_capacity(2 * points.len());
    for (i, a) in points.iter().enumerate() {
        for (j, b) in points.iter().enumerate().skip(i + 1) {
            let n1 = a.cross(b).normalize();
            let u = *a;
            let v = n1.cross(&u);
            events.clear();
            let mut inside = 0;
            for (k, x) in points.iter().enumerate() {
                if k == i || k == j {
                    continue;
                }
                // In the lune when n1.x and n2.x have opposite signs, with
                // n2.x = height + reach cos(phi - phase).
                let side = n1.dot(x).signum();
                let height = side * cos_w * n1.dot(x);
                let (xu, xv) = (side * u.dot(x), side * v.dot(x));
                let reach = sin_w * xu.hypot(xv);
                if height >= reach {
                    continue;
                }
                let half = PI - (-height / reach).acos();
                let centre = xv.atan2(xu) + PI;
                let start = (centre - half).rem_euclid(TAU);
                let end = (centre + half).rem_euclid(TAU);
                if start > end {
                    inside += 1;
                }
                events.push((start, 1));
                events.push((end, -1));
            }
            events.sort_unstable_by(|p, q| p.0.total_cmp(&q.0));
            let mut peak = inside;
            for (_, change) in &events {
                inside += change;
                peak = peak.max(inside);
            }
            best = best.max(peak as usize + 2);
        }
    }
    best
}

/// One of the paper's chance probabilities, under one reading of its band.
#[derive(Debug, Clone, Copy)]
pub struct BandCase {
    pub label: &'static str,
    pub band: Band,
    pub k: usize,
    pub n: usize,
    pub published: f64,
}

/// A sixth of the sky as a zone of even width.
pub const SIXTH_ZONE: Band = Band::Zone {
    half_width: 0.167_448_079_219_689_32,
};

/// A sixth of the sky as the longitude cut that defines Matese et al.'s band.
pub const SIXTH_LUNE: Band = Band::Lune {
    half_width: PI / 12.0,
};

/// The probabilities quoted in Sec. 4.1 and 4.2. The paper says only "any band
/// covering a sixth of the sky", so the Matese et al. cases appear for both
/// shapes.
pub const CASES: [BandCase; 8] = [
    BandCase {
        label: "Murray, within 30 deg",
        band: Band::Zone {
            half_width: PI / 6.0,
        },
        k: 13,
        n: 13,
        published: 6.0e-4,
    },
    BandCase {
        label: "Murray, within 45 deg",
        band: Band::Zone {
            half_width: PI / 4.0,
        },
        k: 14,
        n: 14,
        published: 0.044,
    },
    BandCase {
        label: "new comets, even width",
        band: SIXTH_ZONE,
        k: 33,
        n: 88,
        published: 1.4e-2,
    },
    BandCase {
        label: "less shower, even width",
        band: SIXTH_ZONE,
        k: 28,
        n: 83,
        published: 8.2e-2,
    },
    BandCase {
        label: "new, class 1A, even width",
        band: SIXTH_ZONE,
        k: 24,
        n: 51,
        published: 1.5e-3,
    },
    BandCase {
        label: "new comets, longitude cut",
        band: SIXTH_LUNE,
        k: 33,
        n: 88,
        published: 1.4e-2,
    },
    BandCase {
        label: "less shower, longitude cut",
        band: SIXTH_LUNE,
        k: 28,
        n: 83,
        published: 8.2e-2,
    },
    BandCase {
        label: "new, class 1A, longitude cut",
        band: SIXTH_LUNE,
        k: 24,
        n: 51,
        published: 1.5e-3,
    },
];

/// Monte Carlo estimate of a probability, with its binomial standard error.
#[derive(Debug, Clone, Copy)]
pub struct Estimate {
    pub p: f64,
    pub err: f64,
}

/// Chance that at least `k` of `n` isotropic points fit in the band at some
/// orientation.
pub fn chance(band: Band, k: usize, n: usize, trials: u64, seed: u64) -> Estimate {
    let hits = (0..trials)
        .into_par_iter()
        .filter(|t| {
            let mut rng = StdRng::seed_from_u64(seed.wrapping_mul(1_000_003).wrapping_add(*t));
            let points: Vec<Vector3<f64>> = (0..n)
                .map(|_| Vector3::from(UnitSphere.sample(&mut rng)))
                .collect();
            band.max_count(&points) >= k
        })
        .count();
    let p = hits as f64 / trials as f64;
    Estimate {
        p,
        err: (p * (1.0 - p) / trials as f64).sqrt(),
    }
}

/// Smallest half-width (radians) of a zone about any great circle that holds
/// every point.
pub fn narrowest_zone(points: &[Vector3<f64>]) -> f64 {
    let (mut lo, mut hi) = (0.0, PI / 2.0);
    for _ in 0..50 {
        let half_width = 0.5 * (lo + hi);
        if (Band::Zone { half_width }).max_count(points) == points.len() {
            hi = half_width;
        } else {
            lo = half_width;
        }
    }
    hi
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(n: usize, seed: u64) -> Vec<Vector3<f64>> {
        let mut rng = StdRng::seed_from_u64(seed);
        (0..n)
            .map(|_| Vector3::from(UnitSphere.sample(&mut rng)))
            .collect()
    }

    /// Random orientations can approach but never beat the exact search.
    #[test]
    fn exact_search_bounds_random_orientations() {
        let half_width = 15f64.to_radians();
        let zone_s = (1.0f64 / 6.0).asin();
        for seed in 0..5 {
            let points = sample(24, seed);
            let axes = sample(200_000, 100 + seed);
            let (mut zone, mut lune) = (0, 0);
            for pair in axes.chunks(2) {
                let pole = pair[0];
                let u = pole.cross(&pair[1]).normalize();
                let v = pole.cross(&u);
                zone = zone.max(
                    points
                        .iter()
                        .filter(|x| pole.dot(x).abs() <= zone_s.sin())
                        .count(),
                );
                lune = lune.max(
                    points
                        .iter()
                        .filter(|x| (v.dot(x) / u.dot(x)).atan().abs() <= half_width)
                        .count(),
                );
            }
            let best_zone = Band::Zone { half_width: zone_s }.max_count(&points);
            let best_lune = Band::Lune { half_width }.max_count(&points);
            assert!(best_zone >= zone && best_zone <= zone + 1);
            assert!(best_lune >= lune && best_lune <= lune + 1);
        }
    }
}
