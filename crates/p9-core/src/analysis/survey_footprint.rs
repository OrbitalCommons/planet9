//! Data-driven unions of small convex spherical survey polygons.
//!
//! Vertices are celestial longitude/latitude in a caller-declared frame.
//! Great-circle edges correctly cross RA=0 and surround poles. Overlapping
//! exposures count only once. This layer encodes geometry, not a survey's
//! cadence, magnitude completeness, masks, or object-linking efficiency.
use nalgebra::Vector3;

fn vector(lon_deg: f64, lat_deg: f64) -> Vector3<f64> {
    let (lon, lat) = (lon_deg.to_radians(), lat_deg.to_radians());
    Vector3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin())
}

#[derive(Clone, Debug)]
pub struct SphericalPolygon {
    normals: Vec<Vector3<f64>>,
    min_lat_deg: f64,
    max_lat_deg: f64,
}

impl SphericalPolygon {
    /// Convex vertices ordered around a polygon smaller than a hemisphere.
    pub fn new(vertices_deg: &[[f64; 2]]) -> Self {
        assert!(vertices_deg.len() >= 3);
        assert!(vertices_deg
            .iter()
            .all(|v| v[0].is_finite() && v[1].is_finite() && v[1].abs() <= 90.0));
        let vertices: Vec<_> = vertices_deg.iter().map(|v| vector(v[0], v[1])).collect();
        let centre = vertices.iter().copied().sum::<Vector3<f64>>().normalize();
        let mut normals = Vec::with_capacity(vertices.len());
        for i in 0..vertices.len() {
            let mut normal = vertices[i]
                .cross(&vertices[(i + 1) % vertices.len()])
                .normalize();
            assert!(
                normal.iter().all(|v| v.is_finite()),
                "degenerate polygon edge"
            );
            if normal.dot(&centre) < 0.0 {
                normal = -normal;
            }
            assert!(
                vertices.iter().all(|v| normal.dot(v) >= -1e-12),
                "nonconvex polygon"
            );
            normals.push(normal);
        }
        let radius = vertices
            .iter()
            .map(|v| centre.dot(v).clamp(-1.0, 1.0).acos())
            .fold(0.0, f64::max);
        assert!(
            radius < std::f64::consts::FRAC_PI_2,
            "polygon exceeds tangent hemisphere"
        );
        let latitude = centre.z.asin().to_degrees();
        Self {
            normals,
            min_lat_deg: (latitude - radius.to_degrees()).max(-90.0),
            max_lat_deg: (latitude + radius.to_degrees()).min(90.0),
        }
    }

    /// A north/east-aligned TAN detector rectangle. Width and height are full
    /// tangent-plane extents in degrees (pixels times WCS plate scale), not
    /// spherical arc lengths; finite detector-plane edges are great circles.
    pub fn tangent_rectangle(lon: f64, lat: f64, width: f64, height: f64) -> Self {
        assert!(width > 0.0 && height > 0.0 && width < 180.0 && height < 180.0);
        let centre = vector(lon, lat);
        let (a, d) = (lon.to_radians(), lat.to_radians());
        let east = Vector3::new(-a.sin(), a.cos(), 0.0);
        let north = Vector3::new(-d.sin() * a.cos(), -d.sin() * a.sin(), d.cos());
        let x = width.to_radians() / 2.0;
        let y = height.to_radians() / 2.0;
        let corners: Vec<_> = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
            .iter()
            .map(|&(sx, sy)| {
                let p = (centre + sx * x * east + sy * y * north).normalize();
                [p.y.atan2(p.x).to_degrees(), p.z.asin().to_degrees()]
            })
            .collect();
        Self::new(&corners)
    }

    /// Test a direction in the polygon coordinate frame; any positive vector
    /// length is valid. This permits rotating a sky direction into a detector
    /// frame without converting it back to longitude/latitude.
    pub fn contains_vector(&self, point: &Vector3<f64>) -> bool {
        self.normals.iter().all(|n| n.dot(point) >= -1e-14)
    }

    pub fn contains(&self, lon: f64, lat: f64) -> bool {
        self.contains_vector(&vector(lon, lat))
    }
}

#[derive(Clone, Debug)]
pub struct PolygonFootprint {
    polygons: Vec<SphericalPolygon>,
    latitude_bins: Vec<Vec<usize>>,
}

fn latitude_bin(lat: f64) -> usize {
    ((lat + 90.0).floor() as usize).min(179)
}

impl PolygonFootprint {
    pub fn new(polygons: Vec<SphericalPolygon>) -> Self {
        let mut latitude_bins = vec![Vec::new(); 180];
        for (index, poly) in polygons.iter().enumerate() {
            for bin in
                &mut latitude_bins[latitude_bin(poly.min_lat_deg)..=latitude_bin(poly.max_lat_deg)]
            {
                bin.push(index);
            }
        }
        Self {
            polygons,
            latitude_bins,
        }
    }

    pub fn contains(&self, lon: f64, lat: f64) -> bool {
        assert!(lon.is_finite() && lat.is_finite() && lat.abs() <= 90.0);
        self.contains_vector(&vector(lon, lat), lat)
    }

    fn contains_vector(&self, point: &Vector3<f64>, lat: f64) -> bool {
        self.latitude_bins[latitude_bin(lat)]
            .iter()
            .any(|&i| self.polygons[i].contains_vector(point))
    }

    /// Deterministic equal-area Fibonacci quadrature. Caller checks convergence
    /// by increasing samples; this is not an IID Monte Carlo error estimate.
    pub fn coverage_fraction(&self, samples: usize) -> f64 {
        assert!(samples > 0);
        let mut hits = 0;
        let angle = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
        for i in 0..samples {
            let z = 1.0 - 2.0 * (i as f64 + 0.5) / samples as f64;
            let phi = (i as f64 + 0.5) * angle;
            let r = (1.0 - z * z).sqrt();
            let p = Vector3::new(r * phi.cos(), r * phi.sin(), z);
            if self.contains_vector(&p, z.asin().to_degrees()) {
                hits += 1;
            }
        }
        hits as f64 / samples as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn seam_and_pole_are_inside_real_polygons() {
        let seam = SphericalPolygon::tangent_rectangle(359.0, 0.0, 4.0, 4.0);
        assert!(seam.contains(0.0, 0.0));
        assert!(!seam.contains(3.0, 0.0));
        let polar = SphericalPolygon::tangent_rectangle(0.0, 89.0, 4.0, 4.0);
        assert!(polar.contains(120.0, 90.0));
        assert!(!polar.contains(180.0, 85.0));
    }
    #[test]
    fn duplicate_exposures_do_not_double_area_and_cube_faces_cover_sky() {
        // Tangent coordinates +/-1 form one cube face, exactly 1/6 sphere.
        let cube_width = 2.0_f64.to_degrees();
        let face = SphericalPolygon::tangent_rectangle(0.0, 0.0, cube_width, cube_width);
        let single = PolygonFootprint::new(vec![face.clone()]);
        let duplicate = PolygonFootprint::new(vec![face.clone(), face]);
        let a = single.coverage_fraction(30000);
        assert!((a - 1.0 / 6.0).abs() < 0.0005);
        assert_eq!(a, duplicate.coverage_fraction(30000));
        let faces = [
            (0.0, 0.0),
            (90.0, 0.0),
            (180.0, 0.0),
            (270.0, 0.0),
            (0.0, 90.0),
            (0.0, -90.0),
        ]
        .into_iter()
        .map(|(a, d)| SphericalPolygon::tangent_rectangle(a, d, cube_width, cube_width))
        .collect();
        assert_eq!(PolygonFootprint::new(faces).coverage_fraction(30000), 1.0);
    }
}
