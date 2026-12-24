//! Mutual nodal distance between two confocal Keplerian orbits, Appendix A,
//! Eqs. (A.1)–(A.3) of the paper (after Saillenfest et al. 2017, Eqs. 16–17).

/// An orbit reduced to what the nodal distance needs, with the trigonometry
/// of the angles cached so the Monte Carlo inner loop does no trig calls.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NodalOrbit {
    /// Semi-latus rectum `a(1 − e²)` in AU.
    pub p: f64,
    pub e: f64,
    pub cos_i: f64,
    pub sin_i: f64,
    /// cos Ω, sin Ω (longitude of the ascending node).
    pub cos_node: f64,
    pub sin_node: f64,
    /// cos ω, sin ω (argument of perihelion).
    pub cos_peri: f64,
    pub sin_peri: f64,
}

impl NodalOrbit {
    /// From `a` (AU), `e` and angles in radians.
    pub fn new(a: f64, e: f64, i: f64, node: f64, peri: f64) -> Self {
        let (sin_i, cos_i) = i.sin_cos();
        let (sin_node, cos_node) = node.sin_cos();
        let (sin_peri, cos_peri) = peri.sin_cos();
        Self {
            p: a * (1.0 - e * e),
            e,
            cos_i,
            sin_i,
            cos_node,
            sin_node,
            cos_peri,
            sin_peri,
        }
    }
}

/// The two mutual nodal distances `Δd = r_small − r_planet` (AU) at the
/// ascending (`+`) and descending (`−`) mutual nodes, Eq. (A.1), with
/// `cos ϖ` and `cos ϖ_p` from Eqs. (A.2) and (A.3), `ΔΩ_p = Ω − Ω_p`.
///
/// Returns `None` for coplanar orbits, where the mutual node is undefined.
pub fn mutual_nodal_distances(small: &NodalOrbit, planet: &NodalOrbit) -> Option<(f64, f64)> {
    // cos ΔΩ and sin ΔΩ from the cached angles: no trig in the hot loop.
    let cos_dn = small.cos_node * planet.cos_node + small.sin_node * planet.sin_node;
    let sin_dn = small.sin_node * planet.cos_node - small.cos_node * planet.sin_node;
    let cos_mutual = small.cos_i * planet.cos_i + small.sin_i * planet.sin_i * cos_dn;
    let s2 = 1.0 - cos_mutual * cos_mutual;
    if s2 <= 1e-24 {
        return None;
    }
    let inv = 1.0 / s2.sqrt();
    // Eq. (A.2)
    let cos_w = (small.cos_peri
        * (small.sin_i * planet.cos_i - small.cos_i * planet.sin_i * cos_dn)
        + small.sin_peri * planet.sin_i * sin_dn)
        * inv;
    // Eq. (A.3)
    let cos_wp = (-planet.cos_peri
        * (planet.sin_i * small.cos_i - planet.cos_i * small.sin_i * cos_dn)
        + planet.sin_peri * small.sin_i * sin_dn)
        * inv;
    // Eq. (A.1), both signs.
    let plus = small.p / (1.0 + small.e * cos_w) - planet.p / (1.0 + planet.e * cos_wp);
    let minus = small.p / (1.0 - small.e * cos_w) - planet.p / (1.0 - planet.e * cos_wp);
    Some((plus, minus))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Unit vector of perihelion and orbit normal from (i, Ω, ω).
    fn frame(i: f64, node: f64, peri: f64) -> ([f64; 3], [f64; 3]) {
        let (si, ci) = i.sin_cos();
        let (sn, cn) = node.sin_cos();
        let (sw, cw) = peri.sin_cos();
        let perihelion = [cw * cn - sw * sn * ci, cw * sn + sw * cn * ci, sw * si];
        let normal = [si * sn, -si * cn, ci];
        (perihelion, normal)
    }

    fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    }

    fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }

    /// Independent vector construction: the mutual node line is the cross
    /// product of the two orbit normals; each orbit's radius along ±N̂ follows
    /// from its true anomaly there. The paper's (A.1)–(A.3) must give the same
    /// pair of distances (as a set; the ± labelling is a convention).
    #[test]
    fn appendix_a_matches_vector_geometry() {
        let cases = [
            (215.5, 0.84, 30.8, 179.4, 6.9, 400.0, 0.1, 14.0, 180.0, 51.0),
            (
                506.4, 0.85, 11.9, 144.4, 311.3, 700.0, 0.3, 20.0, 100.0, 150.0,
            ),
            (
                150.2, 0.73, 33.5, 210.7, 42.6, 375.0, 0.05, 70.0, 10.0, 300.0,
            ),
            (
                1548.7, 0.98, 20.6, 336.8, 134.0, 500.0, 0.6, 5.0, 340.0, 20.0,
            ),
        ];
        for (a, e, i, n, w, ap, ep, ip, np, wp) in cases {
            let d = std::f64::consts::PI / 180.0;
            let small = NodalOrbit::new(a, e, i * d, n * d, w * d);
            let planet = NodalOrbit::new(ap, ep, ip * d, np * d, wp * d);
            let (plus, minus) = mutual_nodal_distances(&small, &planet).unwrap();

            let (ps, ns) = frame(i * d, n * d, w * d);
            let (pp, np_) = frame(ip * d, np * d, wp * d);
            let line = cross(ns, np_);
            let norm = dot(line, line).sqrt();
            let line = [line[0] / norm, line[1] / norm, line[2] / norm];
            let (fs, fp) = (dot(ps, line), dot(pp, line));
            let v1 = small.p / (1.0 + e * fs) - planet.p / (1.0 + ep * fp);
            let v2 = small.p / (1.0 - e * fs) - planet.p / (1.0 - ep * fp);
            let mut ours = [plus, minus];
            let mut theirs = [v1, v2];
            ours.sort_by(f64::total_cmp);
            theirs.sort_by(f64::total_cmp);
            for (o, t) in ours.iter().zip(theirs) {
                assert!(
                    (o - t).abs() < 1e-8 * t.abs().max(1.0),
                    "{ours:?} vs {theirs:?}"
                );
            }
        }
    }
}
