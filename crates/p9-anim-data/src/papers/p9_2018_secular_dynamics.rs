//! Film export for `p9-2018-secular-dynamics`: the numbers its scene and ledger entry draw.
//!
//! Everything comes from the crate's secular model: the coplanar slice of the
//! paper's Hamiltonian (Planet Nine's exact ring average, the four giants' J2
//! term and P9's precession), the Gauss-force rates that trace one orbit
//! through it, and the paper's Fig. 17 search for the anti-aligned energy
//! maximum and the critical semi-major axis where the libration region
//! appears.
//!
//! Two parts:
//!
//! - archived (`crates/p9-anim-data/data/p9-2018-secular-dynamics/`): the
//!   Fig. 17 curves and critical points and the two phase portraits,
//!   `generator::computed` here from the crate. They take about 90 s (512-node ring
//!   averages on crossing orbits), so `make anim-data` reads the archive. The
//!   ignored test `archive_matches_crate` recomputes them and requires exact
//!   equality; with `P9_SECULAR_DYNAMICS_WRITE=1` it rewrites the archive with
//!   its provenance (command, git commit, threads, wall time).
//! - live (microseconds): the nominal Planet Nine and the paper's values.
//!
//! The 4 Gyr three-dimensional population run (flips) is in the crate's
//! ignored tests.

use p9_2018_secular_dynamics::published::{FIG17_CIRCLES, LIBRATION_A_THRESHOLD_AU};
use p9_2018_secular_dynamics::secular_model::nominal_p9;
use serde_json::{Value, json};

const ARCHIVE: &str = include_str!("../../data/p9-2018-secular-dynamics/fig17_portraits.json");

pub fn export() -> Value {
    let p9 = nominal_p9();
    let archive: Value = serde_json::from_str(ARCHIVE).expect("archive parses");
    let computed = &archive["computed"];
    let fig17: Vec<Value> = computed["fig17"]
        .as_array()
        .expect("fig17 curves")
        .iter()
        .map(|f| {
            let e9 = f["e9"].as_f64().expect("e9");
            let paper = FIG17_CIRCLES
                .iter()
                .find(|c| c.0 == p9.a && c.1 == e9)
                .map(|c| json!({"a_au": c.2, "rp_au": c.3}));
            let mut f = f.clone();
            f["paper"] = json!(paper);
            f
        })
        .collect();
    let a_crit = fig17[0]["a_crit_au"].clone();
    let published_a_crit = fig17[0]["paper"]["a_au"].clone();
    let portraits = computed["portraits"].clone();

    json!({
        "p9": {"mass_earth": p9.mass_earth, "a_au": p9.a, "e": p9.e},
        "a_crit_au": a_crit,
        // Fig. 17's circle for the nominal Planet Nine (on the paper's 10 AU grid).
        "published_a_crit_au": published_a_crit,
        // The abstract's rounder statement (a ≳ 250 AU for 30 ≲ r_p ≲ 80 AU).
        "published_a_threshold_au": LIBRATION_A_THRESHOLD_AU,
        "fig17": fig17,
        "portraits": portraits,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::Instant;

    /// The archive, relative to the crate root.
    const ARCHIVE_PATH: &str = "data/p9-2018-secular-dynamics/fig17_portraits.json";

    /// Recompute the archived part from the crate and require exact equality
    /// (the computation is serial and deterministic). With
    /// `P9_SECULAR_DYNAMICS_WRITE=1` it rewrites the archive instead.
    #[test]
    #[ignore]
    fn archive_matches_crate() {
        let start = Instant::now();
        let fresh = generator::computed();
        let wall_s = start.elapsed().as_secs_f64();
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(ARCHIVE_PATH);
        if std::env::var("P9_SECULAR_DYNAMICS_WRITE").is_ok_and(|v| v == "1") {
            let commit = std::process::Command::new("git")
                .args(["rev-parse", "HEAD"])
                .output()
                .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
                .unwrap_or_default();
            let archive = json!({
                "provenance": {
                    "generator": "P9_SECULAR_DYNAMICS_WRITE=1 cargo test --release -p p9-anim-data \
                                  p9_2018_secular_dynamics -- --ignored",
                    "function": "p9_anim_data::papers::p9_2018_secular_dynamics::computed",
                    "git_commit": commit,
                    "threads": 1,
                    "wall_time_s": wall_s,
                    "seeds": "none (deterministic)",
                },
                "computed": fresh,
            });
            std::fs::write(
                &path,
                serde_json::to_string(&archive).expect("serialise") + "\n",
            )
            .expect("write archive");
            println!("wrote {} ({wall_s:.1} s)", path.display());
            return;
        }
        let archive: Value = serde_json::from_str(ARCHIVE).expect("archive parses");
        println!("recomputed in {wall_s:.1} s");
        assert_eq!(archive["computed"], fresh, "archive differs from the crate");
    }
}

/// The archived part, recomputed from the crate (test builds only: it is
/// what `archive_matches_crate` compares against the archive).
#[cfg(test)]
mod generator {
    use nalgebra::Vector3;
    use p9_2018_secular_dynamics::inclined::SecularModel;
    use p9_2018_secular_dynamics::secular_model::{
        SOFTENING_FRAC, critical_semimajor_axis_typed, fixed_point_pericentre, hamiltonian,
        librates, nominal_p9,
    };
    use p9_core::types::P9Params;
    use p9_core::units::au;
    use serde_json::{Value, json};

    /// Days per million years.
    const DAYS_PER_MYR: f64 = 365.25e6;
    /// Largest eccentricity drawn in the (k, h) plane.
    const E_EDGE: f64 = 0.92;
    /// Grid points per side of the Hamiltonian map.
    const N_GRID: usize = 61;
    /// Arc-length step of the trajectory tracer in the (k, h) plane.
    const DS: f64 = 0.01;
    /// Quadrature of the Gauss-force tracer (resolves the 5 AU softening where
    /// the orbits cross).
    const TRACE_N_TNO: usize = 256;
    const TRACE_N_P9: usize = 512;

    /// Secular velocity (dk/dt, dh/dt) in 1/day of a coplanar orbit with
    /// eccentricity vector (k, h) = e (cos Δϖ, sin Δϖ).
    fn velocity(model: &SecularModel, k: f64, h: f64) -> (f64, f64) {
        let ev = Vector3::new(k, h, 0.0);
        let jv = Vector3::z() * (1.0 - ev.norm_squared()).sqrt();
        let (_, de) = model.rates(&jv, &ev);
        (de.x, de.y)
    }

    /// Follow one secular trajectory from (e0, Δϖ0) with RK4 in arc length,
    /// accumulating the physical time. Stops after one closed cycle or when the
    /// orbit leaves the drawn disc.
    fn trace(model: &SecularModel, e0: f64, dvarpi0: f64) -> (Vec<[f64; 3]>, bool) {
        let (k0, h0) = (e0 * dvarpi0.cos(), e0 * dvarpi0.sin());
        let unit = |k: f64, h: f64| {
            let (vx, vy) = velocity(model, k, h);
            let s = vx.hypot(vy);
            (vx / s, vy / s, 1.0 / s)
        };
        let (mut k, mut h, mut t) = (k0, h0, 0.0);
        let mut path = vec![[k, h, 0.0]];
        for step in 0..2000 {
            let (a1, b1, c1) = unit(k, h);
            let (a2, b2, c2) = unit(k + 0.5 * DS * a1, h + 0.5 * DS * b1);
            let (a3, b3, c3) = unit(k + 0.5 * DS * a2, h + 0.5 * DS * b2);
            let (a4, b4, c4) = unit(k + DS * a3, h + DS * b3);
            k += DS / 6.0 * (a1 + 2.0 * a2 + 2.0 * a3 + a4);
            h += DS / 6.0 * (b1 + 2.0 * b2 + 2.0 * b3 + b4);
            t += DS / 6.0 * (c1 + 2.0 * c2 + 2.0 * c3 + c4);
            path.push([k, h, t / DAYS_PER_MYR]);
            if k.hypot(h) > E_EDGE {
                return (path, false);
            }
            if step > 20 && (k - k0).hypot(h - h0) < 0.6 * DS {
                return (path, true);
            }
        }
        (path, false)
    }

    /// The Hamiltonian on a square (k, h) grid (null outside the drawn disc) and
    /// one traced trajectory from (e0, Δϖ0).
    fn portrait(a: f64, e0: f64, dvarpi0_deg: f64, p9: &P9Params) -> Value {
        let axis: Vec<f64> = (0..N_GRID)
            .map(|i| -E_EDGE + 2.0 * E_EDGE * i as f64 / (N_GRID - 1) as f64)
            .collect();
        let grid: Vec<Vec<Option<f64>>> = axis
            .iter()
            .map(|&h| {
                axis.iter()
                    .map(|&k| {
                        let e = k.hypot(h);
                        (e <= E_EDGE && e > 1e-3).then(|| hamiltonian(a, e, h.atan2(k), p9))
                    })
                    .collect()
            })
            .collect();

        let model = SecularModel::with_quadrature(
            a,
            p9,
            true,
            TRACE_N_TNO,
            TRACE_N_P9,
            SOFTENING_FRAC * p9.a,
        );
        let (path, closed) = trace(&model, e0, dvarpi0_deg.to_radians());
        let dvarpi: Vec<f64> = path
            .iter()
            .map(|p| p[1].atan2(p[0]).to_degrees().rem_euclid(360.0))
            .collect();
        let circulates = dvarpi.iter().any(|&d| !(10.0..=350.0).contains(&d));
        let e_path: Vec<f64> = path.iter().map(|p| p[0].hypot(p[1])).collect();
        json!({
            "a_au": a,
            "e0": e0,
            "q_au": a * (1.0 - e0),
            "dvarpi0_deg": dvarpi0_deg,
            "axis": axis,
            "h_grid": grid,
            "path": {
                "k": path.iter().map(|p| p[0]).collect::<Vec<_>>(),
                "h": path.iter().map(|p| p[1]).collect::<Vec<_>>(),
                "t_myr": path.iter().map(|p| p[2]).collect::<Vec<_>>(),
            },
            "closed": closed,
            "circulates": circulates,
            "period_myr": path.last().map(|p| p[2]),
            "dvarpi_min_deg": dvarpi.iter().copied().fold(f64::INFINITY, f64::min),
            "dvarpi_max_deg": dvarpi.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            "e_min": e_path.iter().copied().fold(f64::INFINITY, f64::min),
            "e_max": e_path.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            "crate_librates": librates(a, p9),
        })
    }

    /// One Fig. 17 curve (a₉ = 500 AU): our critical semi-major axis, the
    /// fixed-point pericentre along a, and the paper's circle.
    fn fig17_curve(e9: f64) -> Value {
        let mut p9 = nominal_p9();
        p9.e = e9;
        let a_crit = critical_semimajor_axis_typed(&p9, 100.0, 800.0).map(|l| (l / au(1.0)).value);
        let (a_pts, rp_pts): (Vec<f64>, Vec<f64>) = a_crit
            .into_iter()
            .flat_map(|a0| {
                let a0 = a0 + 0.5;
                (0..=10).map(move |k| a0 + (950.0 - a0) * (k as f64 / 10.0).powi(2))
            })
            .filter_map(|a| fixed_point_pericentre(a, &p9).map(|rp| (a, rp)))
            .unzip();
        json!({
            "e9": e9,
            "a_crit_au": a_crit,
            "rp_crit_au": rp_pts.first(),
            "curve": {"a_au": a_pts, "rp_au": rp_pts},
        })
    }

    /// The slow part of the export, computed from the crate: Fig. 17 curves for
    /// a₉ = 500 AU, e₉ = 0.6, 0.4, 0.2, and two portraits for ETNOs with the same
    /// 60 AU perihelion, one inside and one outside a_crit.
    pub fn computed() -> Value {
        let p9 = nominal_p9();
        let fig17: Vec<Value> = [0.6, 0.4, 0.2].iter().map(|&e9| fig17_curve(e9)).collect();
        let portraits = vec![
            portrait(150.0, 0.6, 180.0, &p9),
            portrait(300.0, 0.8, 140.0, &p9),
        ];
        json!({"fig17": fig17, "portraits": portraits})
    }
}
