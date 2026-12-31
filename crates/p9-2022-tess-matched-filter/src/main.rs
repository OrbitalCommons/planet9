use p9_2022_tess_matched_filter::geometry::archived_geometry;
use p9_2022_tess_matched_filter::*;
fn main() {
    println!("Sector 5 public TESS/JPL geometry (nominal tracks, not flux recovery):");
    for geometry in archived_geometry() {
        let [dx, dy] = geometry.displacement_pixels();
        println!(
            "{}: projected ({dx:.6}, {dy:.6}) pixels; paper {:?}",
            geometry.target, geometry.published_shift_px
        );
    }
    println!("Legacy scalar approximation:");
    for (d, p) in [
        (50.0, 80.0),
        (800.0, 5.0),
        (86.2, 46.0),
        (54.4, 75.0),
        (36.8, 94.0),
    ] {
        println!(
            "d={d} AU: paper {p} px; approximate law {:.3}; ratio {:.5}",
            paper_displacement_px(d),
            paper_displacement_px(d) / p
        );
    }
    println!("50 AU ideal 27-day reflex: {:.3} px (paper approximate 80; projection/orbital motion omitted)",reflex_displacement_px(50.0));
    println!("Synthetic filter validation: cargo test; observed significances/completeness/GPU timings NOT reproduced");
}
