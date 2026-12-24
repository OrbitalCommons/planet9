use p9_2020_engineering_orbit::*;
fn main() {
    println!(
        "a=233 AU: paper period 3556 yr, q=82 AU; ours {:.5} yr, {} AU",
        period_years(233.0),
        233.0 * (1.0 - 0.65)
    );
    println!("Paper V=18.93; actual H-G {:.5} (delta {:.5}); assumed phase 10 deg vs geometric maximum {:.5} deg",paper_phase_magnitude(),paper_phase_magnitude()-18.93,maximum_phase_deg(84.4));
    for (name, d) in resonance_offsets() {
        println!("{name}: fractional offset from proposed exact resonance {d:.5}");
    }
}
