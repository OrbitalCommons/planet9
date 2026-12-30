use p9_2015_periodic_extinctions::*;
fn main() {
    println!("C: paper 0.116; core rings {:.7}", giant_quadrupole());
    for (e, i, a) in [
        (0.5, 25.0, 108.0),
        (0.5, 35.0, 100.0),
        (0.2, 25.0, 93.5),
        (0.1, 25.0, 91.6),
    ] {
        let ours = semimajor_axis_au(54e6, e, i);
        println!(
            "e={e}, i={i}: paper a={a}; ours {ours:.4}, ratio {:.5}, q={:.3}, Q={:.3}",
            ours / a,
            ours * (1.0 - e),
            ours * (1.0 + e)
        );
    }
    println!(
        "a=108 e=.5 i=25: paper crossing 27 Myr; ours {:.5} Myr",
        node_crossing_interval_years(108.0, 0.5, 25.0) / 1e6
    );
}
