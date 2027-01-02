//! Clone counts for one timestep (steps per planet orbit, default 400), for
//! each starting phase.
use p9_2002_cometary_biases::clones::{run, visible, Setup, Start, VISIBLE_Q_AU};

fn main() {
    let steps_per_orbit = std::env::args()
        .nth(1)
        .map_or(400.0, |s| s.parse().expect("steps per orbit"));
    for start in [Start::Perihelion, Start::Random(1), Start::Random(2)] {
        let clones = run(Setup {
            steps_per_orbit,
            start,
            stride: 1,
        });
        println!(
            "{steps_per_orbit} steps/orbit, {start:?}: {} in plane, {} out of plane pass below {VISIBLE_Q_AU} au \
             ({} osculating); {} unresolved",
            visible(&clones, true),
            visible(&clones, false),
            clones.iter().filter(|c| c.min_osculating_q < VISIBLE_Q_AU).count(),
            clones.iter().filter(|c| c.unresolved).count()
        );
    }
}
