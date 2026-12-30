use p9_2026_pulsar_accelerometer::*;
fn main() {
    let q = coverage_quantiles(100_000);
    for ((fraction, g), (paper, reach)) in
        [50, 75, 100]
            .into_iter()
            .zip(q)
            .zip([(0.198, 0.391), (0.262, 0.338), (0.693, 0.209)])
    {
        let ours = local_mass_reach_pc(10.0, g);
        println!("{fraction}% sky: diagonal Gaussian {g:.6} vs paper {paper}, ratio {:.5}; 10 Msun reach {ours:.6} pc vs {reach}, ratio {:.5}",g/paper,ours/reach);
    }
    println!("Full 26-pulsar correlated Monte Carlo NOT reproduced; diagonal approximation above is not the published constraint.");
}
