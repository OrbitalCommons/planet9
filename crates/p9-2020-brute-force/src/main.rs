use p9_2020_brute_force::*;
fn main() {
    println!(
        "Deflection: paper ~7e-9 rad; ours {:.8e}; ratio {:.6}",
        asymptotic_angle_rad(5.0, 40.0, 0.001),
        asymptotic_angle_rad(5.0, 40.0, 0.001) / 7e-9
    );
    println!(
        "At t=T after encounter: paper 0.5; ours {}; speed-halving gain: paper 4; ours {}",
        angular_fraction(1.0),
        asymptotic_angle_rad(5.0, 40.0, 0.0005) / asymptotic_angle_rad(5.0, 40.0, 0.001)
    );
    println!(
        "Numerical / infinite impulse: {:.8}",
        impulse_fraction(100.0, 100_000)
    );
}
