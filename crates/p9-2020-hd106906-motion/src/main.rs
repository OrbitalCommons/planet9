use p9_2020_hd106906_motion::*;
fn main() {
    let m = fit_motion();
    println!("Linear fit {:?}", m);
    println!("Paper speed 1.2+/-0.2 km/s; ours {:.4}+/-{:.4}; escape paper 2.6, ours {:.4}; ratio paper 48+/-8%, ours {:.3}%",m.speed_kms,m.sigma_speed_kms,m.escape_kms,100.0*m.speed_kms/m.escape_kms);
    println!(
        "Radial state unknown: this does not prove binding or reproduce the orbital posterior."
    );
}
