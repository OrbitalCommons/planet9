use p9_2023_axion_star::*;
fn main() {
    let (m, f) = qcd_abundance_solution();
    println!(
        "QCD: paper m=1.17e-6 eV, fa=5.11e12 GeV, Mmax=5.24e-10 Msun; ours {m:e}, {f:e}, {:e}",
        maximum_mass_solar(m, f)
    );
    let (m, f) = planet_mass_solution(5.0);
    println!("5 Mearth ALP: paper m=3.19e-10, fa=3.98e13, radius=6.14e4 km; ours {m:e}, {f:e}, {:.3}; photon {:.3} Hz",minimum_radius_km(m,f),decay_photon_hz(m));
}
