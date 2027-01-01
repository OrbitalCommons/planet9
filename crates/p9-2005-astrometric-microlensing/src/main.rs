//! Prints simulated S/N next to the paper's fitted expression (Eq. 6).

use p9_2005_astrometric_microlensing::gaia::{ecliptic_lat_deg, Field, FIGURE_2};
use p9_2005_astrometric_microlensing::lens::{fitted_snr, simulated_snr, Lens, Stars};

fn main() {
    println!("S/N for 1 M_earth and 1 uas, and simulated over fitted\n");
    println!(" D(AU)  lat  density   N    Eq. 6   median mean rms");
    for (distance_au, ecliptic_lat_deg, density, epochs) in [
        (1e3, 0.0, 1e-3, 40),
        (1e3, 30.0, 1e-3, 40),
        (1e3, 90.0, 1e-3, 40),
        (1e3, 30.0, 1e-2, 40),
        (1e3, 30.0, 1e-3, 80),
        (3e3, 30.0, 1e-3, 40),
        (1e4, 30.0, 1e-2, 40),
        (1e4, 30.0, 1e-3, 40),
        (1e4, 30.0, 1e-4, 40),
        (1e4, 30.0, 1e-5, 40),
    ] {
        let lens = Lens {
            mass_earth: 1.0,
            distance_au,
            ecliptic_lat_deg,
        };
        let stars = Stars {
            density,
            sigma_uas: 1.0,
            epochs,
        };
        let fit = fitted_snr(&lens, &stars);
        let s = simulated_snr(&lens, &stars, 20_000);
        println!(
            "{distance_au:>6} {ecliptic_lat_deg:>4} {density:>8.0e} {epochs:>3} {fit:>8.4}   {:.2} {:.2} {:.2}",
            s.median / fit,
            s.mean / fit,
            s.rms / fit
        );
    }

    println!("\n3000 M_earth at 10^4 AU, total S/N with Gaia (Fig. 2)");
    println!("field        published  slope   Eq. 6  simulated median, mean, rms");
    for (name, l, b, density, published) in FIGURE_2 {
        for slope in [0.2, 0.3, 0.4] {
            let field = Field {
                lens: Lens {
                    mass_earth: 3000.0,
                    distance_au: 1e4,
                    ecliptic_lat_deg: ecliptic_lat_deg(l, b),
                },
                density,
                slope,
            };
            let s = field.simulated(4000);
            println!(
                "{name:<12} {published:>8} {slope:>6}  {:>6.1}  {:.1} {:.1} {:.1}",
                field.fitted(),
                s.median,
                s.mean,
                s.rms
            );
        }
    }
}
