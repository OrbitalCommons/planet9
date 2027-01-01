//! Headline reproduction of Gaudi & Bloom (2005), arXiv:astro-ph/0506426.

use p9_2005_astrometric_microlensing::gaia::{
    ecliptic_lat_deg, measurements, sigma_uas, Field, FIGURE_2,
};
use p9_2005_astrometric_microlensing::lens::{fitted_snr, simulated_snr, Lens, Stars, KAPPA};
use p9_2005_astrometric_microlensing::reach::REACH;
use p9_core::analysis::thermal::C_LIGHT;
use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, GM_SUN, MASS_JUPITER_SOLAR};
use p9_core::coords::parallax::ARCSEC_PER_RAD;
use std::f64::consts::PI;

fn lens(distance_au: f64, ecliptic_lat_deg: f64) -> Lens {
    Lens {
        mass_earth: 1.0,
        distance_au,
        ecliptic_lat_deg,
    }
}

fn stars(density: f64, epochs: usize) -> Stars {
    Stars {
        density,
        sigma_uas: 1.0,
        epochs,
    }
}

fn median(lens: Lens, stars: Stars) -> f64 {
    simulated_snr(&lens, &stars, 4000).median
}

#[test]
fn kappa_follows_from_the_constants() {
    let c_au_per_day = C_LIGHT * DAY_S / AU_M;
    let kappa = 4.0 * GM_SUN / c_au_per_day.powi(2) * ARCSEC_PER_RAD;
    assert!((kappa / KAPPA - 1.0).abs() < 1e-3, "{kappa}");
}

#[test]
fn signal_falls_with_distance_and_grows_with_samples() {
    // With many stars inside the parallax ellipse Eq. 6 has S/N go as 1/D,
    // sqrt(density) and sqrt(N). The simulated medians follow within 20%;
    // the remainder is a logarithm of the closest approach, which Eq. 6 omits.
    let base = median(lens(1e3, 0.0), stars(1e-2, 40));
    let farther = median(lens(2e3, 0.0), stars(1e-2, 40));
    let sparser = median(lens(1e3, 0.0), stars(2.5e-3, 40));
    let more = median(lens(1e3, 0.0), stars(1e-2, 80));
    for (ratio, expected) in [
        (base / farther, 2.0),
        (base / sparser, 2.0),
        (more / base, 2f64.sqrt()),
    ] {
        assert!((ratio / expected - 1.0).abs() < 0.2, "{ratio} {expected}");
    }
}

#[test]
fn fitted_normalization_does_not_reproduce() {
    // At Eq. 6's reference point the simulated median is 0.55 of the published
    // value, and the rms over star fields 0.75.
    let (lens, stars) = (lens(1e3, 0.0), stars(1e-3, 40));
    let ratio = median(lens, stars) / fitted_snr(&lens, &stars);
    assert!((ratio - 0.55).abs() < 0.05, "{ratio}");
}

#[test]
fn latitude_dependence_does_not_reproduce() {
    // Eq. 6 doubles S/N from the ecliptic to its pole. The simulation changes
    // by 5%: with many stars in reach, how the track is laid out hardly matters.
    let screen = stars(1e-3, 40);
    let ratio = median(lens(1e3, 90.0), screen) / median(lens(1e3, 0.0), screen);
    assert!((1.0..1.15).contains(&ratio), "{ratio}");
}

#[test]
fn published_reach_agrees_with_figure_2() {
    // Fig. 2 gives S/N = 1.4 near the galactic pole, where stars are fewest,
    // for 3000 M_earth at 10^4 AU. The whole-sky branch of Eq. 9 gives 1.56.
    let whole_sky = REACH[2].snr(3000.0, 1e4);
    assert!((whole_sky - 1.56).abs() < 0.01, "{whole_sky}");
    assert!((whole_sky / 1.4 - 1.0).abs() < 0.15);
}

#[test]
fn jupiter_at_2000_au_falls_just_short_of_five_sigma() {
    // The abstract says a Jupiter mass at 2000 AU is seen above 5 sigma over
    // the whole sky. Eq. 9 gives 4.1 at the least sensitive point, 0.83 of
    // that, and passes 5 over half the sky.
    let jupiter = MASS_JUPITER_SOLAR / EARTH_MASS_SOLAR;
    let whole_sky = REACH[2].snr(jupiter, 2e3);
    assert!((whole_sky - 4.13).abs() < 0.02, "{whole_sky}");
    assert!(REACH[1].snr(jupiter, 2e3) > 5.0);
}

#[test]
fn break_distances_have_one_star_in_reach() {
    // Eq. 6 breaks where Sigma pi Pi^2 = 1, so each D_b implies a density.
    // The whole-sky one should be the density at the galactic poles, ~1e-5 per
    // square arcsec, and the others within the paper's 1e-5 to 0.1.
    let densities = REACH.map(|r| 1.0 / (PI * (ARCSEC_PER_RAD / r.break_au).powi(2)));
    assert!((3e-6..3e-5).contains(&densities[2]), "{densities:?}");
    assert!(densities[1] > densities[2] && densities[0] > densities[1]);
}

#[test]
fn gaia_precision_and_sampling_match_the_text() {
    // Sec. 3.1: 30 uas for bright stars and ~1400 uas at V = 20.
    assert_eq!(sigma_uas(12.0), 30.0);
    assert!((sigma_uas(20.0) / 1400.0 - 1.0).abs() < 0.02);
    assert_eq!(measurements(-35.0), 400.0);
}

#[test]
fn figure_2_brackets_two_of_three_fields() {
    // The paper's Galaxy model is replaced by star counts rising as
    // 10^(slope V). Eq. 6 with slopes of 0.2 to 0.4 spans the published S/N
    // near the bulge (43-116 against 94.4) and anticentre (14-39 against 16.5),
    // but gives at most 0.5 times the 1.4 near the pole.
    for (name, l, b, density, published) in FIGURE_2 {
        let [high, low] = [0.2, 0.4].map(|slope| {
            Field {
                lens: Lens {
                    mass_earth: 3000.0,
                    ..lens(1e4, ecliptic_lat_deg(l, b))
                },
                density,
                slope,
            }
            .fitted()
        });
        if name == "pole" {
            assert!((0.4..0.6).contains(&(high / published)), "{high}");
        } else {
            assert!(low < published && published < high, "{name}: {low} {high}");
        }
    }
}

#[test]
fn simulated_figure_2_falls_short() {
    // Eq. 5 itself gives medians below the published S/N in every field, even
    // with the slope of 0.2 that favours bright stars: 32, 5.0 and 0.1.
    for (name, l, b, density, published) in FIGURE_2 {
        let field = Field {
            lens: Lens {
                mass_earth: 3000.0,
                ..lens(1e4, ecliptic_lat_deg(l, b))
            },
            density,
            slope: 0.2,
        };
        let median = field.simulated(2000).median;
        assert!(median < 0.5 * published, "{name}: {median}");
    }
}
