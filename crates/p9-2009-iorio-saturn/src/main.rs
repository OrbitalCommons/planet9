//! Prints the reproduction of arXiv:0907.4514 next to the published numbers.

use p9_2009_iorio_saturn::published::*;
use p9_2009_iorio_saturn::{
    candidate_gms, galactic_centre_ecliptic_deg, mass_solar_at, mond_minus_q,
    mond_transition_radius_au, saturn_mean_elements, sgr_a_tidal_parameter,
};
use p9_core::analysis::tidal::{
    direction, distance_au, secular_rates_per_k, sky_extrema, tidal_parameter,
};

fn distance_rows(label: &str, k: f64, rel_sigma: f64, published: &[(f64, f64); 5]) {
    println!("  {label}");
    for ((name, gm), (r_pub, s_pub)) in candidate_gms().iter().zip(published) {
        let r = distance_au(*gm, k);
        println!(
            "    {name:<8} ours {r:>9.1} +/- {:>7.1} au   published {r_pub:>8.0} +/- {s_pub:>6.0}   ratio {:.3}",
            r * rel_sigma / 3.0,
            r / r_pub
        );
    }
}

fn main() {
    let saturn = saturn_mean_elements();
    let (pit, pit_s) = DVARPI_PITJEVA_MAS_CY;
    let (fie, fie_s) = DVARPI_FIENGA_MAS_CY;
    let f_at = |lon: f64, lat: f64| secular_rates_per_k(&saturn, &direction(lon, lat)).varpi;

    println!("Iorio (2009), arXiv:0907.4514: Saturn's perihelion and a distant body X\n");

    let (gc_lon, gc_lat) = galactic_centre_ecliptic_deg();
    println!(
        "Galactic Centre (eqs 17-18): ours lambda {gc_lon:.3}, beta {gc_lat:.3} deg; published {:.3}, {:.3}",
        GC_ECLIPTIC_DEG.0, GC_ECLIPTIC_DEG.1
    );
    println!(
        "MOND transition radius (eq. 10): ours {:.0} au; published {MOND_RT_AU:.0}",
        mond_transition_radius_au()
    );
    println!(
        "K of Sgr A* (eq. 35): ours {:.2e} s^-2; published {K_SGR_A:.0e}\n",
        sgr_a_tidal_parameter()
    );

    println!("Tidal parameter K = rate / F, in 1e-26 s^-2 (Pitjeva | Fienga):");
    let cases = [
        (
            "paper 'maximum' (eqs 36-38, 52)",
            K_MAX_DIRECTION_DEG,
            K_MAX,
        ),
        (
            "paper 'minimum' (eqs 44-46, 58)",
            K_MIN_DIRECTION_DEG,
            K_MIN,
        ),
        ("Galactic Centre  (eqs 19-20)", (gc_lon, gc_lat), K_GC),
        ("eqs 17-18 as corrected in v6", GC_ECLIPTIC_DEG, K_GC),
        (
            "eqs 17-18 in v1-v5, journal",
            GC_ECLIPTIC_BEFORE_V6_DEG,
            K_GC,
        ),
        ("n_X = -x, eq. 11 (eqs 19-20)", (180.0, 0.0), K_GC),
    ];
    for (label, (lon, lat), k_pub) in cases {
        let f = f_at(lon, lat);
        println!(
            "  {label:<32} lambda {lon:>7.2} beta {lat:>6.2}: ours {:>6.2} | {:>6.2}   published {:.1} | {:.1}",
            tidal_parameter(pit, f) * 1e26,
            tidal_parameter(fie, f) * 1e26,
            k_pub[0].0 * 1e26,
            k_pub[1].0 * 1e26
        );
    }

    let (lo, hi) = sky_extrema(&saturn, 0.5);
    println!("\nExtrema of F = <d varpi/dt>/K over the sky (0.5 deg grid):");
    println!(
        "  most negative F at lambda {:.1}, beta {:.1} deg (paper's 'minimum K': {:.1}, {:.1})",
        lo.lambda_deg, lo.beta_deg, K_MIN_DIRECTION_DEG.0, K_MIN_DIRECTION_DEG.1
    );
    println!(
        "  most positive F at lambda {:.1}, beta {:.1} deg: F_max / |F_min| = {:.3}; K < 0 there",
        hi.lambda_deg,
        hi.beta_deg,
        hi.f_days / lo.f_days.abs()
    );

    println!("\nDistances r_X = (G M_X / K)^(1/3):");
    let k_max_f = f_at(K_MAX_DIRECTION_DEG.0, K_MAX_DIRECTION_DEG.1);
    let k_min_f = f_at(K_MIN_DIRECTION_DEG.0, K_MIN_DIRECTION_DEG.1);
    let k_x_f = f_at(180.0, 0.0);
    distance_rows(
        "maximum K, Pitjeva (eqs 39-43)",
        tidal_parameter(pit, k_max_f),
        pit_s / pit.abs(),
        &R_KMAX_PITJEVA_AU,
    );
    distance_rows(
        "minimum K, Pitjeva (eqs 47-51)",
        tidal_parameter(pit, k_min_f),
        pit_s / pit.abs(),
        &R_KMIN_PITJEVA_AU,
    );
    distance_rows(
        "maximum K, Fienga (eqs 53-57)",
        tidal_parameter(fie, k_max_f),
        fie_s / fie.abs(),
        &R_KMAX_FIENGA_AU,
    );
    distance_rows(
        "minimum K, Fienga (eqs 59-63)",
        tidal_parameter(fie, k_min_f),
        fie_s / fie.abs(),
        &R_KMIN_FIENGA_AU,
    );
    distance_rows(
        "'Galactic Centre' with n_X = -x, Pitjeva (eqs 25-33)",
        tidal_parameter(pit, k_x_f),
        pit_s / pit.abs(),
        &R_GC_PITJEVA_AU,
    );
    distance_rows(
        "'Galactic Centre' with n_X = -x, Fienga (eqs 26-34)",
        tidal_parameter(fie, k_x_f),
        fie_s / fie.abs(),
        &R_GC_FIENGA_AU,
    );

    println!("\nMOND -q = 2 K r_t / A_0 with n_X = -x (eqs 21-22):");
    for (rate, (q_pub, s_pub)) in [pit, fie].iter().zip(MINUS_Q) {
        println!(
            "  ours {:.3}; published {q_pub} +/- {s_pub}",
            mond_minus_q(tidal_parameter(*rate, k_x_f))
        );
    }
    println!(
        "  at the true Galactic Centre direction: {:.3} (wrong sign)",
        mond_minus_q(tidal_parameter(pit, f_at(gc_lon, gc_lat)))
    );

    println!(
        "\nMass X needs at Nemesis's {NEMESIS_DISTANCE_AU:.0} au (Section 4): ours {:.0}-{:.0} M_sun for K_min-K_max; published {MASS_AT_NEMESIS_DISTANCE_SOLAR:.0}",
        mass_solar_at(tidal_parameter(pit, k_min_f), NEMESIS_DISTANCE_AU),
        mass_solar_at(tidal_parameter(pit, k_max_f), NEMESIS_DISTANCE_AU)
    );
}
