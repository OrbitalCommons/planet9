//! Headline reproduction of Iorio (2014), arXiv:1404.0258.

use p9_2013_iorio_new_horizons::{distance_for_signal, Perturber, SunModel};
use p9_2014_iorio_vp113::published::*;
use p9_2014_iorio_vp113::{combined_bound_au, ecliptic_scan, rescale_distance, Constraint};
use p9_core::constants::EARTH_MASS_SOLAR;

fn constraints() -> [Constraint; 2] {
    [Constraint::mars(), Constraint::saturn()]
}

/// Abstract and Section 2: 496-570 au for 2 M_earth and 970-1111 au for
/// 15 M_earth, from 350-400 au at 0.7 M_earth and d ~ m^(1/3). We get
/// 496.6-567.6 and 972.1-1111.0. Tolerance 0.5%: the published ends are
/// rounded unevenly (496 truncated, 570 and 970 to the nearest ten).
#[test]
fn rescaled_bounds_for_the_super_earth() {
    for (mass, (lo_pub, hi_pub)) in [(2.0, D_2_AU), (15.0, D_15_AU)] {
        let lo = rescale_distance(D_07_AU.0, REFERENCE_MASS_EARTH, mass);
        let hi = rescale_distance(D_07_AU.1, REFERENCE_MASS_EARTH, mass);
        eprintln!("{mass} M_earth: ours {lo:.1}-{hi:.1} au, published {lo_pub}-{hi_pub}");
        assert!((lo / lo_pub - 1.0).abs() < 0.005);
        assert!((hi / hi_pub - 1.0).abs() < 0.005);
    }
}

/// Section 2: "bounds of the order of d_X >~ 350-400 AU" for 0.7 M_earth
/// from the Pitjeva & Pitjev (2013) perihelia of Mars and Saturn. The paper
/// quotes this updated interval without a new figure; the model gives, at 1 sigma in the
/// ecliptic, 346 au (Mars) and 371 au (Saturn) across the apsidal line and
/// 396 and 425 au along it. Ratios to the published ends: 0.988 and 1.062.
/// Tolerance 8%: "of the order of", and the choice of 1 sigma as the bound
/// is supported by PP2013 after Table 4 (|value| + sigma moves d by -13% for Mars).
#[test]
fn mars_and_saturn_bound_a_rock_ice_planet_at_350_to_400_au() {
    let mut all = Vec::new();
    for c in constraints() {
        let across = c.lower_bound_au(REFERENCE_MASS_EARTH, c.varpi_deg + 90.0, 0.0);
        let along = c.lower_bound_au(REFERENCE_MASS_EARTH, c.varpi_deg, 0.0);
        eprintln!(
            "{}: {across:.1} au across the apsides, {along:.1} au along",
            c.name
        );
        // The in-plane quadrupole precesses 1.5 times faster along the
        // apsidal line than across it.
        assert!((along / across - 1.5_f64.cbrt()).abs() < 0.01);
        all.extend([across, along]);
    }
    let lo = all.iter().copied().fold(f64::MAX, f64::min);
    let hi = all.iter().copied().fold(0.0, f64::max);
    eprintln!(
        "ours {lo:.0}-{hi:.0} au, published {}-{}",
        D_07_AU.0, D_07_AU.1
    );
    assert!((lo / D_07_AU.0 - 1.0).abs() < 0.08);
    assert!((hi / D_07_AU.1 - 1.0).abs() < 0.08);
}

/// Not a published number: how the stronger of the two bounds varies around
/// the ecliptic. The paper says the combination constrains d_X "for
/// practically all values of the ecliptic longitude"; the model has it at or
/// above 350 au over 72% of longitudes, with a median of 372 au and a
/// minimum of 244 au (0.70 of the published floor) near lambda = 215 deg,
/// where both planets' precessions pass close to zero.
#[test]
fn combined_bound_around_the_ecliptic() {
    let s = ecliptic_scan(&constraints(), REFERENCE_MASS_EARTH, 0.0);
    eprintln!("{s:?}");
    assert!((s.median_au / 372.0 - 1.0).abs() < 0.02);
    assert!((s.min_au / 244.0 - 1.0).abs() < 0.03);
    assert!((s.max_au / 425.0 - 1.0).abs() < 0.02);
    assert!((s.fraction_above_published_floor - 0.72).abs() < 0.03);
}

/// Abstract: the 2-15 M_earth body at 200-300 au "is strongly disfavored".
/// In the model the lightest, farthest case (2 M_earth at 300 au) lies
/// inside the combined 1-sigma bound at every ecliptic longitude; the
/// weakest bound is 346 au, i.e. a 1.5 sigma precession, and in Saturn's
/// most sensitive direction the same body gives 5.4 sigma.
#[test]
fn trujillo_sheppard_body_is_inside_the_bound() {
    let cs = constraints();
    let weakest = (0..360)
        .map(|l| combined_bound_au(&cs, TS14_MASS_EARTH.0, l as f64, 0.0))
        .fold(f64::MAX, f64::min);
    eprintln!("weakest 2 M_earth bound: {weakest:.0} au");
    assert!(weakest > TS14_DISTANCE_AU.1);
    assert!((weakest / 346.0 - 1.0).abs() < 0.03);

    let saturn = &cs[1];
    let rate = saturn.rate_mas_cy(
        TS14_MASS_EARTH.0,
        TS14_DISTANCE_AU.1,
        saturn.varpi_deg + 90.0,
        0.0,
    );
    eprintln!("Saturn, 2 M_earth at 300 au: {rate:.2} mas/cy");
    assert!((rate.abs() / saturn.bound_mas_cy - 5.4).abs() < 0.2);
}

/// Section 2 and Section 3: New Horizons with 10 m range residuals would
/// push a 0.7 M_earth body out to "about 4700 AU (Iorio 2013)". That paper
/// says 4,500 au. Our inferred pinned-Sun reconstruction (see the
/// `p9-2013-iorio-new-horizons` crate) gives 4,720 au for its Fig. A
/// geometry, ratio 1.005 to the number quoted here; the tide alone gives
/// 1,100 au, ratio 0.23.
#[test]
fn new_horizons_bound_quoted_from_iorio_2013() {
    let px = Perturber::fig_a(REFERENCE_MASS_EARTH * EARTH_MASS_SOLAR, 1.0e3, 0.0);
    let d = |sun| distance_for_signal(&px, sun, 6.0, 10.0, (200.0, 1.0e6));
    let (pinned, free) = (d(SunModel::Pinned), d(SunModel::FreeFalling));
    eprintln!(
        "New Horizons: pinned {pinned:.0} au, free {free:.0} au, published {NEW_HORIZONS_AU}"
    );
    assert!((pinned / NEW_HORIZONS_AU - 1.0).abs() < 0.03);
    assert!((free / NEW_HORIZONS_AU - 0.235).abs() < 0.01);
}
