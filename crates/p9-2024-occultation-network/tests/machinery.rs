//! Checks of the pieces under the Fisher forecast: the variational
//! derivatives against finite differences and closed forms, the ring field
//! against a direct sum, the marginalisation against the matrix formula,
//! and the reconstructed inputs against the numbers they were built from.

use nalgebra::{DMatrix, Vector3};
use p9_2024_occultation_network::array::gaia_density_deg2;
use p9_2024_occultation_network::dynamics::*;
use p9_2024_occultation_network::fisher::*;
use p9_2024_occultation_network::noise::moon_sky_factor;
use p9_2024_occultation_network::reference::*;
use p9_2024_occultation_network::stars::Stars;
use p9_2024_occultation_network::tides::{drift_m, PlanetX};
use p9_core::constants::{AU_M, EARTH_MASS_SOLAR, GM_SUN, TWO_PI, YEAR_DAYS};
use p9_core::types::{elements_to_cartesian, OrbitalElements, StateVector};

const START_DAYS: f64 = 26.0 * YEAR_DAYS;

fn main_belt_orbit() -> StateVector {
    elements_to_cartesian(
        &OrbitalElements {
            a: 2.7,
            e: 0.15,
            i: 0.17,
            omega_big: 1.1,
            omega: 2.3,
            mean_anomaly: 0.4,
        },
        GM_SUN,
    )
}

#[test]
fn state_derivatives_match_finite_differences() {
    // Ten years with the giant planets on their rails: the six columns of
    // the state-transition matrix against central differences of the
    // integrated orbit itself.
    let duration = 3652.0;
    let rails = Rails::new(START_DAYS, duration);
    let base = main_belt_orbit();
    let reference = Trajectory::integrate(&base, &rails, duration);
    let last = reference.pos.len() - 1;
    for c in 0..N_STATE {
        let step = if c < 3 { 1.0e-6 } else { 1.0e-8 };
        let shifted = |sign: f64| {
            let mut s = base;
            if c < 3 {
                s.pos[c] += sign * step;
            } else {
                s.vel[c - 3] += sign * step;
            }
            Trajectory::integrate(&s, &rails, duration).pos[last]
        };
        let numeric = (shifted(1.0) - shifted(-1.0)) / (2.0 * step);
        let analytic = reference.partials[last][c];
        let error = (numeric - analytic).norm() / analytic.norm();
        eprintln!(
            "column {c}: |d r| = {:.3e}, relative error {error:.2e}",
            analytic.norm()
        );
        assert!(error < 1.0e-5);
    }
}

#[test]
fn tide_derivative_gives_the_forced_oscillation_of_a_circular_orbit() {
    // Sun only, circular orbit at 2.6 AU in the ecliptic, tide of the
    // first canonical mass (toward +x). The radial deviation in phase with
    // cos 2φ is −ε a (Hill's variation): 0.32 m per Earth mass at 400 AU.
    let n = (GM_SUN / A_MBA_AU.powi(3)).sqrt();
    let period = TWO_PI / n;
    let orbits = 4.0;
    let rails = Rails::sun_only(0.0, orbits * period);
    let start = StateVector::new(
        Vector3::new(A_MBA_AU, 0.0, 0.0),
        Vector3::new(0.0, n * A_MBA_AU, 0.0),
    );
    let run = Trajectory::integrate(&start, &rails, orbits * period);
    let points = (orbits * period / GRID_DAYS).floor() as usize;
    let mut projection = 0.0;
    for k in 0..points {
        let radial = run.pos[k].normalize();
        let phi = radial.y.atan2(radial.x);
        projection += run.partials[k][COL_TIDES].dot(&radial) * (2.0 * phi).cos();
    }
    let amplitude_m = -2.0 * projection / points as f64 * AU_M;
    let unit = PlanetX {
        mass_earth: 1.0,
        distance_au: TIDE_DISTANCE_AU,
    };
    let expected = unit.quadrupole_radial_m(A_MBA_AU);
    eprintln!(
        "forced radial oscillation {amplitude_m:.4} m per Earth mass, closed form {expected:.4} m"
    );
    assert!((amplitude_m / expected - 1.0).abs() < 0.02);
}

#[test]
fn tide_derivative_gives_the_quadratic_drift_of_a_tno() {
    // A body at 42 AU on the axis toward the planet, over ten years: the
    // deviation is 2 k r T² / 2 to the few per cent by which the body
    // moves and the Sun's tide acts back.
    let n = (GM_SUN / A_TNO_AU.powi(3)).sqrt();
    let years = SURVEY_YEARS;
    let rails = Rails::sun_only(0.0, years * YEAR_DAYS);
    let start = StateVector::new(
        Vector3::new(A_TNO_AU, 0.0, 0.0),
        Vector3::new(0.0, n * A_TNO_AU, 0.0),
    );
    let run = Trajectory::integrate(&start, &rails, years * YEAR_DAYS);
    let t_days = (years * YEAR_DAYS / GRID_DAYS).floor() * GRID_DAYS;
    let planet = PlanetX {
        mass_earth: PLANET_X_EARTH,
        distance_au: PLANET_X_AU,
    };
    // Five Earth masses at 800 AU are 5/8 of an Earth mass at 400 AU.
    let equivalent = PLANET_X_EARTH * (TIDE_DISTANCE_AU / PLANET_X_AU).powi(3);
    let moved_m = equivalent * run.partials_at(t_days)[COL_TIDES].norm() * AU_M;
    let closed = drift_m(planet.tidal_acceleration_m_s2(A_TNO_AU), t_days / YEAR_DAYS);
    eprintln!("integrated drift {moved_m:.1} m, 2 k r T^2 / 2 = {closed:.1} m");
    assert!((moved_m / closed - 1.0).abs() < 0.05);
    assert!(moved_m < 800.0);
}

#[test]
fn ring_field_matches_a_direct_sum() {
    // The interior expansion to l = 4 against 2000 point masses on the
    // ring, at a Trojan's distance and out of the plane.
    let r = Vector3::new(4.1, -2.9, 1.3);
    for radius in KUIPER_RING_RADII_AU {
        let pieces = 2000;
        let mut direct = Vector3::zeros();
        for k in 0..pieces {
            let angle = TWO_PI * k as f64 / pieces as f64;
            let d = Vector3::new(radius * angle.cos(), radius * angle.sin(), 0.0) - r;
            direct += EARTH_MASS_SOLAR * GM_SUN / pieces as f64 * d / d.norm().powi(3);
        }
        let series = ring_acceleration(&r, radius);
        let error = (series - direct).norm() / direct.norm();
        eprintln!("ring at {radius} AU: relative error {error:.2e}");
        assert!(error < 2.0e-3);
    }
    // To lowest order a ring is minus a polar Planet X of mass
    // M_ring (d / R)³ / 2: the degeneracy that leaves the poles weak.
    let ring = ring_acceleration(&r, 39.5);
    let polar = tide_acceleration(&r, &Vector3::z());
    let equivalent = 0.5 * (TIDE_DISTANCE_AU / 39.5_f64).powi(3);
    let mismatch = (ring + equivalent * polar).norm() / ring.norm();
    eprintln!(
        "one Earth mass of ring = -{equivalent:.0} Earth masses of polar planet, to {mismatch:.3}"
    );
    assert!(mismatch < 0.03);
}

#[test]
fn marginalisation_matches_the_schur_complement() {
    // Thirty pseudo-random observations: the projected form used in the
    // survey against F_ss − F_sl F_ll⁻¹ F_ls.
    let mut state = 0x0002_4101_6348_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((state >> 11) as f64 / (1u64 << 53) as f64) - 0.5
    };
    let n_obs = 30;
    let mut body = BodyFisher::default();
    let mut design = DMatrix::<f64>::zeros(n_obs, N_ROW);
    for i in 0..n_obs {
        let mut row = [0.0; N_ROW];
        row.iter_mut().for_each(|x| *x = next());
        let sigma = 1.0 + next().abs();
        body.add(&row, sigma);
        for j in 0..N_ROW {
            design[(i, j)] = row[j] / sigma;
        }
    }
    let full = design.transpose() * &design;
    let local = full.view((0, 0), (N_LOCAL, N_LOCAL)).into_owned();
    let cross = full.view((0, N_LOCAL), (N_LOCAL, N_SHARED)).into_owned();
    let shared = full
        .view((N_LOCAL, N_LOCAL), (N_SHARED, N_SHARED))
        .into_owned();
    let schur = shared - cross.transpose() * local.try_inverse().unwrap() * cross;
    let ours = body.marginalised();
    let mut worst: f64 = 0.0;
    for i in 0..N_SHARED {
        for j in 0..N_SHARED {
            worst = worst.max((ours[(i, j)] - schur[(i, j)]).abs());
        }
    }
    eprintln!("largest difference {worst:.2e}");
    assert!(worst < 1.0e-10);
    // Three events (six measurements) cannot constrain seven parameters
    // and anything else: nothing is left.
    let mut starved = BodyFisher::default();
    for _ in 0..6 {
        let mut row = [0.0; N_ROW];
        row.iter_mut().for_each(|x| *x = next());
        starved.add(&row, 1.0);
    }
    assert!(starved.marginalised().norm() < 1.0e-18);
}

#[test]
fn kbo_floor_reproduces_its_three_published_numbers() {
    // Gomes et al. (2023), Table 4, "KBO floor": 0.053 / 0.066 / 0.071,
    // 100% of the sky below 0.125.
    let map = TidalFisher::empty().sky_map(6000, Some(&KboFloor::published()));
    let s = SkySummary::of(&map);
    eprintln!("floor alone: {s:?}");
    assert!((s.min - 0.053).abs() < 2.0e-4);
    assert!((s.median - 0.066).abs() < 2.0e-4);
    assert!((s.max - 0.071).abs() < 2.0e-4);
    assert_eq!(s.fraction_detected, 1.0);
}

#[test]
fn gaia_map_brackets_the_section_3_3_density() {
    // Section 3.3: 3500 × 10^(0.3 (m − 18)) deg⁻² within 10° of the
    // ecliptic, not counting crowded regions. The Gaia DR3 counts average
    // 8300 with a median cell of 1900; leaving out the cells above
    // 10,000 deg⁻² (the two Galactic-plane crossings) gives 2500.
    let law = gaia_density_deg2(18.0);
    assert_eq!(Stars::MeanLaw.density_deg2(0, 18.0), law);
    let mean = Stars::GaiaDr3.ecliptic_mean_deg2(18.0, 10.0);
    let mut cells = Vec::new();
    for lat in [-7.5_f64, -2.5, 2.5, 7.5] {
        for k in 0..72 {
            let lon = (2.5 + 5.0 * k as f64).to_radians();
            let b = lat.to_radians();
            let direction = Vector3::new(b.cos() * lon.cos(), b.cos() * lon.sin(), b.sin());
            cells.push(Stars::GaiaDr3.density_deg2(Stars::cell(&direction), 18.0));
        }
    }
    cells.sort_by(f64::total_cmp);
    let median = cells[cells.len() / 2];
    let sparse: Vec<f64> = cells.iter().copied().filter(|c| *c < 1.0e4).collect();
    let uncrowded = sparse.iter().sum::<f64>() / sparse.len() as f64;
    eprintln!(
        "G < 18 within 10 deg: law {law:.0}, map mean {mean:.0}, median {median:.0}, mean below 1e4 {uncrowded:.0}, peak {:.0}",
        cells[cells.len() - 1]
    );
    assert!(median < law && law < mean);
    assert!((mean / 8320.0 - 1.0).abs() < 0.02);
    assert!((uncrowded / law - 1.0).abs() < 0.35);
    // The slope between G = 16 and 19 is the paper's 0.3 dex/mag.
    let slope = (Stars::GaiaDr3.ecliptic_mean_deg2(19.0, 10.0)
        / Stars::GaiaDr3.ecliptic_mean_deg2(16.0, 10.0))
    .log10()
        / 3.0;
    eprintln!("slope {slope:.3} dex/mag (paper {GAIA_SLOPE})");
    assert!((slope - GAIA_SLOPE).abs() < 0.03);
    // Drawing magnitudes inverts the cumulative counts.
    for cell in [0, 500, 1000] {
        for u in [0.01, 0.3, 0.9] {
            let m = Stars::GaiaDr3.draw_magnitude(cell, 20.5, u);
            let back =
                Stars::GaiaDr3.density_deg2(cell, m) / Stars::GaiaDr3.density_deg2(cell, 20.5);
            assert!((back / u - 1.0).abs() < 1.0e-6, "cell {cell} u {u}: {back}");
        }
    }
}

#[test]
fn moon_brightening_passes_through_the_figure_2_readings() {
    // Fig. 2: n_b = n_star at G = 19.6 (new), 19.2 (quarter), 18.25 (full).
    for (phase, m_g) in [(0.0, 19.6), (0.5, 19.2), (1.0, 18.25)] {
        let factor = moon_sky_factor(phase);
        let implied = 19.6 - 2.5 * factor.log10();
        assert!((implied - m_g).abs() < 1.0e-9);
    }
}
