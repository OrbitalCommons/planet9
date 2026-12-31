//! Headline reproduction of Bucko, Soyuer & Zwick (2023), arXiv:2303.16830.
//!
//! The order-of-magnitude numbers of Section 2.2 reproduce. The MCMC
//! localisation of Section 3.2 is run as the paper describes it (HORIZONS
//! planets, the companion paper's cruise arc, the likelihood of Eq. 4, flat
//! priors, a stretch-move ensemble run to a Gelman-Rubin statistic of 1.1)
//! and does not: the posteriors are about three times wider than published
//! and scale linearly with the noise. Those tests assert what the model
//! gives, to a tolerance that covers the sampling scatter, and record the
//! ratio to the published value.
//!
//! The default suite runs one MCMC (the reference sky position at the
//! baseline) and takes the scalings from the Fisher forecast, which the
//! MCMC agrees with. The thirty MCMC runs behind Eq. (5) are in the
//! `#[ignore]`d test at the bottom.

use nalgebra::DMatrix;
use p9_2023_uranus_ranging::cruise::{
    fiducial_params, sphere_of_influence_au, Cruise, Model, Observer, I_D9, I_GM9, I_JUPITER,
    I_NEPTUNE, I_SATURN, I_SUN, I_URANUS,
};
use p9_2023_uranus_ranging::ephemeris::Ephemeris;
use p9_2023_uranus_ranging::estimates::{angular_shift_muas, direct_acceleration, displacement_m};
use p9_2023_uranus_ranging::forecast::{
    forecast, log_slope, mean_localisation, sensitivities, sky_sensitivities,
};
use p9_2023_uranus_ranging::posterior::{range_rate_noise, sample, Chains, Problem, SamplerConfig};
use p9_2023_uranus_ranging::reference::*;
use p9_2023_uranus_ranging::study::{localise, Eq5, CADENCES_DAYS, NOISE_FACTORS};
use p9_core::constants::{AU_KM, AU_M, DAY_S, MASS_JUPITER_SOLAR, MASS_URANUS_SOLAR};
use std::sync::OnceLock;

fn direct() -> &'static Vec<DMatrix<f64>> {
    static S: OnceLock<Vec<DMatrix<f64>>> = OnceLock::new();
    S.get_or_init(|| sky_sensitivities(Model::Direct))
}

/// The one MCMC of the default suite: (40°, −15°), daily, Cassini noise.
fn reference_chains() -> &'static Chains {
    static C: OnceLock<Chains> = OnceLock::new();
    C.get_or_init(|| localise(40.0, -15.0, SIGMA_A_CASSINI, 1, &SamplerConfig::REDUCED))
}

fn noise() -> f64 {
    range_rate_noise(SIGMA_A_CASSINI)
}

fn within(label: &str, ours: f64, expected: f64, tol: f64) {
    eprintln!("{label}: {ours:.4}");
    assert!(
        (ours / expected - 1.0).abs() < tol,
        "{label}: {ours} is not within {tol} of {expected}"
    );
}

#[test]
fn eq2_acceleration_from_planet_nine() {
    // 5.3e-13 m/s², two significant figures: 1%.
    let a9 = direct_acceleration(M9_EARTH, D9_AU);
    eprintln!("A9 = {a9:.3e} m/s^2 (paper {A9_M_S2:.1e})");
    assert!((a9 / A9_M_S2 - 1.0).abs() < 0.01);
}

#[test]
fn displacement_over_ten_years() {
    // "roughly ~20 km within ~10 yr": a t²/2 is 26 km, ratio 1.3. An
    // order-of-magnitude statement, held to 40%.
    let km = displacement_m(direct_acceleration(M9_EARTH, D9_AU), DISPLACEMENT_YEARS) / 1e3;
    eprintln!(
        "displacement {km:.1} km (paper ~{DISPLACEMENT_KM}), ratio {:.2}",
        km / DISPLACEMENT_KM
    );
    assert!((km / DISPLACEMENT_KM - 1.0).abs() < 0.4);
}

#[test]
fn cruise_arc_runs_from_jupiter_to_uranus() {
    // Fig. 1 and Section 2.3: tracking "begins from the moment it exits
    // Jupiter's sphere of influence and ends when it reaches Uranus",
    // 20 Dec 2035 to 12 Dec 2044. The companion paper (Zwick et al. 2022,
    // Section 2.1) starts "just outside Jupiter's sphere of influence
    // opposite to the Sun". Neither gives this mission's velocity; ours is
    // solved for and comes out at 17.1 km/s (the companion's own, different
    // Uranus arc leaves at 18.7 km/s).
    let p = fiducial_params(M9_EARTH, D9_AU, 40.0, -15.0);
    let cruise = Cruise::uranus_orbiter_and_probe(&p, Model::Direct);
    assert_eq!(cruise.duration_days(), 3280.0);
    let eph = Ephemeris::load();
    let (jupiter, uranus) = (eph.giant_position(0, 0.0), eph.giant_position(2, 3280.0));
    let soi_j = sphere_of_influence_au(jupiter.norm(), MASS_JUPITER_SOLAR);
    let soi_u = sphere_of_influence_au(uranus.norm(), MASS_URANUS_SOLAR);
    let trajectory = cruise.trajectory(&p);
    let (start, end) = (trajectory[0].0, trajectory[3280].0);
    eprintln!(
        "start {:.4} AU from Jupiter (SOI {soi_j:.4}), end {:.4} AU from Uranus (SOI {soi_u:.4})",
        (start - jupiter).norm(),
        (end - uranus).norm()
    );
    assert!(((start - jupiter).norm() / soi_j - 1.0).abs() < 1e-9);
    assert!(start.norm() > jupiter.norm());
    assert!(((end - uranus).norm() / soi_u - 1.0).abs() < 1e-6);
    let speed = cruise.v0.norm() * AU_KM / DAY_S;
    within("departure speed (km/s)", speed, 17.13, 0.01);
    // Heliocentric distance grows monotonically from 5.3 to 18 AU.
    assert!(trajectory.windows(2).all(|w| w[1].0.norm() > w[0].0.norm()));
}

#[test]
fn integrated_cruise_is_displaced_by_about_twenty_km() {
    // The same number from the integrator: the nine-year arc with and
    // without Planet 9 ends about 20 km apart.
    let with = fiducial_params(M9_EARTH, D9_AU, 40.0, -15.0);
    let mut without = with;
    without[I_GM9] = 0.0;
    let cruise = Cruise::uranus_orbiter_and_probe(&with, Model::Direct);
    let end_with = cruise.trajectory(&with).last().unwrap().0;
    let end_without = cruise.trajectory(&without).last().unwrap().0;
    let km = (end_with - end_without).norm() * AU_M / 1e3;
    eprintln!("end-of-cruise displacement {km:.1} km (paper ~{DISPLACEMENT_KM})");
    assert!((km / DISPLACEMENT_KM - 1.0).abs() < 0.25, "{km}");
}

#[test]
fn eq3_uranus_orbit_shift() {
    // Eq. (3) divides 220 m by 19.8 AU and prints 14 µas; that quotient is
    // 15.3 µas. The 200 m of the preceding sentence gives 13.9 µas, so the
    // printed result follows the text, not the equation as typeset.
    let from_text = angular_shift_muas(URANUS_SHIFT_TEXT_M, URANUS_DISTANCE_AU);
    let from_equation = angular_shift_muas(URANUS_SHIFT_M, URANUS_DISTANCE_AU);
    eprintln!("200 m: {from_text:.1} uas; 220 m: {from_equation:.1} uas; paper 14");
    assert!((from_text / URANUS_SHIFT_MUAS - 1.0).abs() < 0.02);
    assert!((from_equation / URANUS_SHIFT_MUAS - 1.094).abs() < 0.01);
}

#[test]
fn noise_convention_is_c_times_the_allan_deviation() {
    // Section 2.1: "the ranging uncertainty on the spacecraft's radial
    // velocity v_r can be expressed as Δv_r = cΔy₂"; Section 2.3:
    // "Σ := diag(σ_A²)". The companion paper has the same two statements
    // and adds that the signal is polluted "with a standard deviation given
    // by the Allan deviation of the link". So each point carries
    // c σ_A = 0.9 µm/s: no factor of two for the two-way link, and not the
    // 6e-13 of Eq. (1), which would be 0.18 mm/s.
    let per_point = range_rate_noise(SIGMA_A_CASSINI);
    eprintln!("range-rate error per point {per_point:.3e} m/s");
    assert!((per_point / 8.99e-7 - 1.0).abs() < 1e-3);
}

#[test]
fn mcmc_localisation_is_three_times_wider_than_published() {
    // DOES NOT REPRODUCE. One MCMC at the centre of the paper's five sky
    // positions, daily data, σ_A = 3e-15:
    //   Δα ours 0.48°, published k = 0.15°  (ratio 3.2)
    //   Δδ ours 0.97°, published k = 0.36°  (ratio 2.7)
    // The tolerance of 15% covers the sampling scatter at a Gelman-Rubin
    // statistic of 1.1 (repeat runs give 0.48-0.51° and 0.97-1.04°). The
    // five-position mean is in the ignored test.
    let chains = reference_chains();
    eprintln!(
        "{} steps, acceptance {:.2}, R {:.3}",
        chains.steps, chains.acceptance, chains.r_hat
    );
    assert!(chains.converged && chains.r_hat <= 1.1);
    let (ra, dec) = (chains.delta_ra_deg(), chains.delta_dec_deg());
    within("delta alpha (deg)", ra, 0.48, 0.15);
    within("delta delta (deg)", dec, 0.97, 0.15);
    let (r_ra, r_dec) = (ra / K_ALPHA_DEG, dec / K_DELTA_DEG);
    eprintln!("ratios to published: {r_ra:.2}, {r_dec:.2}");
    assert!((2.5..4.0).contains(&r_ra));
    assert!((2.2..3.3).contains(&r_dec));
    // Declination is the worse-determined angle, as published (0.36/0.15).
    assert!(dec > 1.5 * ra);
    // The paper's 0.2 deg² is the ±1σ box of its own k values.
    assert!((4.0 * K_ALPHA_DEG * K_DELTA_DEG / AREA_DEG2 - 1.0).abs() < 0.1);
    // The truth is recovered: the posterior mean is within one width.
    assert!((chains.mean(7) - 40.0).abs() < ra);
    assert!((chains.mean(8) + 15.0).abs() < dec);
}

#[test]
fn mcmc_agrees_with_the_fisher_forecast() {
    // The posterior is close to Gaussian in the angles, so replacing the
    // Fisher forecast by the sampler moves the widths by a few percent
    // only: Fisher 0.49° and 1.02° at this position.
    let p = fiducial_params(M9_EARTH, D9_AU, 40.0, -15.0);
    let cruise = Cruise::uranus_orbiter_and_probe(&p, Model::Direct);
    let f = forecast(&sensitivities(&cruise, &p), noise(), 1);
    let chains = reference_chains();
    within("Fisher delta alpha (deg)", f.delta_ra_deg(), 0.491, 0.02);
    within("Fisher delta delta (deg)", f.delta_dec_deg(), 1.018, 0.02);
    within(
        "MCMC / Fisher, alpha",
        chains.delta_ra_deg() / f.delta_ra_deg(),
        1.0,
        0.15,
    );
    within(
        "MCMC / Fisher, delta",
        chains.delta_dec_deg() / f.delta_dec_deg(),
        1.0,
        0.15,
    );
}

#[test]
fn section_3_1_which_masses_the_cruise_constrains() {
    // Qualitative statements of Section 3.1, read off the MCMC posterior in
    // units of σ₀ (the prior is flat over ±4σ₀):
    //  - "most sensitive to ... Jupiter and Uranus"; Uranus improved "by a
    //    factor of more than 100";
    //  - Sun and Saturn "a few times stronger" than Park et al. (2021);
    //  - "not very sensitive to the mass of Neptune within the assumed
    //    prior";
    //  - "an expected anti-correlation in masses of the Sun and Jupiter";
    //  - GM₉ and d₉ strongly correlated because the signal goes as
    //    GM₉/d₉².
    let c = reference_chains();
    let (sun, jup, sat, ura, nep) = (
        c.width(I_SUN),
        c.width(I_JUPITER),
        c.width(I_SATURN),
        c.width(I_URANUS),
        c.width(I_NEPTUNE),
    );
    eprintln!("GM in sigma_0: Sun {sun:.3} Jupiter {jup:.4} Saturn {sat:.3} Uranus {ura:.5} Neptune {nep:.2}");
    assert!(1.0 / ura > URANUS_GM_IMPROVEMENT, "Uranus {ura}");
    assert!(1.0 / jup > URANUS_GM_IMPROVEMENT, "Jupiter {jup}");
    assert!((1.5..10.0).contains(&(1.0 / sun)), "Sun {sun}");
    assert!((1.5..10.0).contains(&(1.0 / sat)), "Saturn {sat}");
    // A flat prior of half-width 4 has a central 68% half-width of 2.73.
    assert!(nep > 2.4, "Neptune {nep} should stay at its prior");
    let sun_jupiter = c.correlation(I_SUN, I_JUPITER);
    let mass_distance = c.correlation(I_GM9, I_D9);
    eprintln!("correlations: Sun-Jupiter {sun_jupiter:.2}, GM9-d9 {mass_distance:.3}");
    assert!(sun_jupiter < -0.5, "{sun_jupiter}");
    assert!(mass_distance > 0.99, "{mass_distance}");
    // Section 3.1: GM₉ and d₉ "constrained by a factor of 10 better" than
    // Scholtz & Unwin (2020). Ours: ±2 Earth masses and ±70 AU, not much
    // inside the prior of 1-10 Earth masses and 200-1000 AU.
    eprintln!(
        "Planet 9: mass +-{:.2} Earth masses, distance +-{:.0} AU",
        c.width(I_GM9),
        c.width(I_D9)
    );
    within("mass width (Earth masses)", c.width(I_GM9), 1.95, 0.2);
    within("distance width (AU)", c.width(I_D9), 68.0, 0.2);
}

#[test]
fn fisher_noise_scaling_is_linear_not_the_published_power() {
    // Reduced version of the b1 part of the ignored test. DOES NOT
    // REPRODUCE: published b1 = 1.04 (Δα) and 1.51 (Δδ), area ∝ σ_A^2.5 and
    // 0.01 deg² for a three-fold better link. The Fisher forecast is linear
    // in the noise apart from the priors: 0.87 and 0.98, area ∝ σ_A^1.85,
    // 0.28 deg² at three-fold (ratio 28). The MCMC gives the same.
    let widths: Vec<(f64, f64)> = NOISE_FACTORS
        .iter()
        .map(|f| mean_localisation(direct(), noise() / f, 1))
        .collect();
    let x: Vec<f64> = NOISE_FACTORS.iter().map(|f| 1.0 / f).collect();
    let b1_ra = log_slope(&x, &widths.iter().map(|w| w.0).collect::<Vec<_>>());
    let b1_dec = log_slope(&x, &widths.iter().map(|w| w.1).collect::<Vec<_>>());
    eprintln!("b1: ours {b1_ra:.2}, {b1_dec:.2}; paper {B1_ALPHA}, {B1_DELTA}");
    within("delta alpha (deg)", widths[0].0, 0.50, 0.05);
    within("delta delta (deg)", widths[0].1, 1.00, 0.05);
    within("b1 alpha", b1_ra, 0.87, 0.05);
    within("b1 delta", b1_dec, 0.98, 0.05);
    assert!(b1_ra <= 1.0 + 1e-6 && b1_dec <= 1.0 + 1e-6);
    let area3 = 4.0 * widths[1].0 * widths[1].1;
    eprintln!(
        "three-fold better link: {area3:.3} deg^2 (paper {AREA_3X_DEG2}), ratio {:.0}",
        area3 / AREA_3X_DEG2
    );
    within("area at three-fold", area3, 0.276, 0.10);
    // The paper's 0.01 deg² is its own Eq. (6): 0.2 x 3^-2.5.
    assert!((AREA_DEG2 * 3.0_f64.powf(-AREA_EXPONENT_SIGMA) / AREA_3X_DEG2 - 1.28).abs() < 0.01);
}

#[test]
fn fisher_cadence_scaling() {
    // Reduced version of the b2 part of the ignored test. Published
    // b2 = 0.40 (Δα) and 0.71 (Δδ). Thinning white-noise data by N costs
    // sqrt(N), so a Fisher forecast gives 0.5 less the help of the priors:
    // 0.44 and 0.49. Δα agrees to 10%; Δδ is shallower than published
    // (ratio 0.69).
    let widths: Vec<(f64, f64)> = CADENCES_DAYS
        .iter()
        .map(|&c| mean_localisation(direct(), noise(), c))
        .collect();
    let x: Vec<f64> = CADENCES_DAYS.iter().map(|&c| c as f64).collect();
    let b2_ra = log_slope(&x, &widths.iter().map(|w| w.0).collect::<Vec<_>>());
    let b2_dec = log_slope(&x, &widths.iter().map(|w| w.1).collect::<Vec<_>>());
    eprintln!("b2: ours {b2_ra:.2}, {b2_dec:.2}; paper {B2_ALPHA}, {B2_DELTA}");
    within("b2 alpha", b2_ra, 0.44, 0.05);
    within("b2 delta", b2_dec, 0.49, 0.05);
    assert!((b2_ra / B2_ALPHA - 1.0).abs() < 0.2);
    for ((days, pub_ra, pub_dec), (ra, dec)) in BOUNDS_DEG.iter().zip(&widths) {
        eprintln!(
            "every {days} d: ours {ra:.2}, {dec:.2} deg; paper bounds {pub_ra}, {pub_dec}; ratios {:.1}, {:.1}",
            ra / pub_ra,
            dec / pub_dec
        );
        // Weekly and monthly declination land within a factor 2 of the
        // published bounds; everything within a factor 5.5.
        assert!(ra / pub_ra < 5.5 && dec / pub_dec < 5.5);
    }
}

#[test]
fn tide_only_signal_is_an_order_of_magnitude_weaker() {
    // OURS ONLY, not a published number. If Planet 9 pulls on the Sun (and
    // with it the Earth and the antenna) as well as on the spacecraft, only
    // the tide remains and the same forecast gives several degrees in α and
    // tens of degrees in δ. At that width the Fisher matrix is outside its
    // linear range, so this is an indication, asserted only as "more than
    // five times worse".
    let tidal = sky_sensitivities(Model::Tidal);
    let (ra_t, dec_t) = mean_localisation(&tidal, noise(), 1);
    let (ra, dec) = mean_localisation(direct(), noise(), 1);
    eprintln!("tide only: {ra_t:.1}, {dec_t:.1} deg against {ra:.2}, {dec:.2} deg");
    assert!(ra_t > 5.0 * ra && dec_t > 5.0 * dec);
}

#[test]
fn the_earths_motion_carries_the_localisation() {
    // OURS ONLY. The paper says "the Earth-spacecraft radio link" and does
    // not say whether its simulated signal includes the Earth's motion. It
    // matters: a radial velocity measured from the Sun gives a Fisher
    // forecast of 13° and 35° at (40°, −15°) against 0.49° and 1.02° from
    // the Earth (outside the linear range, so asserted only as "more than
    // ten times worse"). Reading the signal as heliocentric would move us
    // further from the published widths, not closer.
    let p = fiducial_params(M9_EARTH, D9_AU, 40.0, -15.0);
    let width = |observer: Observer| {
        let cruise = Cruise::with_observer(&p, Model::Direct, observer);
        let f = forecast(&sensitivities(&cruise, &p), noise(), 1);
        (f.delta_ra_deg(), f.delta_dec_deg())
    };
    let (earth, sun) = (width(Observer::Earth), width(Observer::Sun));
    eprintln!("from the Sun {sun:.1?} deg, from the Earth {earth:.2?} deg");
    assert!(sun.0 > 10.0 * earth.0 && sun.1 > 10.0 * earth.1);
}

#[test]
#[ignore = "one more MCMC, about a minute"]
fn noisy_ground_truth_moves_the_centre_not_the_width() {
    // Eq. (4) compares with the noise-free fiducial signal. The companion
    // paper pollutes the signal with one noise realisation. Doing so here
    // shifts the posterior mean by about one width and leaves the widths
    // at 0.50° and 1.03° (noise-free: 0.48° and 0.97°), so the choice does
    // not bear on the factor of three.
    let truth = fiducial_params(M9_EARTH, D9_AU, 40.0, -15.0);
    let cruise = Cruise::uranus_orbiter_and_probe(&truth, Model::Direct);
    let problem = Problem::new(cruise, truth, SIGMA_A_CASSINI, 1, Some(11));
    let chains = sample(&problem, &SamplerConfig::REDUCED);
    eprintln!(
        "noisy ground truth: mean ({:.2}, {:.2}), widths {:.3}, {:.3} deg, R {:.3}",
        chains.mean(7),
        chains.mean(8),
        chains.delta_ra_deg(),
        chains.delta_dec_deg(),
        chains.r_hat
    );
    assert!(chains.converged);
    within("delta alpha (deg)", chains.delta_ra_deg(), 0.50, 0.15);
    within("delta delta (deg)", chains.delta_dec_deg(), 1.03, 0.15);
    assert!((chains.mean(7) - 40.0).abs() < 3.0 * chains.delta_ra_deg());
    assert!((chains.mean(8) + 15.0).abs() < 3.0 * chains.delta_dec_deg());
}

#[test]
#[ignore = "thirty MCMC runs, about thirteen minutes on six threads"]
fn eq5_localisation_and_scalings_from_the_mcmc() {
    // Eq. (5), Eq. (6) and Section 3.2 as the paper computes them: an MCMC
    // at each of the five sky positions for σ_A^Cass divided by 1, 3, 10,
    // 30 (daily) and for daily, weekly and monthly data (Cassini noise);
    // widths averaged over the positions; power laws fitted to the
    // averages. The numbers asserted are those of the run recorded in
    // `src/lib.rs`; the tolerances cover the sampling scatter.
    let study = Eq5::run(&SamplerConfig::PAPER);
    for (factor, w) in NOISE_FACTORS.iter().zip(&study.by_noise) {
        eprintln!(
            "sigma_A / {factor}: {:.4}, {:.4} deg, box {:.4} deg^2, worst R {:.3}, converged {}",
            w.delta_ra_deg,
            w.delta_dec_deg,
            w.box_area_deg2(),
            w.worst_r_hat,
            w.converged
        );
        assert!(w.converged);
    }
    for (days, w) in CADENCES_DAYS.iter().zip(&study.by_cadence) {
        eprintln!(
            "every {days} d: {:.3}, {:.3} deg, worst R {:.3}, converged {}",
            w.delta_ra_deg, w.delta_dec_deg, w.worst_r_hat, w.converged
        );
    }
    let (k, b1, b2) = (study.k(), study.b1(), study.b2());
    let area = study.by_noise[0].box_area_deg2();
    let area3 = study.by_noise[1].box_area_deg2();
    eprintln!(
        "k: {:.3}, {:.3} (paper {K_ALPHA_DEG}, {K_DELTA_DEG})",
        k.0, k.1
    );
    eprintln!(
        "b1: {:.3}, {:.3} (paper {B1_ALPHA}, {B1_DELTA})",
        b1.0, b1.1
    );
    eprintln!(
        "b2: {:.3}, {:.3} (paper {B2_ALPHA}, {B2_DELTA})",
        b2.0, b2.1
    );
    eprintln!(
        "box {area:.3} deg^2 (paper {AREA_DEG2}); three-fold {area3:.4} (paper {AREA_3X_DEG2})"
    );

    // DOES NOT REPRODUCE: k is 0.50° and 0.98°, 3.3 and 2.7 times the
    // published 0.15° and 0.36°, and the box 1.96 deg², ten times 0.2.
    within("k alpha (deg)", k.0, EQ5_OURS.k.0, 0.10);
    within("k delta (deg)", k.1, EQ5_OURS.k.1, 0.10);
    within("box area (deg^2)", area, EQ5_OURS.area, 0.20);
    assert!((2.5..4.0).contains(&(k.0 / K_ALPHA_DEG)));
    assert!((2.2..3.3).contains(&(k.1 / K_DELTA_DEG)));
    // DOES NOT REPRODUCE: both noise exponents are just below one (0.86
    // and 0.97 against 1.04 and 1.51); the published Δδ ∝ σ_A^1.51 does
    // not appear, and a three-fold better link gives a box of 0.28 deg²,
    // 28 times the published 0.01.
    within("b1 alpha", b1.0, EQ5_OURS.b1.0, 0.05);
    within("b1 delta", b1.1, EQ5_OURS.b1.1, 0.05);
    assert!(b1.1 < 1.1);
    within(
        "box area at three-fold (deg^2)",
        area3,
        EQ5_OURS.area3,
        0.20,
    );
    // Cadence: b2 for Δα is 0.45 against 0.40 (within the 20% asserted);
    // for Δδ 0.50 against 0.71, shallower than published.
    assert!((b2.0 / B2_ALPHA - 1.0).abs() < 0.2);
    within("b2 alpha", b2.0, EQ5_OURS.b2.0, 0.10);
    within("b2 delta", b2.1, EQ5_OURS.b2.1, 0.10);
}

/// The ignored test's own results, as measured.
struct Eq5Ours {
    k: (f64, f64),
    b1: (f64, f64),
    b2: (f64, f64),
    area: f64,
    area3: f64,
}

const EQ5_OURS: Eq5Ours = Eq5Ours {
    k: (0.502, 0.979),
    b1: (0.864, 0.971),
    b2: (0.448, 0.502),
    area: 1.965,
    area3: 0.282,
};
