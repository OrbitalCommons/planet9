//! The reduced dynamical experiment of the default suite: the stored
//! Cluster1 checkpoint (t = 5.15 Myr, from the full run of
//! `tests/paper_scale.rs`) integrated through the closest encounter of
//! Cluster2 (t ≃ 5.17 Myr) with the planets, the cluster tide and the other
//! cluster stars, for three encounter distances and four geometries drawn
//! from the Sect. 2 recipe (the paper's geometry is not published).
//!
//! The samples are small (a dozen detached SDOs per distance), so counts are
//! asserted in bands around what the model gives. The seeds are fixed and the
//! runs are deterministic on one platform.

use p9_2023_radial_distribution::census::{detached_sdos, select, Body};
use p9_2023_radial_distribution::des::{
    des_detached_a, fraction_above, ks_test, weighted_a, KsResult,
};
use p9_2023_radial_distribution::encounter::CLUSTER2_STAR_D_AU;
use p9_2023_radial_distribution::experiment::{
    close_star, cluster1_history, cold_classical_excitation, encounter_window, geometry_ensemble,
    stored_checkpoint, window_ensemble, FULL_RUN_N_DISK, FULL_RUN_STAR_SEED, NOMINAL_GEOMETRY,
};
use p9_2023_radial_distribution::nbody::{Settings, System};
use p9_2023_radial_distribution::stars::Star;
use std::sync::OnceLock;

/// Encounter distances tried, au. 175 au is the published one.
const D_SCAN_AU: [f64; 3] = [100.0, CLUSTER2_STAR_D_AU, 300.0];
/// Geometries per distance.
const N_GEOMETRIES: usize = 4;
const GEOMETRY_SEED: u64 = 7;

struct Fixture {
    checkpoint: System,
    history: Vec<Star>,
    control: System,
    scan: Vec<(f64, Vec<System>)>,
}

fn fixture() -> &'static Fixture {
    static FIXTURE: OnceLock<Fixture> = OnceLock::new();
    FIXTURE.get_or_init(|| {
        let checkpoint = stored_checkpoint();
        let history = cluster1_history(FULL_RUN_STAR_SEED);
        let settings = Settings::default();
        let control = encounter_window(&checkpoint, &history, None, &settings);
        let scan = window_ensemble(
            &checkpoint,
            &history,
            &D_SCAN_AU,
            &geometry_ensemble(N_GEOMETRIES, GEOMETRY_SEED),
            &settings,
        );
        Fixture {
            checkpoint,
            history,
            control,
            scan,
        }
    })
}

fn runs_at(d_au: f64) -> &'static [System] {
    &fixture().scan.iter().find(|s| s.0 == d_au).expect("d").1
}

/// Detached SDOs (60 < a < `a_max`, 35 < q < 50 au) at one distance, pooled
/// over geometries.
fn pooled_detached(d_au: f64, a_max: f64) -> Vec<Body> {
    runs_at(d_au)
        .iter()
        .flat_map(|s| detached_sdos(s, a_max))
        .collect()
}

/// Bodies with q > 35 au in a semimajor-axis range.
fn decoupled(system: &System, a_range: (f64, f64)) -> usize {
    select(system, a_range, (35.0, f64::INFINITY)).len()
}

/// K-S test of the DES detached SDOs with 60 < a < `a_max` against the
/// DES-biased model at `d_au`.
fn ks(d_au: f64, a_max: f64) -> KsResult {
    ks_test(
        &des_detached_a(a_max),
        &weighted_a(&pooled_detached(d_au, a_max), true),
    )
}

/// The stored state: 171 bodies with a > 45 au out of 1200 planetesimals.
/// 53 are scattering SDOs (60 < a < 500 au, q < 35 au), none is a detached
/// SDO, and 36 (3.0% of the disk) are already decoupled Fernández cloud
/// objects (250 < a < 5000 au, q > 35 au). Exact: no integration involved.
#[test]
fn checkpoint_census() {
    let ck = &fixture().checkpoint;
    assert_eq!(ck.particles.len(), 171);
    assert_eq!(select(ck, (60.0, 500.0), (0.0, 35.0)).len(), 53);
    assert_eq!(detached_sdos(ck, 500.0).len(), 0);
    assert_eq!(decoupled(ck, (250.0, 5000.0)), 36);
}

/// Sect. 3 (Fig. 7): without the close encounter the detached SDOs stay
/// compact. Through the window, Cluster1 makes no detached SDO at
/// 60 < a < 500 au and no decoupled body at 50 < a < 250 au.
#[test]
fn no_close_star_no_detached_sdos() {
    let control = &fixture().control;
    assert_eq!(detached_sdos(control, 500.0).len(), 0);
    assert_eq!(decoupled(control, (50.0, 250.0)), 0);
}

/// Table 1: the scattered disk (50–250 au) holds 0.34% of the 4–30 au bodies
/// in Cluster2 against 0.17% in Galaxy and 0.19% in Cluster1; the excess,
/// 0.15–0.17%, is what the close encounter implants. Ours: the bodies the
/// 175 au encounter decouples (q > 35 au) at 50–250 au are 0.33% of the disk
/// averaged over four geometries (16 bodies in 4 × 1200; 2, 3, 7 and 4 per
/// geometry), ratio 2.0 to the published excess. Asserted as found, band
/// 0.2–0.5%. Blocked by the unpublished speed and orientation of the star,
/// across which the yield varies severalfold, and by the 4.6 Gyr of erosion
/// not integrated.
#[test]
fn close_encounter_implants_detached_sdos() {
    let runs = runs_at(CLUSTER2_STAR_D_AU);
    let count: usize = runs.iter().map(|s| decoupled(s, (50.0, 250.0))).sum();
    let pct = 100.0 * count as f64 / (runs.len() * FULL_RUN_N_DISK) as f64;
    assert!((0.2..0.5).contains(&pct), "implanted = {pct:.3}%");
    let ratio = pct / 0.17;
    assert!((1.2..3.0).contains(&ratio), "ratio = {ratio:.2}");
    // Every geometry implants at least one.
    assert!(runs.iter().all(|s| decoupled(s, (50.0, 250.0)) >= 1));
}

/// Sect. 3 (Fig. 6): "the radial profile of detached SDOs is more extended
/// in the cluster simulations". The 175 au encounter makes 13 detached SDOs
/// over four geometries, from 70 to 333 au; 9 of them have a > 100 au. In
/// the 60–200 au box of Fig. 8 the fraction beyond 100 au is 3 of 7
/// intrinsically and 0.05 after the DES-like bias, against 24 of 92 (0.26)
/// in DES. Asserted as found.
#[test]
fn implanted_radial_profile() {
    let det = pooled_detached(CLUSTER2_STAR_D_AU, 500.0);
    assert!((9..=18).contains(&det.len()), "n = {}", det.len());
    let beyond = det.iter().filter(|b| b.a > 100.0).count();
    assert!(2 * beyond > det.len(), "{beyond} of {}", det.len());
    let box200 = pooled_detached(CLUSTER2_STAR_D_AU, 200.0);
    let intrinsic = fraction_above(&weighted_a(&box200, false), 100.0);
    let biased = fraction_above(&weighted_a(&box200, true), 100.0);
    assert!((0.25..0.6).contains(&intrinsic), "intrinsic {intrinsic:.3}");
    assert!((0.01..0.15).contains(&biased), "biased {biased:.3}");
    let des = des_detached_a(200.0);
    let des_fraction = des.iter().filter(|&&a| a > 100.0).count() as f64 / des.len() as f64;
    assert!((des_fraction - 0.261).abs() < 0.001);
}

/// Sect. 3 (Figs. 8, 9): the K-S test of Cluster2 against the DES detached
/// SDOs gives 84% (60 < a < 200 au) and 82% (60 < a < 500 au). Ours, with
/// the DES-like bias: 40% and 49% (ratios 0.47 and 0.60). Like the paper's,
/// they do not reject the model, but they carry little weight: the biased
/// model has an effective sample of 4 bodies. Tolerance: asserted as found,
/// 0.2–0.7. Not reproduced to the published values; blocked by the sample
/// (the paper has 10^6 planetesimals and the resonant dropouts of Stage 2
/// migration, this run 1200 and none), the unpublished geometry, and
/// DESTNOSIM's pointing history.
#[test]
fn ks_against_des() {
    let k200 = ks(CLUSTER2_STAR_D_AU, 200.0);
    let k500 = ks(CLUSTER2_STAR_D_AU, 500.0);
    assert!(
        (0.2..0.7).contains(&k200.p),
        "p(60-200) = {:.3} vs 0.84",
        k200.p
    );
    assert!(
        (0.2..0.7).contains(&k500.p),
        "p(60-500) = {:.3} vs 0.82",
        k500.p
    );
    assert!(k200.n_eff < 6.0 && k500.n_eff < 6.0);
}

/// The encounter distance that best matches. Paper: d ≃ 175 au (the one
/// close encounter tried). Ours, among 100, 175 and 300 au with the same
/// four geometries: the K-S probability against DES over 60–500 au is 0.026,
/// 0.49 and 0.0009, so 175 au is the best of the three; over 60–200 au it is
/// 0.029 and 0.40, and 300 au leaves no body in the box. The yield falls
/// with distance: 34, 13 and 4 detached SDOs.
///
/// This ranking does not survive more geometries. The ignored
/// `encounter_distance_scan` (16 geometries, seven distances) puts the best
/// 60–500 au probability at 140 au (0.23) with 175 au at 0.10, and does not
/// separate 75–175 au; only 500 au is excluded. What holds in both is the
/// falling yield, and that the implanted fraction matches Table 1 near
/// 175–220 au.
#[test]
fn best_encounter_distance() {
    let p500: Vec<f64> = D_SCAN_AU.iter().map(|&d| ks(d, 500.0).p).collect();
    assert!(
        p500[1] > 0.2 && p500[0] < 0.1 && p500[2] < 0.01,
        "60-500 p-values {p500:.4?}"
    );
    assert!(ks(D_SCAN_AU[0], 200.0).p < 0.1);
    assert!(pooled_detached(D_SCAN_AU[2], 200.0).is_empty());
    let yields: Vec<usize> = D_SCAN_AU
        .iter()
        .map(|&d| pooled_detached(d, 500.0).len())
        .collect();
    assert!(
        yields[0] > yields[1] && yields[1] > yields[2],
        "yields {yields:?}"
    );
}

/// Sect. 4 (Fig. 11): "the inclination excitation of CCs in Cluster2
/// simulations was found to be delta i ∼ 1 deg (there is some variability
/// with the geometry of the closest stellar encounter)". Ours, 200 test Cold
/// Classicals through the window with the nominal geometry: the star changes
/// the inclination vector by 0.78° on average (ratio 0.78), and the mean
/// inclination from 1.84° to 1.92°. Tolerance 50% for an order-of-magnitude
/// quote with an unpublished geometry.
#[test]
fn cold_classical_excitation_by_the_close_star() {
    let f = fixture();
    let cc = cold_classical_excitation(
        &f.checkpoint,
        &f.history,
        close_star(CLUSTER2_STAR_D_AU, &NOMINAL_GEOMETRY),
        200,
        11,
        &Settings::default(),
    );
    assert!(
        (cc.delta_i_deg - 1.0).abs() < 0.5,
        "delta i = {:.3} deg",
        cc.delta_i_deg
    );
    assert!(cc.mean_i_with_deg - cc.mean_i_without_deg < 0.3, "{cc:?}");
}
