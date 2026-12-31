//! Zeebe (2026), arXiv:2612.02363: the four Table 2 flyby ensembles at the
//! paper's 120 sequences per set, integrating every star with b < 2,500 AU
//! (the crate's default suite, under a minute), and Appendix C's HD 7977
//! passage with the Gaia DR3 geometry. The b < 10⁴ AU paper-scale cut and
//! the ten-times-larger sample are the crate's ignored tests and are not
//! repeated here.

use p9_2026_orbit_disruption::ensemble::{EnsembleConfig, EnsembleResult, run_ensemble};
use p9_2026_orbit_disruption::hd7977::{hd7977_shifts_rotated, largest_shift};
use p9_2026_orbit_disruption::population::StellarPopulation;
use p9_2026_orbit_disruption::reference::{
    DA9_MAX_AU, DA9_MIN_AU, F_SPAN, F_STAR_RECENT, HD7977_DA_AU, HD7977_DE, HD7977_DI_DEG, N_CE,
    N_EJECTED, N_RUNS,
};
use serde_json::{Value, json};

/// Flyby sequences per set (Section 2) and the default impact cut (AU).
const N_SEQUENCES: usize = 120;
const B_MAX_AU: f64 = 2_500.0;
const LABELS: [&str; 4] = ["G01-500", "G01-700", "H87-700", "R02-700"];

/// The four sets, seeded as in the crate's headline tests (one seed per set,
/// so the sets draw independent geometries).
fn sets() -> [EnsembleResult; 4] {
    let seeded = |k: u64, cfg: EnsembleConfig| EnsembleConfig {
        seed: cfg.seed + 1_000_003 * k,
        ..cfg
    };
    let (g01, h87, r02) = (
        StellarPopulation::g01(),
        StellarPopulation::h87(),
        StellarPopulation::r02(),
    );
    [
        run_ensemble(
            &seeded(0, EnsembleConfig::set_500(N_SEQUENCES, B_MAX_AU)),
            &g01,
        ),
        run_ensemble(
            &seeded(1, EnsembleConfig::set_700(N_SEQUENCES, B_MAX_AU)),
            &g01,
        ),
        run_ensemble(
            &seeded(2, EnsembleConfig::set_700(N_SEQUENCES, B_MAX_AU)),
            &h87,
        ),
        run_ensemble(
            &seeded(3, EnsembleConfig::set_700(N_SEQUENCES, B_MAX_AU)),
            &r02,
        ),
    ]
}

pub fn export() -> Value {
    let sets = sets();
    let rows: Vec<Value> = sets
        .iter()
        .enumerate()
        .map(|(k, r)| {
            // 1σ Poisson error of the difference of the two fractions.
            let sd = ((N_CE[k] as f64).sqrt() / N_RUNS as f64)
                .hypot((r.n_ce() as f64).sqrt() / r.n_kept() as f64);
            json!({
                "set":LABELS[k],"a9_au":r.config.orbit.a_au,
                "n_ce":r.n_ce(),"n_kept":r.n_kept(),"f":r.f_span(),
                "published_n_ce":N_CE[k],"published_n":N_RUNS,"published_f":F_SPAN[k],
                "ratio":r.f_span() / F_SPAN[k],"sigma_low":(F_SPAN[k] - r.f_span()) / sd,
                "n_ce_recent":r.n_ce_recent(),"f_star":r.f_star_recent(),
                "published_f_star":F_STAR_RECENT[k],
                "n_ejected":r.n_ejected(),"n_discarded":r.n_discarded(),
                "min_da_au":r.min_da_au(),"max_da_au":r.max_da_au()
            })
        })
        .collect();
    // Every close encounter: impact parameter and the δ shift, in units of
    // the initial a9 (the threshold is 10%).
    let encounters: Vec<Value> = sets
        .iter()
        .enumerate()
        .flat_map(|(k, r)| {
            let a9 = r.config.orbit.a_au;
            r.close_encounters().map(move |c| {
                json!({"set":LABELS[k],"b_au":c.b_au,"delta_frac":c.delta_au / a9,
                       "da_au":c.da_au,"t_gyr":c.t_gyr,"mass_solar":c.mass_solar})
            })
        })
        .collect();
    let ours: usize = sets.iter().map(|r| r.n_ce()).sum();
    let runs: usize = sets.iter().map(|r| r.n_kept()).sum();
    let published: usize = N_CE.iter().sum();
    let pooled = ours as f64 / runs as f64;
    let pooled_published = published as f64 / (4 * N_RUNS) as f64;
    let recent: usize = sets.iter().map(|r| r.n_ce_recent()).sum();
    let published_recent: f64 = F_STAR_RECENT.iter().map(|f| f * N_RUNS as f64).sum();
    let hd = largest_shift(&hd7977_shifts_rotated(0.0));
    json!({
        "sets":rows,"encounters":encounters,"threshold_frac":sets[0].config.threshold_frac,
        "b_max_au":B_MAX_AU,"n_sequences":N_SEQUENCES,
        "n_ce_total":ours,"n_runs_total":runs,"published_n_ce_total":published,
        "published_n_runs_total":4 * N_RUNS,
        "f_pooled":pooled,"published_f_pooled":pooled_published,
        "pooled_ratio":pooled / pooled_published,
        "pooled_sigma_low":(published as f64 - ours as f64) / ((published + ours) as f64).sqrt(),
        "n_ce_recent_total":recent,"published_n_ce_recent_total":published_recent.round(),
        "n_ejected_total":sets.iter().map(|r| r.n_ejected()).sum::<usize>(),
        "published_n_ejected":N_EJECTED,
        "min_da_au":sets.iter().map(|r| r.min_da_au()).fold(0.0, f64::min),
        "max_da_au":sets.iter().map(|r| r.max_da_au()).fold(0.0, f64::max),
        "published_min_da_au":DA9_MIN_AU,"published_max_da_au":DA9_MAX_AU,
        "hd7977":{"da_au":hd.da_au,"de":hd.de,"di_deg":hd.di_deg,
                  "published_da_au_max":HD7977_DA_AU,"published_de_max":HD7977_DE,
                  "published_di_deg_max":HD7977_DI_DEG},
        "scope":"120 sequences per set, stars with b < 2,500 AU; δ from Jacobi elements"
    })
}
