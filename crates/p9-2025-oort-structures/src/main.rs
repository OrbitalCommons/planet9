//! Prints every reproduced number of Torres (2025), arXiv:2510.23653, next to
//! the published one.
//!
//! ```text
//! cargo run --release -p p9-2025-oort-structures                  # analytic + single flybys (~25 min on 6 threads)
//! cargo run --release -p p9-2025-oort-structures -- cluster extended 12 8
//! cargo run --release -p p9-2025-oort-structures -- cluster compact 6 16
//! ```
//!
//! The cluster runs take about half an hour each on 6 threads; their
//! encounter histories are statistical stand-ins, not the paper's.

use std::time::Instant;

use p9_core::initial_conditions::planets::giant_planets_j2000;

use p9_2025_oort_structures::cluster_run::{run_ensemble, Ensemble, Settings};
use p9_2025_oort_structures::flyby::{Disk, Encounter, Outcome, V_INF_KMS};
use p9_2025_oort_structures::planet_flyby::run_with_planets;
use p9_2025_oort_structures::planets::{compact_planets, planet_orbit, Model, COMPACT_PLANET_A_AU};
use p9_2025_oort_structures::size_distribution::SizeDistribution;
use p9_2025_oort_structures::{
    APPENDIX_COMPACT_Q_AU, APPENDIX_EXTENDED_Q_AU, APPENDIX_MASSES_MSUN, COMPACT_1_Q_AU,
    COMPACT_DISK_AU, COMPACT_N_REGIONS_AU, EXTENDED_1_DISK_AU, EXTENDED_1_Q_AU, EXTENDED_DISK_AU,
    INCLINATIONS_DEG, INNER_OORT_CLOUD_AU, ISO_DISK_MASS_EARTH, N_PARTICLES_APPENDIX,
    N_PARTICLES_SINGLE, PLANET_SEED, PUBLISHED_APPENDIX_COMPACT_FEJ,
    PUBLISHED_APPENDIX_COMPACT_VINF_KMS, PUBLISHED_APPENDIX_EXTENDED_FEJ,
    PUBLISHED_APPENDIX_EXTENDED_VINF_KMS, PUBLISHED_COMPACT_1_FAMILIES, PUBLISHED_COMPACT_1_FEJ,
    PUBLISHED_COMPACT_1_VINF_KMS, PUBLISHED_COMPACT_N, PUBLISHED_EXTENDED_1_FEJ,
    PUBLISHED_EXTENDED_1_IOC, PUBLISHED_EXTENDED_N, PUBLISHED_ISO_YIELDS,
    PUBLISHED_N_PER_EARTH_MASS,
};

const SEED: u64 = 2025;

fn encounter(mass: f64, q: f64, inc: f64) -> Encounter {
    Encounter {
        mass_msun: mass,
        q_au: q,
        v_inf_kms: V_INF_KMS,
        inc_deg: inc,
    }
}

fn disk(edges: (f64, f64), n: usize) -> Disk {
    Disk {
        a_in: edges.0,
        a_out: edges.1,
        n,
        seed: SEED,
    }
}

fn vinf(out: &Outcome) -> String {
    out.median_v_inf_kms()
        .map_or("  - ".to_string(), |v| format!("{v:.2}"))
}

fn planets_line(out: &Outcome) -> String {
    out.planets
        .iter()
        .map(|b| {
            let (a, e) = planet_orbit(b);
            format!("{} a {a:.2} e {e:.3}", &b.name[..1])
        })
        .collect::<Vec<_>>()
        .join(", ")
}

fn single_flybys() {
    let extended = giant_planets_j2000();
    let compact = compact_planets(PLANET_SEED);

    println!(
        "\nSect. 3.1.1 Extended 1: 1 M_sun at {EXTENDED_1_Q_AU} au, disk {EXTENDED_1_DISK_AU:?} au, {N_PARTICLES_SINGLE} particles"
    );
    println!("  i     f_ej: published / no planets / planets     inner OC: published / no planets / planets");
    for (inc, published) in INCLINATIONS_DEG.iter().zip(PUBLISHED_EXTENDED_1_FEJ) {
        let enc = encounter(1.0, EXTENDED_1_Q_AU, *inc);
        let d = disk(EXTENDED_1_DISK_AU, N_PARTICLES_SINGLE);
        let before = enc.run(&d);
        let after = run_with_planets(&enc, 0.0, &d, &extended);
        let ioc = PUBLISHED_EXTENDED_1_IOC
            .iter()
            .find(|(i, _)| i == inc)
            .map_or("  -  ".to_string(), |(_, p)| format!("{p:.3}"));
        let (lo, hi) = INNER_OORT_CLOUD_AU;
        println!(
            "  {inc:>2}°   {published:.3} / {:.3} / {:.3}                         {ioc} / {:.3} / {:.3}   v_inf {} km/s",
            before.unbound_fraction(),
            after.unbound_fraction(),
            before.bound_fraction_in(lo, hi),
            after.bound_fraction_in(lo, hi),
            vinf(&after)
        );
    }

    println!(
        "\nSect. 3.2.1 Compact 1: 1 M_sun at {COMPACT_1_Q_AU} au, disk {COMPACT_DISK_AU:?} au, {N_PARTICLES_SINGLE} particles"
    );
    println!("  i     f_ej: published / no planets / planets    v_inf (planets)   T_U families <2.5 / 2.5-3 / >3: ours (published)");
    for (k, (inc, published)) in INCLINATIONS_DEG
        .iter()
        .zip(PUBLISHED_COMPACT_1_FEJ)
        .enumerate()
    {
        let enc = encounter(1.0, COMPACT_1_Q_AU, *inc);
        let d = disk(COMPACT_DISK_AU, N_PARTICLES_SINGLE);
        let before = run_with_planets(&enc, 0.0, &d, &[]);
        let after = run_with_planets(&enc, 0.0, &d, &compact);
        let fam = after.tisserand_families(COMPACT_PLANET_A_AU[3]);
        let fam_pub = PUBLISHED_COMPACT_1_FAMILIES
            .iter()
            .find(|(i, _)| i == inc)
            .map_or("-".to_string(), |(_, f)| format!("{f:?}"));
        println!(
            "  {inc:>2}°   {published:.3} / {:.3} / {:.3}   {} km/s (pub {} at 0°)   {:.3} / {:.3} / {:.3} ({fam_pub})   captured {:.3}   [{}]",
            before.unbound_fraction(),
            after.unbound_fraction(),
            vinf(&after),
            PUBLISHED_COMPACT_1_VINF_KMS,
            fam[0],
            fam[1],
            fam[2],
            after.captured_fraction(),
            if k == 0 { planets_line(&after) } else { String::new() }
        );
    }

    println!(
        "\nAppendix A.1: compact disk, q = {APPENDIX_COMPACT_Q_AU} au, i = 0, {N_PARTICLES_APPENDIX} particles"
    );
    for (k, mass) in APPENDIX_MASSES_MSUN.iter().enumerate() {
        let enc = encounter(*mass, APPENDIX_COMPACT_Q_AU, 0.0);
        let d = disk(COMPACT_DISK_AU, N_PARTICLES_APPENDIX);
        let before = run_with_planets(&enc, 0.0, &d, &[]);
        let after = run_with_planets(&enc, 0.0, &d, &compact);
        println!(
            "  {mass} M_sun  f_ej published {:.3} / no planets {:.3} / planets {:.3}   v_inf {} km/s (pub {})   [{}]",
            PUBLISHED_APPENDIX_COMPACT_FEJ[k],
            before.unbound_fraction(),
            after.unbound_fraction(),
            vinf(&after),
            PUBLISHED_APPENDIX_COMPACT_VINF_KMS[k],
            planets_line(&after)
        );
    }

    let (lo, hi) = PUBLISHED_APPENDIX_EXTENDED_VINF_KMS;
    println!(
        "\nAppendix A.2: extended disk {EXTENDED_DISK_AU:?} au, q = {APPENDIX_EXTENDED_Q_AU} au, i = 0, {N_PARTICLES_APPENDIX} particles"
    );
    for (k, mass) in APPENDIX_MASSES_MSUN.iter().enumerate() {
        let enc = encounter(*mass, APPENDIX_EXTENDED_Q_AU, 0.0);
        let d = disk(EXTENDED_DISK_AU, N_PARTICLES_APPENDIX);
        let before = enc.run(&d);
        let after = run_with_planets(&enc, 0.0, &d, &extended);
        println!(
            "  {mass} M_sun  f_ej published {:.2} / no planets {:.3} / planets {:.3}   v_inf {} km/s (pub {lo}-{hi})",
            PUBLISHED_APPENDIX_EXTENDED_FEJ[k],
            before.unbound_fraction(),
            after.unbound_fraction(),
            vinf(&after)
        );
    }
}

fn cluster(model: Model, n_systems: usize, n_particles: usize) {
    let start = Instant::now();
    let ens = run_ensemble(model, n_systems, n_particles, SEED, &Settings::paper());
    println!(
        "\n{model:?} N stand-in: {n_systems} systems x {n_particles} particles, 100 Myr ({:.0} s)",
        start.elapsed().as_secs_f64()
    );
    println!("  encounter histories are drawn from the stated cluster, not the paper's N-body run");
    for (i, s) in ens.systems.iter().enumerate() {
        println!(
            "  system {i:>3}: r = {:.2} pc, {} passages inside 10^4 au, closest {:.0} au, planets lost {}",
            s.r_cluster_pc,
            s.passages.len(),
            s.closest_passage_au(),
            s.planets_lost()
        );
    }
    report(model, &ens);
}

fn report(model: Model, ens: &Ensemble) {
    let v = ens.ejection_speeds_kms();
    let row = |name: &str, ours: f64, published: f64| {
        println!("  {name:<34} ours {ours:.4}   published {published:.4}");
    };
    match model {
        Model::Extended => {
            let p = PUBLISHED_EXTENDED_N;
            let (lo, hi) = p.inner_oort_cloud_au;
            row("ejected", ens.ejected_fraction(), p.ejected);
            row(
                "inner Oort cloud (10^3-2x10^4 au)",
                ens.bound_fraction(|e| e.a > lo && e.a < hi),
                p.inner_oort_cloud,
            );
            row(
                "bound with e > 0.8",
                ens.bound_fraction(|e| e.e > 0.8),
                p.e_above_0p8,
            );
            row(
                "outer Oort cloud (a > 2x10^4 au)",
                ens.bound_fraction(|e| e.a > hi),
                p.outer_oort_cloud,
            );
        }
        Model::Compact => {
            let p = PUBLISHED_COMPACT_N;
            let [kb, sd, sed] = COMPACT_N_REGIONS_AU;
            row("ejected", ens.ejected_fraction(), p.ejected);
            row(
                "Kuiper belt (35-50 au)",
                ens.bound_fraction(|e| e.a > kb.0 && e.a < kb.1),
                p.kuiper_belt,
            );
            row(
                "scattered disk (50-100 au)",
                ens.bound_fraction(|e| e.a > sd.0 && e.a < sd.1),
                p.scattered_disk,
            );
            row(
                "Sednoids (100-1000 au)",
                ens.bound_fraction(|e| e.a > sed.0 && e.a < sed.1),
                p.sednoids,
            );
            row(
                "Oort cloud (a > 1000 au)",
                ens.bound_fraction(|e| e.a > sed.1),
                p.oort_cloud,
            );
            row(
                "bound with 0.1 < e < 0.7",
                ens.bound_fraction(|e| e.e > 0.1 && e.e < 0.7),
                p.e_0p1_to_0p7,
            );
        }
    }
    println!(
        "  ejected fraction standard error (between systems) {:.4}; removed at the Sun {:.4}",
        ens.ejected_fraction_stderr(),
        ens.collided_fraction()
    );
    if !v.is_empty() {
        println!(
            "  v_inf of ejecta: median {:.2} km/s, 16-84% {:.2}-{:.2}, max {:.1} (published: typically 1-3, up to ~40)",
            v[v.len() / 2],
            v[v.len() * 16 / 100],
            v[v.len() * 84 / 100],
            v[v.len() - 1]
        );
    }
    println!(
        "  planets lost {} of {}; largest final planet eccentricity {:.3}; systems halted {}; particles dropped in unresolved encounters {}",
        ens.planets_lost(),
        4 * ens.systems.len(),
        ens.max_planet_eccentricity(),
        ens.halted(),
        ens.unresolved()
    );
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    println!("Torres (2025), arXiv:2510.23653: ours vs published");
    if args.first().map(String::as_str) == Some("cluster") {
        let model = match args.get(1).map(String::as_str) {
            Some("compact") => Model::Compact,
            _ => Model::Extended,
        };
        let n_systems = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(6);
        let n_particles = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(8);
        cluster(model, n_systems, n_particles);
        return;
    }

    let sd = SizeDistribution::torres_2025();
    println!("\nSect. 4, size distribution (q = 3.5, rho = 1000 kg/m^3, 0.1-100 km)");
    println!(
        "  Eq. 6  N(>1 km) per M_earth   {:.3e}   published {:.2e}",
        sd.number_per_earth_mass(1.0e3),
        PUBLISHED_N_PER_EARTH_MASS
    );
    for (f_ej, published) in PUBLISHED_ISO_YIELDS {
        println!(
            "  Eq. 7  N_ISO (20 M_earth, f_ej {f_ej:.3})  {:.3e}   published {published:.1e}",
            sd.iso_yield(ISO_DISK_MASS_EARTH, 1.0e3, f_ej)
        );
    }
    single_flybys();
}
