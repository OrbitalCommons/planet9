//! Prints every reproduced number of Torres (2025), arXiv:2510.23653, next to
//! the published one. Paper scale; the compact-disk runs take a few minutes.

use p9_2025_oort_structures::flyby::{Disk, Encounter, Outcome, V_INF_KMS};
use p9_2025_oort_structures::size_distribution::SizeDistribution;
use p9_2025_oort_structures::{
    APPENDIX_COMPACT_Q_AU, APPENDIX_EXTENDED_Q_AU, APPENDIX_MASSES_MSUN, COMPACT_1_Q_AU,
    COMPACT_DISK_AU, EXTENDED_1_DISK_AU, EXTENDED_1_Q_AU, EXTENDED_DISK_AU, INCLINATIONS_DEG,
    ISO_DISK_MASS_EARTH, N_PARTICLES_APPENDIX, N_PARTICLES_SINGLE, PUBLISHED_APPENDIX_COMPACT_FEJ,
    PUBLISHED_APPENDIX_COMPACT_VINF_KMS, PUBLISHED_APPENDIX_EXTENDED_FEJ,
    PUBLISHED_APPENDIX_EXTENDED_VINF_KMS, PUBLISHED_COMPACT_1_FEJ, PUBLISHED_COMPACT_1_VINF_KMS,
    PUBLISHED_EXTENDED_1_FEJ, PUBLISHED_EXTENDED_1_IOC, PUBLISHED_ISO_YIELDS,
    PUBLISHED_N_PER_EARTH_MASS,
};

fn flyby(mass: f64, q: f64, inc: f64, disk: (f64, f64), n: usize) -> Outcome {
    Encounter {
        mass_msun: mass,
        q_au: q,
        v_inf_kms: V_INF_KMS,
        inc_deg: inc,
    }
    .run(&Disk {
        a_in: disk.0,
        a_out: disk.1,
        n,
        seed: 2025,
    })
}

fn vinf(out: &Outcome) -> String {
    out.median_v_inf_kms()
        .map_or("-".to_string(), |v| format!("{v:.2}"))
}

fn main() {
    println!("Torres (2025), arXiv:2510.23653: ours vs published\n");

    let sd = SizeDistribution::torres_2025();
    println!("Sect. 4, size distribution (q = 3.5, rho = 1000 kg/m^3, 0.1-100 km)");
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

    println!(
        "\nSect. 3.1.1 Extended 1: 1 M_sun at {EXTENDED_1_Q_AU} au, disk {:?} au, {N_PARTICLES_SINGLE} particles",
        EXTENDED_1_DISK_AU
    );
    for (inc, published) in INCLINATIONS_DEG.iter().zip(PUBLISHED_EXTENDED_1_FEJ) {
        let out = flyby(
            1.0,
            EXTENDED_1_Q_AU,
            *inc,
            EXTENDED_1_DISK_AU,
            N_PARTICLES_SINGLE,
        );
        let ioc = PUBLISHED_EXTENDED_1_IOC
            .iter()
            .find(|(i, _)| i == inc)
            .map_or("  -  ".to_string(), |(_, p)| format!("{p:.3}"));
        println!(
            "  i = {inc:>2}°  f_ej {:.3} (pub {published:.3})  inner OC {:.3} (pub {ioc})  v_inf {} km/s",
            out.unbound_fraction(),
            out.bound_fraction_in(200.0, 10_000.0),
            vinf(&out)
        );
    }

    println!(
        "\nSect. 3.2.1 Compact 1: 1 M_sun at {COMPACT_1_Q_AU} au, disk {:?} au, {N_PARTICLES_SINGLE} particles",
        COMPACT_DISK_AU
    );
    for (inc, published) in INCLINATIONS_DEG.iter().zip(PUBLISHED_COMPACT_1_FEJ) {
        let out = flyby(
            1.0,
            COMPACT_1_Q_AU,
            *inc,
            COMPACT_DISK_AU,
            N_PARTICLES_SINGLE,
        );
        println!(
            "  i = {inc:>2}°  f_ej {:.3} (pub {published:.3})  v_inf {} km/s (pub {PUBLISHED_COMPACT_1_VINF_KMS} at 0°)",
            out.unbound_fraction(),
            vinf(&out)
        );
    }

    println!(
        "\nAppendix A.1: compact disk, q = {APPENDIX_COMPACT_Q_AU} au, i = 0, {N_PARTICLES_APPENDIX} particles"
    );
    for (k, mass) in APPENDIX_MASSES_MSUN.iter().enumerate() {
        let out = flyby(
            *mass,
            APPENDIX_COMPACT_Q_AU,
            0.0,
            COMPACT_DISK_AU,
            N_PARTICLES_APPENDIX,
        );
        println!(
            "  {mass} M_sun  f_ej {:.3} (pub {:.3})  v_inf {} km/s (pub {})",
            out.unbound_fraction(),
            PUBLISHED_APPENDIX_COMPACT_FEJ[k],
            vinf(&out),
            PUBLISHED_APPENDIX_COMPACT_VINF_KMS[k]
        );
    }

    let (lo, hi) = PUBLISHED_APPENDIX_EXTENDED_VINF_KMS;
    println!(
        "\nAppendix A.2: extended disk {:?} au, q = {APPENDIX_EXTENDED_Q_AU} au, i = 0, {N_PARTICLES_APPENDIX} particles",
        EXTENDED_DISK_AU
    );
    for (k, mass) in APPENDIX_MASSES_MSUN.iter().enumerate() {
        let out = flyby(
            *mass,
            APPENDIX_EXTENDED_Q_AU,
            0.0,
            EXTENDED_DISK_AU,
            N_PARTICLES_APPENDIX,
        );
        println!(
            "  {mass} M_sun  f_ej {:.3} (pub {:.2})  v_inf {} km/s (pub {lo}-{hi})",
            out.unbound_fraction(),
            PUBLISHED_APPENDIX_EXTENDED_FEJ[k],
            vinf(&out)
        );
    }
}
