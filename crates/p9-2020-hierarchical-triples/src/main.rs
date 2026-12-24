//! Prints the reproduced numbers of Bhaskar et al. (2020), arXiv:2008.04335,
//! next to the published ones.

use p9_2020_hierarchical_triples::critical::{critical_mass_eqn16, critical_mass_numeric, C_CRIT};
use p9_2020_hierarchical_triples::emax::{emax_double_averaged, emax_multipole, emax_quadrupole};
use p9_2020_hierarchical_triples::kozai::kozai_timescale_yr;
use p9_2020_hierarchical_triples::{
    FIG3_DA_EMAX, FIG3_N8_EMAX_ALPHA_0_5, FIG7_DA_EMAX, I0_FIG3_DEG, I0_FIG7_DEG,
    PUBLISHED_LOG_MCRIT_ALPHA_0_1, PUBLISHED_LOG_MCRIT_ALPHA_0_5, PUBLISHED_TK_YR, TABLE1_E9,
    TK_A9_AU, TK_A_ETNO_AU, TK_M9_EARTH,
};
use p9_core::constants::EARTH_MASS_SOLAR;

fn main() {
    println!("Bhaskar et al. (2020), arXiv:2008.04335: ours vs published\n");

    let i75 = I0_FIG3_DEG.to_radians();
    println!("Critical mass log10(m2/m), i0 = 75 deg, C = {C_CRIT} (Sec 3, Eqn 16)");
    println!("  alpha  Eqn16   Eqns13-15(quad)  Eqns13-15(ring DA)  published");
    for (alpha, published) in [
        (0.1, Some(PUBLISHED_LOG_MCRIT_ALPHA_0_1)),
        (0.3, None),
        (0.5, Some(PUBLISHED_LOG_MCRIT_ALPHA_0_5)),
    ] {
        let eq16 = critical_mass_eqn16(alpha, i75, C_CRIT).log10();
        let quad = critical_mass_numeric(alpha, i75, C_CRIT, emax_quadrupole(i75)).log10();
        let ring =
            critical_mass_numeric(alpha, i75, C_CRIT, emax_double_averaged(alpha, i75)).log10();
        let published = published.map_or("-".to_string(), |p| format!("{p:.1} (N-body)"));
        println!(
            "  {alpha:.1}   {eq16:7.3}  {quad:7.3}          {ring:7.3}             {published}"
        );
    }

    let i60 = I0_FIG7_DEG.to_radians();
    println!(
        "\nDA e_max, i0 = 60 deg (Fig 7); quadrupole = {:.4}",
        emax_quadrupole(i60)
    );
    println!("  alpha  DA(ours)  n=8(ours)  Fig 7 DA");
    for (alpha, published) in FIG7_DA_EMAX {
        println!(
            "  {alpha:.1}    {:.4}    {:.4}     {published:.3}",
            emax_double_averaged(alpha, i60),
            emax_multipole(alpha, i60, 8)
        );
    }

    println!("\nDA e_max, i0 = 75 deg (Fig 3)");
    println!("  alpha  DA(ours)  n=8(ours)  Fig 3 DA");
    for (alpha, published) in FIG3_DA_EMAX {
        println!(
            "  {alpha:.1}    {:.4}    {:.4}     {published:.4}",
            emax_double_averaged(alpha, i75),
            emax_multipole(alpha, i75, 8)
        );
    }
    println!("  Fig 3 n=8 plateau at alpha = 0.5: {FIG3_N8_EMAX_ALPHA_0_5}");

    println!(
        "\nKozai timescale (Eqn 6), m9 = {TK_M9_EARTH} M_E, a9 = {TK_A9_AU} au, a = {TK_A_ETNO_AU} au; published ~{:.0} Myr",
        PUBLISHED_TK_YR / 1e6
    );
    for e9 in TABLE1_E9 {
        let tk = kozai_timescale_yr(
            1.0,
            TK_M9_EARTH * EARTH_MASS_SOLAR,
            TK_A_ETNO_AU,
            TK_A9_AU,
            e9,
        );
        println!("  e9 = {e9:.1}: t_K = {:.1} Myr", tk / 1e6);
    }
}
