use p9_2026_variable_galactic_tides::full_model::{
    archived, pool, summarize, summarize_tides, FullRun,
};
use p9_2026_variable_galactic_tides::published::{
    alternative, nominal, PublishedSeries, ATTRIBUTION,
};
use p9_2026_variable_galactic_tides::series_comparison::{
    compare_field, compare_orbit, FieldComparison,
};
use p9_2026_variable_galactic_tides::{integrate, local_density_msun_pc3};

fn field_row(name: &str, c: &FieldComparison) {
    print!(
        "{name:<34} density {:.4}/{:.4}",
        c.density.rms, c.density.max
    );
    for (i, d) in c.tides.iter().enumerate() {
        print!("  G{} {:.4}/{:.4}", i + 1, d.rms, d.max);
    }
    println!();
}
fn orbit_block(name: &str, run: &FullRun, orbit_name: &str, series: &PublishedSeries) {
    let orbit = if orbit_name == "alternative" {
        &run.alternative
    } else {
        &run.nominal
    };
    let ours = summarize(orbit, run.time_unit_myr);
    let theirs = summarize_tides(&series.tides_per_gyr2[..]);
    let c = compare_orbit(orbit, run.time_unit_myr, run.agama_g, series);
    println!("\n{name}: authors' file / ours");
    println!(
        "  G3 max/min {:.5} / {:.5}; G3 range {:.4e}..{:.4e} / {:.4e}..{:.4e} yr^-2",
        theirs.variation,
        ours.variation,
        theirs.g3_range_per_year2[0],
        theirs.g3_range_per_year2[1],
        ours.g3_range_per_year2[0],
        ours.g3_range_per_year2[1]
    );
    for (i, label) in ["G1", "G2", "G4", "G5", "G6"].into_iter().enumerate() {
        println!(
            "  max |{label}/G3| {:.6} / {:.6}",
            theirs.ratios[i], ours.ratios[i]
        );
    }
    let t = c.trajectory;
    println!(
        "  R max {:.2} rms {:.2} pc; z max {:.2} rms {:.2} pc; azimuth max {:.3} end {:.3} deg",
        t.radius_max_pc,
        t.radius_rms_pc,
        t.height_max_pc,
        t.height_rms_pc,
        t.azimuth_max_deg,
        t.azimuth_end_deg
    );
    println!(
        "  plane crossings {:?}; drift after 1 Gyr: vertical {:.3} Myr, radial {:.3} Myr",
        t.plane_crossings, t.vertical_drift_myr, t.radial_drift_myr
    );
    field_row("  our orbit, rms/max of column rms:", &c.field);
}
fn full() {
    let run = archived();
    let series = nominal();
    println!("Comparison data: {ATTRIBUTION}");
    println!(
        "Solar density (Msun/pc^3): paper Fig. 1 0.108, authors' file {:.6}, ours {:.6} (z = 0: {:.6})",
        series.density_msun_pc3[0], run.density_solar, run.density_plane
    );
    orbit_block("Nominal orbit (Eq. 20-22)", &run, "nominal", &series);
    orbit_block(
        "Alternative orbit (Eq. 23)",
        &run,
        "alternative",
        &alternative(),
    );

    println!("\nOur field at the authors' nominal rows (rms/max difference over column rms):");
    let rows = 0..series.times_gyr.len();
    for (name, hessians) in [
        ("axisymmetric only", &run.at_published.axisymmetric),
        ("+ bar", &run.at_published.barred),
        (
            "+ arms, solved density (before)",
            &run.at_published.solved_arms,
        ),
        ("+ arms, closed form (now)", &run.at_published.analytic_arms),
    ] {
        let c = compare_field(
            hessians,
            run.time_unit_myr,
            run.agama_g,
            &series,
            rows.clone(),
        );
        field_row(name, &c);
    }
    for (name, rows) in [("first 250 Myr", 0..250), ("last 250 Myr", 750..1000)] {
        let c = compare_field(
            &run.at_published.analytic_arms,
            run.time_unit_myr,
            run.agama_g,
            &series,
            rows,
        );
        field_row(&format!("closed form, {name}"), &c);
    }
    let other = alternative();
    let c = compare_field(
        &run.at_published_alternative,
        run.time_unit_myr,
        run.agama_g,
        &other,
        0..other.times_gyr.len(),
    );
    field_row("closed form, alternative rows", &c);

    for (name, samples) in [
        ("full model", &run.ensemble),
        ("axisymmetric", &run.ensemble_axisymmetric),
    ] {
        let p = pool(samples, run.time_unit_myr);
        println!(
            "\nEnsemble of {} draws, {name}: G3 {:.4e}..{:.4e} yr^-2 (ratio {:.4}); density {:.5}..{:.5} Msun/pc^3 (ratio {:.4}); per-orbit max |Gi/G3|: largest {:.5?}, median {:.5?}",
            p.draws,
            p.g3_range_per_year2[0],
            p.g3_range_per_year2[1],
            p.g3_range_per_year2[1] / p.g3_range_per_year2[0],
            p.density_range[0],
            p.density_range[1],
            p.density_range[1] / p.density_range[0],
            p.ratios_max,
            p.ratios_median
        );
    }
    println!("Paper, million draws: density roughly 0.03..0.20 full, 0.05..0.15 axisymmetric (Sect. 6); G3 histograms span about 0.2e-14..1.0e-14 yr^-2 (Fig. 12); G2/G3 and G1/G3 'reach about 0.26' and 'about -0.5' (Sect. 5.3). The abstract's 'order of magnitude' is this pooled range.");
}
fn main() {
    if std::env::args().all(|a| a != "--baseline") {
        full();
        return;
    }
    let rho = local_density_msun_pc3();
    println!("Local midplane density: paper .108; reduced model {rho:.6}, ratio {:.5} (5% comparison tolerance)", rho / 0.108);
    let baseline = integrate(1000.0, 0.05, false);
    println!("Axisymmetric control (not a paper headline): {baseline:?}");
    let out = integrate(1000.0, 0.05, true);
    println!("Spirals: {out:?}");
    for (name, ours, paper) in [
        ("G3 max/min", out.g3_max / out.g3_min, 10.0),
        ("max |G1/G3|", out.ratio_max[0], 0.5),
        ("max |G2/G3|", out.ratio_max[1], 0.25),
        ("max |G4/G3|", out.ratio_max[2], 0.1),
        ("max |G5/G3|", out.ratio_max[3], 0.1),
        ("max |G6/G3|", out.ratio_max[4], 0.1),
    ] {
        println!(
            "{name}: ours {ours:.6}; paper ~{paper}; ratio {:.6}; within 20%: {}",
            ours / paper,
            (ours / paper - 1.0).abs() <= 0.2
        );
    }
    println!(
        "Cross terms share the abstract's collective ~0.1 scale, not three exact predictions."
    );
    println!("Reduced toy background and spiral potential, NOT the full Gaia-fitted AGAMA model or comet-flux calculation.");
}
