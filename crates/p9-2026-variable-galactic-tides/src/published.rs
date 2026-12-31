//! The authors' tabulated nominal series, reduced.
//!
//! Source: Bougakov, Khalil, Fouchard, Saillenfest, Famaey, Di Matteo &
//! Haywood (2026), "Supplementary material aa60056-26", Zenodo,
//! <https://doi.org/10.5281/zenodo.20933813>, licence CC-BY-4.0. The two files
//! under `data/bougakov-2026-*.csv` keep 11 of the 16 original columns at 10
//! significant digits; their headers carry the original checksums, and
//! `tools/reduce_published_series.py` is the fetch and reduction recipe.
//!
//! These series are comparison targets only. Nothing in `full_model` is
//! derived from their tide or density columns.

pub const SOURCE_DOI: &str = "10.5281/zenodo.20933813";
pub const SOURCE_URL: &str = "https://zenodo.org/records/20933813";
pub const SOURCE_LICENCE: &str = "CC-BY-4.0";
pub const ATTRIBUTION: &str = "Bougakov, Khalil, Fouchard, Saillenfest, Famaey, Di Matteo & Haywood (2026), Zenodo, doi:10.5281/zenodo.20933813, CC-BY-4.0";

pub struct PublishedSeries {
    /// Lookback time, zero at present and negative into the past.
    pub times_gyr: Vec<f64>,
    pub positions_kpc: Vec<[f64; 3]>,
    pub density_msun_pc3: Vec<f64>,
    /// G1..G6 in Gyr^-2.
    pub tides_per_gyr2: Vec<[f64; 6]>,
}

fn parse(text: &str) -> PublishedSeries {
    let mut series = PublishedSeries {
        times_gyr: Vec::new(),
        positions_kpc: Vec::new(),
        density_msun_pc3: Vec::new(),
        tides_per_gyr2: Vec::new(),
    };
    let mut lines = text.lines().filter(|line| !line.starts_with('#'));
    assert_eq!(
        lines.next(),
        Some("t_gyr,x_kpc,y_kpc,z_kpc,density_msun_kpc3,g1,g2,g3,g4,g5,g6")
    );
    for line in lines {
        let row: Vec<f64> = line
            .split(',')
            .map(|field| field.parse().expect("numeric field"))
            .collect();
        assert_eq!(row.len(), 11);
        series.times_gyr.push(row[0]);
        series.positions_kpc.push([row[1], row[2], row[3]]);
        series.density_msun_pc3.push(row[4] / 1e9);
        series
            .tides_per_gyr2
            .push([row[5], row[6], row[7], row[8], row[9], row[10]]);
    }
    series
}
/// Eq. 20-22 initial conditions, full model (Figs. 7-10).
pub fn nominal() -> PublishedSeries {
    parse(include_str!("../data/bougakov-2026-nominal.csv"))
}
/// Eq. 23's alternative initial velocity (Sect. 5.4), full model.
pub fn alternative() -> PublishedSeries {
    parse(include_str!("../data/bougakov-2026-alternative.csv"))
}
