//! The paper's Tables 1 and 2, archived as small derived CSV files.
//!
//! Source: the LaTeX source of arXiv:2410.18170v2 (the version matching
//! ApJ 978, 139), `https://arxiv.org/e-print/2410.18170v2`, fetched
//! 2026-12-31, gzip tarball sha256
//! `79f40519510f36507bb308b3e23e17a977d2376654dc991150d48a4369c7c448`.
//! The rows were read from the `longtable` environments of `sirajapjl.tex`
//! (Table 1 `stableobjects`, Table 2 `simulatedplanets`) without changing any
//! digit. Table 1 is identical in v1 (tarball sha256
//! `6d4f0c904ce577e42854c11bb4df0ef77e0927241f946a895090647c094e7c45`).
//! The journal's machine-readable copies
//! (`https://iopscience.iop.org/0004-637X/978/2/139/suppdata/apjad98f6t1_ascii.txt`
//! and `..._t2_ascii.txt`) returned an empty body to a scripted fetch and were
//! not compared.
//!
//! | file | rows | sha256 |
//! |---|---|---|
//! | `data/siraj2025_table1.csv` | 51 | `92fd0f28f79bc02d2d598a8875a45670a3465a75305e5fdf8de7f0edfd8a7abb` |
//! | `data/siraj2025_table2.csv` | 59 | `2984f290ba20c9a381622db81a4aca3bce7dfbafe4e3afa93a59d95c422acbe1` |
//!
//! Table 1 columns: name, a, q, i, varpi, Omega, clone survival %, clone
//! semimajor-axis shift %, metastable flag (`[M]`), and the asterisk marking the
//! 11 objects of Brown & Batygin (2021). Table 2 columns: m_p, a_p, e_p, i_p,
//! varpi_p, l10, delta l10, sim ID and the asterisk marking sim 217 as
//! implausible (it destabilises the 4:1 resonant objects).

use p9_core::constants::DEG2RAD;

const TABLE1_CSV: &str = include_str!("../data/siraj2025_table1.csv");
const TABLE2_CSV: &str = include_str!("../data/siraj2025_table2.csv");

/// The semimajor axis (AU) beyond which the paper finds the stable/metastable
/// objects apsidally clustered (Sect. 2.2, Fig. 3: `a_sep = 170 AU`).
pub const A_SEP_AU: f64 = 170.0;

/// One stable or metastable object of Table 1.
#[derive(Debug, Clone, PartialEq)]
pub struct StableObject {
    pub name: String,
    /// Heliocentric semimajor axis (AU).
    pub a: f64,
    /// Perihelion distance (AU).
    pub q: f64,
    /// Inclination (deg, ecliptic).
    pub i_deg: f64,
    /// Longitude of perihelion (deg, ecliptic).
    pub varpi_deg: f64,
    /// Longitude of the ascending node (deg, ecliptic).
    pub node_deg: f64,
    /// Percentage of clones that survive 4 Gyr.
    pub survival_pct: u32,
    /// Percentage of surviving clones whose semimajor axis changes by >= 2x.
    pub shift_pct: u32,
    /// Marked `[M]` (metastable) in Table 1.
    pub metastable: bool,
    /// Marked with an asterisk (in the Brown & Batygin 2021 sample).
    pub bb21_sample: bool,
}

/// One of the top-2-sigma simulated planets of Table 2.
#[derive(Debug, Clone, PartialEq)]
pub struct SimulatedPlanet {
    pub mass_earth: f64,
    pub a_p: f64,
    pub e_p: f64,
    pub i_p_deg: f64,
    pub varpi_p_deg: f64,
    /// Base-10 log likelihood l10.
    pub l10: f64,
    pub delta_l10: f64,
    pub sim_id: u32,
    /// Sim 217, marked implausible in Table 2.
    pub implausible: bool,
}

fn data_rows(csv: &str) -> impl Iterator<Item = Vec<&str>> {
    csv.lines()
        .skip(1)
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.split(',').collect())
}

fn num(s: &str) -> f64 {
    s.parse().expect("numeric cell in archived table")
}

fn int(s: &str) -> u32 {
    s.parse().expect("integer cell in archived table")
}

/// All 51 rows of Table 1.
pub fn table1() -> Vec<StableObject> {
    data_rows(TABLE1_CSV)
        .map(|f| StableObject {
            name: f[0].to_string(),
            a: num(f[1]),
            q: num(f[2]),
            i_deg: num(f[3]),
            varpi_deg: num(f[4]),
            node_deg: num(f[5]),
            survival_pct: int(f[6]),
            shift_pct: int(f[7]),
            metastable: f[8] == "1",
            bb21_sample: f[9] == "1",
        })
        .collect()
}

/// All 59 rows of Table 2 (58 plausible simulations plus sim 217).
pub fn table2() -> Vec<SimulatedPlanet> {
    data_rows(TABLE2_CSV)
        .map(|f| SimulatedPlanet {
            mass_earth: num(f[0]),
            a_p: num(f[1]),
            e_p: num(f[2]),
            i_p_deg: num(f[3]),
            varpi_p_deg: num(f[4]),
            l10: num(f[5]),
            delta_l10: num(f[6]),
            sim_id: int(f[7]),
            implausible: f[8] == "1",
        })
        .collect()
}

/// Longitudes of perihelion (radians) of the Table 1 objects with `a > a_min`.
pub fn stable_varpi_beyond(a_min: f64) -> Vec<f64> {
    table1()
        .iter()
        .filter(|o| o.a > a_min)
        .map(|o| o.varpi_deg * DEG2RAD)
        .collect()
}

/// The paper's clustered sample: Table 1 objects beyond [`A_SEP_AU`].
pub fn clustered_sample() -> Vec<f64> {
    stable_varpi_beyond(A_SEP_AU)
}

#[cfg(test)]
mod tests {
    use super::*;
    use p9_core::analysis::circular::{mean_resultant_length, rayleigh_p_value};

    #[test]
    fn table1_counts_match_the_paper_text() {
        // Sect. 2.1: 51 stable/metastable objects; 11 asterisks; 24 with
        // 150 < a < 1000 AU; 30 with 35.4 <= q <= 42 AU.
        let t = table1();
        assert_eq!(t.len(), 51);
        assert_eq!(t.iter().filter(|o| o.bb21_sample).count(), 11);
        assert_eq!(t.iter().filter(|o| o.a > 150.0).count(), 24);
        assert_eq!(
            t.iter().filter(|o| (35.4..=42.0).contains(&o.q)).count(),
            30
        );
        assert_eq!(t.iter().filter(|o| o.metastable).count(), 9);
        // Metastable means >= 20% of surviving clones shift in a by 2x.
        for o in &t {
            assert_eq!(o.metastable, o.shift_pct >= 20, "{}", o.name);
            assert!(o.survival_pct >= 80, "{} would be unstable", o.name);
        }
    }

    #[test]
    fn clustered_sample_statistics() {
        // 20 objects beyond 170 AU; mean resultant length 0.537 and Rayleigh
        // p = 0.0031. The paper does not print these; they are ours.
        let v = clustered_sample();
        assert_eq!(v.len(), 20);
        let r = mean_resultant_length(&v);
        assert!((r - 0.5370).abs() < 5e-4, "R = {r:.4}");
        let p = rayleigh_p_value(&v);
        assert!((0.002..0.005).contains(&p), "Rayleigh p = {p:.4}");
    }

    #[test]
    fn table2_has_58_plausible_runs_led_by_sim_250() {
        // Sect. 4 fits the quadrivariate Gaussian to 58 simulations; Table 2
        // lists those plus the implausible sim 217. The best is sim 250:
        // 4.1 M_E, 296 AU, e = 0.34, i = 4.27 deg, l10 = -151.61.
        let t = table2();
        assert_eq!(t.len(), 59);
        assert_eq!(t.iter().filter(|s| !s.implausible).count(), 58);
        let best = &t[0];
        assert_eq!(best.sim_id, 250);
        assert_eq!(best.mass_earth, 4.1);
        assert_eq!(best.a_p, 296.0);
        assert_eq!(best.l10, -151.61);
        // varpi_p spans 238-254 deg (Sect. 4).
        let lo = t.iter().map(|s| s.varpi_p_deg).fold(f64::MAX, f64::min);
        let hi = t.iter().map(|s| s.varpi_p_deg).fold(f64::MIN, f64::max);
        assert_eq!((lo, hi), (238.0, 254.0));
    }

    fn ln_sd(v: &[f64]) -> f64 {
        let l: Vec<f64> = v.iter().map(|x| x.ln()).collect();
        let m = l.iter().sum::<f64>() / l.len() as f64;
        (l.iter().map(|x| (x - m).powi(2)).sum::<f64>() / l.len() as f64).sqrt()
    }

    #[test]
    fn table2_scatter_of_our_ridge_variable() {
        // Our ridge holds m/a_p^3 fixed. Among the 58 plausible top-2-sigma
        // runs it scatters by 0.22 in ln, about twice the scatter of q_p/m_p
        // (0.12), the combination the paper finds well confined (46.8 AU/M_E).
        let t: Vec<SimulatedPlanet> = table2().into_iter().filter(|s| !s.implausible).collect();
        let s: Vec<f64> = t.iter().map(|p| p.mass_earth / p.a_p.powi(3)).collect();
        let qm: Vec<f64> = t
            .iter()
            .map(|p| p.a_p * (1.0 - p.e_p) / p.mass_earth)
            .collect();
        let (sd_s, sd_qm) = (ln_sd(&s), ln_sd(&qm));
        assert!((sd_s - 0.224).abs() < 0.005, "ln(m/a^3) sd {sd_s:.4}");
        assert!((sd_qm - 0.120).abs() < 0.005, "ln(q/m) sd {sd_qm:.4}");
    }
}
