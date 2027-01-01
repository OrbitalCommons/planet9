//! Reproduction of Torres (2025), "Implications for the formation of Oort
//! cloud-like structures and interstellar comets in dense environments",
//! A&A 708, A301 (2026), arXiv:2510.23653 (numbers from v2, 27 Apr 2026).
//!
//! The paper integrates a Solar System analogue (four giant planets plus a
//! test-particle disk) through single stellar flybys (REBOUND/IAS15, 20 kyr,
//! closest approach at 10 kyr, `v∞ ≈ 1 km/s`, Sect. 2.1) and through 100 Myr of
//! cluster dynamics (LonelyPlanets, 200 systems, Sect. 2.2). Two disks:
//! "Extended" (planets at their present orbits, disk beyond 40 au) and
//! "Compact" (Nice-model planets, disk 16–35 au). It then turns the
//! single-flyby ejection fractions into numbers of kilometre-sized
//! interstellar objects (ISOs) with a power-law size distribution (Sect. 4).
//!
//! # Single flybys
//!
//! Two models of the same encounter, run on the same particles (1000 per
//! Extended/Compact 1 run, 2000 per Appendix A run, as in the paper):
//!
//! - **no planets** ([`flyby`], [`flyby::Encounter::run`]): Sun, star on its
//!   exact two-body hyperbola, massless particles. What this crate started
//!   with.
//! - **planets** ([`planet_flyby::run_with_planets`]): the paper's set-up.
//!   Sun, the four giant planets of [`planets`] and the star are an N-body
//!   system; the star starts on the hyperbola about the barycentre of the
//!   Sun and planets.
//!
//! In both the disk is cold (circular, coplanar) and uniform in semimajor
//! axis: the paper says only that the particles are "distributed randomly
//! according to their initial semimajor axes", and the initial panels of
//! Figs. 7 and 8 show `e ≈ 0`, `i ≈ 0`. "Unbound" is positive heliocentric
//! two-body energy at 20 kyr (Sect. 4). Measured values (`tests/headline.rs`
//! asserts every one):
//!
//! | quantity | published | no planets | planets |
//! |---|---|---|---|
//! | Extended 1 unbound, 0°/30°/60°/90° | 20.2 / 18.4 / 9.4 / 0 % | 20.5 / 18.6 / 9.0 / 0 % | 20.7 / 19.5 / 9.2 / 0 % |
//! | Extended 1 inner Oort cloud (`200 < a < 10⁴ au`) | 6.4 / 5.2 / 9.4 / 12 % | 5.6 / 5.5 / 9.9 / 10.5 % | 7.2 / 6.2 / 10.5 / 12.2 % |
//! | Compact 1 unbound | 2.4 / 0.5 / 0 / 0 % | 9.5 / 5.6 / 0 / 0 % | 11.3 / 6.1 / 0 / 0 % |
//! | Compact 1 `v∞` at 0° | ≃ 2.5 km/s | 3.75 | 4.67 |
//! | Appendix A.1 unbound, 2/5/9 M_⊙ | 2.5 / 20.1 / 40.9 % | 8.1 / 31.3 / 49.1 % | 10.7 / 34.6 / 54.3 % |
//! | Appendix A.1 `v∞` | 5 / 7 / 9.3 km/s | 5.6 / 7.7 / 10.0 | 6.0 / 7.3 / 9.8 |
//! | Appendix A.2 unbound, 2/5/9 M_⊙ | 61 / 72 / 76 % | 66.3 / 80.4 / 87.2 % | 65.5 / 80.1 / 87.8 % |
//! | Appendix A.2 `v∞` | ≃ 2–3 km/s | 2.0 / 2.4 / 2.8 | 2.0 / 2.5 / 2.8 |
//!
//! Extended 1 reproduces (all eight numbers within 3σ of two 1000-particle
//! samples, with or without planets, and for either orientation of the
//! star's pericentre). The 60° and 90° Compact 1 zeros reproduce. Everything
//! else on the compact disk does not, and adding the planets does not help:
//! our flyby unbinds four to five times too much at the threshold (Compact 1
//! at 0°, the 2 M_⊙ star) and a third too much for the heaviest star. The
//! published 2.4% is what a pericentre of about 88 au gives in our model
//! (4.9% at 85 au, 1.8% at 90 au, one particle in 1000 at 100 au), and
//! Fig. 7 shows a disk stirred less than ours at 75 au. Nine in ten of our
//! unbound compact-disk particles end in orbit around the star, which is
//! also why our "`v∞`" there is high; counting only the particles bound to
//! neither the Sun nor the star would give 1.0%, below the published value.
//! We have not found the difference in set-up that would explain it. One
//! candidate is recorded in [`planet_flyby::StarOrigin`]: a star placed on
//! a hyperbola about the Sun rather than the barycentre of Sun and planets
//! reaches a pericentre that depends on where Jupiter is. For a nominal
//! 75 au we get 78.6 au (6.2% unbound) with one draw of the planets' phases
//! and 62.7 au (20.2%) with another.
//!
//! The planets survive every single flyby ("all four giant planets remain
//! bound and nearly circular", Appendix A.1). The 9 M_⊙ passage at 90 au
//! moves them most: Uranus from 14.2 to 13.4 au with `e = 0.09`, Neptune
//! from 11.5 to 11.9 au with `e = 0.05`.
//!
//! # Cluster runs
//!
//! "Extended N" and "Compact N" follow 200 systems through 100 Myr in an
//! NBODY6++GPU cluster. Those encounter histories are not published.
//! [`cluster`] draws statistical stand-ins from what the paper does state
//! (Plummer sphere, 2000 stars, virial radius 1 pc, Kroupa IMF 0.08–20 M_⊙)
//! and [`cluster_run`] applies them to planets and disk with `p9_core`'s
//! `hybrid_step`. Every number from these runs describes the stand-in, not
//! the paper's cluster. The stand-in holds the cluster at its initial
//! density for the whole 100 Myr, which makes it much harsher than the
//! paper's: its median system has a passage inside 220 au, while the two
//! "most strongly perturbed" systems the paper describes had closest
//! passages at 336 and 488 au. The population statistics do not reproduce,
//! and the planets, which the paper reports stable in every system, are
//! not. The ensembles are small (96 particles each; a system costs a
//! quarter to half a core-hour), but the miss is far outside their scatter:
//!
//! | quantity | published (200 systems) | stand-in |
//! |---|---|---|
//! | Extended N ejected | 36 % | 74 ± 12 % (12 systems × 8 particles) |
//! | Extended N inner Oort cloud, `10³ < a < 2×10⁴ au` | 7.5 % | 0 of 96 |
//! | Extended N bound with `e > 0.8` | 18 % | 0 of 96 |
//! | Extended N outer Oort cloud, `a > 2×10⁴ au` | 0.02 % | 0 of 96 |
//! | Extended N planets lost | none | 12 of 48 |
//! | Compact N ejected | 7 % | 70 ± 19 % (6 systems × 16 particles) |
//! | Compact N Kuiper belt / scattered disk / Sednoids | 0.8 / 0.45 / 0.40 % | 0 of 96 each |
//! | Compact N Oort cloud | none | none |
//! | Compact N bound with `0.1 < e < 0.7` | 12.5 % | 13.5 % (13 particles) |
//! | Compact N planets lost | none | 15 of 24 |
//!
//! Nine of the twelve Extended histories have a passage inside 150 au. The
//! three that have none inside 300 au, the range of the paper's described
//! systems, lose 2 of their 24 particles and no planet.
//!
//! The three perturbed systems whose close passages the paper lists can be
//! run directly, with speed (1 km/s) and orientation (twelve isotropic
//! draws) supplied by us: the published ejected fractions of systems 100
//! and 86 (17% and 13.4%) lie inside the spread over orientations (0–31%
//! and 4–31%); that of system 157 (57.5%) lies above it (13–44%), so its
//! history held more than the two passages listed.
//!
//! # Size distribution
//!
//! **Sect. 4, Eqs. (1)–(7)** ([`size_distribution`]):
//! `N(>1 km) ≃ 2.35 × 10¹¹ (M_d/M_⊕)` (Eq. 6) and, for a 20 M_⊕ disk,
//! `N_ISO ∼ 1.1 × 10¹¹, 1.2 × 10¹¹, 9.5 × 10¹¹, 1.9 × 10¹²` for
//! `f_ej = 0.024, 0.025, 0.201, 0.409` (G, A, B5, B9 list after Eq. 7).
//! Reproduced to the printed precision.
//!
//! # Choices the paper leaves open
//!
//! Disk extents. Table 1 gives 40–1000 au for the Extended disk, but the
//! initial-energy CDF of Fig. 2 ends near `−1/a ≈ −0.005 au⁻¹` and Sect. 3.3
//! describes the Extended 1 disk as "extending up to 200 au", so Extended 1
//! uses 40–200 au ([`EXTENDED_1_DISK_AU`]). (With 40–1000 au the 0° flyby
//! unbinds 57%, not 20%; with 40–160 au, 10.2%, 7.4% and 1.6% at 0°, 30° and
//! 60°.) Appendix A.2 reports bound survivors with median `a ≈ 230–290 au`,
//! impossible for a 40–200 au disk, so it uses Table 1's 40–1000 au
//! ([`EXTENDED_DISK_AU`]).
//!
//! Orientation. Only the inclination is stated; we put the star's pericentre
//! on the line of nodes (REBOUND's default `Ω = ω = 0`). Turning it by 90°
//! changes the Extended 1 unbound fractions to 19.0%, 7.8% and 0% at 30°,
//! 60° and 90°, still within 3σ.
//!
//! Compact planets. The paper gives their semimajor axes only;
//! [`planets::compact_planets`] puts them on nearly circular, nearly
//! coplanar orbits (`e = 10⁻³`, `i = 10⁻³ rad`) with random angles. A second
//! draw of the angles changes the Compact 1 unbound fraction at 0° from
//! 11.3% to 10.4%.

pub mod cluster;
pub mod cluster_run;
pub mod flyby;
pub mod planet_flyby;
pub mod planets;
pub mod size_distribution;

/// Extended 1 disk as drawn in Fig. 2 / stated in Sect. 3.3 [au].
pub const EXTENDED_1_DISK_AU: (f64, f64) = (40.0, 200.0);
/// Extended disk of Table 1, used for Appendix A.2 [au].
pub const EXTENDED_DISK_AU: (f64, f64) = (40.0, 1000.0);
/// Compact disk of Table 1 [au].
pub const COMPACT_DISK_AU: (f64, f64) = (16.0, 35.0);

/// Particles per single-encounter run (Sect. 2.1).
pub const N_PARTICLES_SINGLE: usize = 1000;
/// Particles per Appendix A run (2000, Appendix A.1 text).
pub const N_PARTICLES_APPENDIX: usize = 2000;

/// Encounter inclinations of Sect. 2.1 [deg].
pub const INCLINATIONS_DEG: [f64; 4] = [0.0, 30.0, 60.0, 90.0];

/// Extended 1, `q⋆ = 300 au`: unbound fractions at 0/30/60/90° (Sect. 3.1.1).
pub const PUBLISHED_EXTENDED_1_FEJ: [f64; 4] = [0.202, 0.184, 0.094, 0.0];
/// Extended 1 inner-Oort-cloud fractions (`200 < a < 10⁴ au`) at 0°, 30°,
/// 60°, 90° (Sect. 3.1.1). The 60° value is given as a difference, "increases
/// by 3% and 4.2% compared to the 0° and 30° cases": 6.4 + 3 = 5.2 + 4.2 =
/// 9.4%.
pub const PUBLISHED_EXTENDED_1_IOC: [(f64, f64); 4] =
    [(0.0, 0.064), (30.0, 0.052), (60.0, 0.094), (90.0, 0.12)];
/// Extended 1 pericentre distance [au] (Fig. 1).
pub const EXTENDED_1_Q_AU: f64 = 300.0;

/// Compact 1, `q⋆ ≃ 75 au`: ejected fractions at 0/30/60/90° (Sect. 3.2.1).
pub const PUBLISHED_COMPACT_1_FEJ: [f64; 4] = [0.024, 0.005, 0.0, 0.0];
/// Compact 1 pericentre distance [au] (Sect. 3.2.1, Fig. 7).
pub const COMPACT_1_Q_AU: f64 = 75.0;
/// `v∞` of the G-type (Compact 1) ejecta [km/s] (Sect. 4 list).
pub const PUBLISHED_COMPACT_1_VINF_KMS: f64 = 2.5;

/// Appendix A perturber masses [M_⊙].
pub const APPENDIX_MASSES_MSUN: [f64; 3] = [2.0, 5.0, 9.0];
/// Appendix A.1 pericentre (compact) [au].
pub const APPENDIX_COMPACT_Q_AU: f64 = 90.0;
/// Appendix A.1 / Sect. 4 ejected fractions for 2, 5, 9 M_⊙.
pub const PUBLISHED_APPENDIX_COMPACT_FEJ: [f64; 3] = [0.025, 0.201, 0.409];
/// Appendix A.1 `v∞` for 2, 5, 9 M_⊙ [km/s].
pub const PUBLISHED_APPENDIX_COMPACT_VINF_KMS: [f64; 3] = [5.0, 7.0, 9.3];
/// Appendix A.2 pericentre (extended) [au].
pub const APPENDIX_EXTENDED_Q_AU: f64 = 300.0;
/// Appendix A.2 ejected fractions for 2, 5, 9 M_⊙.
pub const PUBLISHED_APPENDIX_EXTENDED_FEJ: [f64; 3] = [0.61, 0.72, 0.76];
/// Appendix A.2 characteristic `v∞` range [km/s].
pub const PUBLISHED_APPENDIX_EXTENDED_VINF_KMS: (f64, f64) = (2.0, 3.0);

/// Seed of the Compact planets' orbital angles in the single-flyby runs.
pub const PLANET_SEED: u64 = 2025;
/// "Inner Oort cloud region" of Sect. 3.1.1, `200 < a < 10 000 au` [au].
pub const INNER_OORT_CLOUD_AU: (f64, f64) = (200.0, 10_000.0);

/// Compact 1 Tisserand families with respect to Uranus (Sect. 3.2.1):
/// `(inclination [deg], [T_U < 2.5, 2.5–3, > 3])`. The paper's 0° fractions
/// (6%, 5.5%, 88.5%) sum to 100% although 2.4% are ejected, so they are
/// presumably fractions of the bound particles.
pub const PUBLISHED_COMPACT_1_FAMILIES: [(f64, [f64; 3]); 3] = [
    (0.0, [0.06, 0.055, 0.885]),
    (60.0, [0.017, 0.063, 0.92]),
    (90.0, [0.0, 0.03, 0.97]),
];

/// Population statistics of the 200 Extended N systems (Sect. 3.1.2).
#[derive(Debug, Clone, Copy)]
pub struct ExtendedNStatistics {
    /// "a substantial fraction of particles (∼36%) is ejected".
    pub ejected: f64,
    /// "approximately 7.5% ... inner Oort cloud (1000 < a < 20,000 au)".
    pub inner_oort_cloud: f64,
    /// The semimajor-axis range of that region [au].
    pub inner_oort_cloud_au: (f64, f64),
    /// "About 18% of the particles acquire highly eccentric orbits (e > 0.8)".
    pub e_above_0p8: f64,
    /// "Only a very small fraction (∼0.02%) reaches ... a > 20,000 au".
    pub outer_oort_cloud: f64,
}

/// Sect. 3.1.2.
pub const PUBLISHED_EXTENDED_N: ExtendedNStatistics = ExtendedNStatistics {
    ejected: 0.36,
    inner_oort_cloud: 0.075,
    inner_oort_cloud_au: (1000.0, 20_000.0),
    e_above_0p8: 0.18,
    outer_oort_cloud: 0.0002,
};

/// Population statistics of the 200 Compact N systems (Sect. 3.2.2).
#[derive(Debug, Clone, Copy)]
pub struct CompactNStatistics {
    /// "approximately 7% are ejected from the system".
    pub ejected: f64,
    /// "Approximately 0.8% of particles are scattered into the Kuiper Belt
    /// region".
    pub kuiper_belt: f64,
    /// "0.45% into the scattered disk".
    pub scattered_disk: f64,
    /// "0.40% into the Sednoid region".
    pub sednoids: f64,
    /// "none of the particles reach the Oort Cloud region".
    pub oort_cloud: f64,
    /// "Around 12.5% of the particles acquire eccentricities between 0.1 and
    /// 0.7".
    pub e_0p1_to_0p7: f64,
}

/// Sect. 3.2.2.
pub const PUBLISHED_COMPACT_N: CompactNStatistics = CompactNStatistics {
    ejected: 0.07,
    kuiper_belt: 0.008,
    scattered_disk: 0.0045,
    sednoids: 0.004,
    oort_cloud: 0.0,
    e_0p1_to_0p7: 0.125,
};

/// Kuiper belt, scattered disk and Sednoid regions of the Compact N figure
/// [au], read off the grey bands of Fig. 9 (35–50, 50–100, 100–1000 au; the
/// text gives no numbers).
pub const COMPACT_N_REGIONS_AU: [(f64, f64); 3] = [(35.0, 50.0), (50.0, 100.0), (100.0, 1000.0)];

/// "typically range between 1 and 3 km/s" for the ejecta of both cluster
/// models (Sect. 4, Fig. 13) [km/s].
pub const PUBLISHED_CLUSTER_VINF_KMS: (f64, f64) = (1.0, 3.0);

/// Sect. 2.2 on the IMF: "an average stellar mass of only ⟨M⟩ ≃ 0.5–0.6 M_⊙",
/// "fewer than ∼2% of stars exceed 2 M_⊙ and only ∼0.1% exceed 8 M_⊙".
pub const PUBLISHED_IMF_MEAN_MASS_MSUN: (f64, f64) = (0.5, 0.6);
pub const PUBLISHED_IMF_FRACTION_ABOVE_2: f64 = 0.02;
pub const PUBLISHED_IMF_FRACTION_ABOVE_8: f64 = 0.001;

/// Eq. (6): `N(>1 km)` per Earth mass of disk.
pub const PUBLISHED_N_PER_EARTH_MASS: f64 = 2.35e11;
/// Disk mass of the Sect. 4 ISO estimate [M_⊕].
pub const ISO_DISK_MASS_EARTH: f64 = 20.0;
/// Sect. 4 list: `(f_ej, N_ISO)` for G, A, B5, B9 perturbers.
pub const PUBLISHED_ISO_YIELDS: [(f64, f64); 4] = [
    (0.024, 1.1e11),
    (0.025, 1.2e11),
    (0.201, 9.5e11),
    (0.409, 1.9e12),
];
