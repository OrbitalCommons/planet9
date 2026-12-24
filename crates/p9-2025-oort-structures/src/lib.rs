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
//! # What is reproduced
//!
//! The cluster runs (Extended N / Compact N) need the NBODY6++GPU cluster
//! realisations and are not reproduced. Everything that is a single flyby or
//! closed-form is:
//!
//! 1. **Sect. 4, Eqs. (1)–(7)** ([`size_distribution`]):
//!    `N(>1 km) ≃ 2.35 × 10¹¹ (M_d/M_⊕)` (Eq. 6) and, for a 20 M_⊕ disk,
//!    `N_ISO ∼ 1.1 × 10¹¹, 1.2 × 10¹¹, 9.5 × 10¹¹, 1.9 × 10¹²` for
//!    `f_ej = 0.024, 0.025, 0.201, 0.409` (G, A, B5, B9 list after Eq. 7).
//! 2. **Sect. 3.1.1 "Extended 1"** ([`flyby`]): a 1 M_⊙ star at `q⋆ = 300 au`
//!    unbinds 20.2%, 18.4%, 9.4% and 0% of the disk for encounter
//!    inclinations 0°, 30°, 60°, 90°; the inner Oort cloud
//!    (`200 < a < 10 000 au`) receives 6.4% (0°), 5.2% (30°) and 12% (90°).
//! 3. **Sect. 3.2.1 "Compact 1"**: a 1 M_⊙ star at `q⋆ ≃ 75 au` ejects 2.4%
//!    (0°) and 0.5% (30°), none at 60° and 90° (also Fig. 8 text); the
//!    ejected bodies leave with `v∞ ≃ 2.5 km/s` (Sect. 4 list).
//! 4. **Appendix A.1** (compact, `q⋆ = 90 au`, `i = 0`): 2, 5, 9 M_⊙ eject
//!    2.5%, 20%, 41% (`f_ej = 0.025, 0.201, 0.409` in Sect. 4) with
//!    `v∞ ≃ 5, 7, 9.3 km/s`.
//! 5. **Appendix A.2** (extended, `q⋆ = 300 au`, `i = 0`): `f_ej = 0.61, 0.72,
//!    0.76` for 2, 5, 9 M_⊙, with `v∞ ≃ 2–3 km/s`.
//!
//! # Model and simplifications
//!
//! See [`flyby`]: Sun + star on their exact two-body hyperbola, massless disk
//! particles on circular coplanar orbits uniform in `a`, adaptive
//! Dormand–Prince integration, heliocentric energy at 20 kyr. The giant
//! planets are left out (they sit inside the disk's inner edge and barely act
//! in 20 kyr); 1000 particles per Extended/Compact 1 run and 2000 per
//! Appendix A run, as in the paper.
//!
//! Disk extents. Table 1 gives 40–1000 au for the Extended disk, but the
//! initial-energy CDF of Fig. 2 ends near `−1/a ≈ −0.005 au⁻¹` and Sect. 3.3
//! describes the Extended 1 disk as "extending up to 200 au", so Extended 1
//! uses 40–200 au ([`EXTENDED_1_DISK_AU`]). (With 40–1000 au the 0° flyby
//! unbinds 57%, not 20%.) Appendix A.2 reports bound survivors with median
//! `a ≈ 230–290 au`, impossible for a 40–200 au disk, so it uses Table 1's
//! 40–1000 au ([`EXTENDED_DISK_AU`]). The encounter orientation beyond `i` is
//! not stated; we put the star's pericentre on the line of nodes (REBOUND's
//! default `Ω = ω = 0`).

pub mod flyby;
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
/// Extended 1 inner-Oort-cloud fractions (`200 < a < 10⁴ au`) at 0°, 30°, 90°
/// (Sect. 3.1.1; the 60° value is only given as a difference).
pub const PUBLISHED_EXTENDED_1_IOC: [(f64, f64); 3] = [(0.0, 0.064), (30.0, 0.052), (90.0, 0.12)];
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
