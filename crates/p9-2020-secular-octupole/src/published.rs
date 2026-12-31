//! Numbers stated in Köhne & Batygin (2020), arXiv:2008.11242, and the
//! parameters of this crate's own secular analysis.
//!
//! Everything in the first part is quoted from the paper with its location.
//! The last part (`P9_A_AU`, `P9_E`, `P9_MASS_EARTH`, `PROTOTYPE_ALPHA`,
//! `OCTUPOLE_PRODUCES_LIBRATION`) is NOT from the paper: those are the inputs
//! of the supporting octupole analysis in [`crate::octupole`],
//! [`crate::precession`] and [`crate::libration`].

// ---------------------------------------------------------------------------
// Table 1: orbital elements of 514107 Ka'epaoka'awela (2015 BZ509) with 1-sigma
// uncertainties at JED 2,457,800.5 (from Wiegert et al. 2017).
// ---------------------------------------------------------------------------

/// Epoch of Table 1 (Julian Ephemeris Date).
pub const TABLE1_EPOCH_JED: f64 = 2_457_800.5;
/// Semi-major axis (AU) and its 1-sigma uncertainty.
pub const BZ509_A_AU: (f64, f64) = (5.140_344, 5.52e-5);
/// Eccentricity and its 1-sigma uncertainty.
pub const BZ509_E: (f64, f64) = (0.380_661, 5.94e-6);
/// Inclination (deg) and its 1-sigma uncertainty.
pub const BZ509_I_DEG: (f64, f64) = (163.004_559, 1.93e-5);
/// Longitude of ascending node (deg) and its 1-sigma uncertainty.
pub const BZ509_NODE_DEG: (f64, f64) = (307.376_837, 3.41e-5);
/// Argument of perihelion (deg) and its 1-sigma uncertainty.
pub const BZ509_ARGPERI_DEG: (f64, f64) = (257.449_197, 2.65e-4);
/// Mean anomaly (deg) and its 1-sigma uncertainty.
pub const BZ509_MEAN_ANOMALY_DEG: (f64, f64) = (32.461_694, 4.21e-5);

// ---------------------------------------------------------------------------
// Section 2: integrator settings common to all runs.
// ---------------------------------------------------------------------------

/// Bulirsch-Stoer accuracy parameter.
pub const BS_ACCURACY: f64 = 1e-12;
/// Initial integration time step (days).
pub const TIME_STEP_DAYS: f64 = 100.0;
/// Heliocentric ejection distance (AU).
pub const EJECTION_DISTANCE_AU: f64 = 1.0e4;
/// Output interval (years) "unless otherwise noted".
pub const OUTPUT_INTERVAL_YR: f64 = 1.0e4;

// ---------------------------------------------------------------------------
// Section 2.1: S1, back-propagation of Ka'epaoka'awela.
// ---------------------------------------------------------------------------

/// Number of clones (62 sub-processes of 100, footnote 2).
pub const S1_CLONES: usize = 6200;
pub const S1_SUBSIMS: usize = 62;
pub const S1_CLONES_PER_SUBSIM: usize = 100;
/// Integration span (years, backward).
pub const S1_SPAN_YR: f64 = 1.0e8;
/// Re-cloning is triggered when a sub-simulation holds fewer than this
/// fraction of its initial particles.
pub const S1_RECLONE_FRACTION: f64 = 0.25;
/// Only survivors with at least this semi-major axis (AU) are replicated.
pub const S1_RECLONE_MIN_A_AU: f64 = 100.0;
/// Fractional semi-major-axis offset of a replica: eps ~ U(-1, 1) * 1e-6.
pub const S1_RECLONE_EPS: f64 = 1e-6;
/// "the final number of particles at the last time step exceeds 50000".
pub const S1_FINAL_PARTICLES_MIN: usize = 50_000;
/// Lyapunov time of the nominal orbit (years), Section 2.1 and footnote 3
/// (REBOUND, IAS15, Sun + four outer planets).
pub const BZ509_LYAPUNOV_TIME_YR: f64 = 7.0e3;
/// Perihelion band (AU) most clones follow at 1 Ma (Fig. 1b text).
pub const S1_Q_BAND_1MA_AU: (f64, f64) = (5.0, 10.0);
/// Perihelion band (AU) of the outward path at 100 Ma (Fig. 1c text).
pub const S1_Q_BAND_100MA_AU: (f64, f64) = (5.0, 20.0);
/// Inclination band (deg) the long-lived clones concentrate in (abstract,
/// Section 2.1).
pub const S1_INCLINATION_BAND_DEG: (f64, f64) = (90.0, 135.0);
/// The "polar corridor": 70 deg <= i < 110 deg (Section 2.1).
pub const POLAR_CORRIDOR_DEG: (f64, f64) = (70.0, 110.0);
/// Forward validation run from the Batygin & Brown (2016) synthetic
/// population: long-lived polar particles at the end, per initial particle.
pub const VALIDATION_LONG_LIVED_FRACTION_MIN: f64 = 1.0e-3;

// ---------------------------------------------------------------------------
// Fig. 1: the S1 snapshots, measured from the published figure.
//
// Section 2.1 describes Fig. 1 in words only. These values were measured by
// us from the arXiv v1 PDF: page 4 rendered at 600 dpi, each panel's axes
// calibrated from its frame, and the black ink inside the frame (the test
// particles; the dashed perihelion curves masked out) summed by region. They
// are ink fractions, not particle fractions: overlapping dots are
// under-counted, so dense regions are under-weighted. Treat them as good to
// about +-0.1 in a fraction and a few degrees in a quantile.
// ---------------------------------------------------------------------------

/// Fig. 1a (10 ka), e-i panel: inclination quartiles and median (deg).
pub const FIG1A_I_QUARTILES_DEG: (f64, f64, f64) = (152.9, 159.3, 166.0);
/// Fig. 1b (1 Ma), a-i panel: ink fraction with 90 <= i <= 135 deg, with
/// i > 135 deg and with i < 90 deg; median inclination (deg).
pub const FIG1B_FRAC_I_90_135: f64 = 0.63;
pub const FIG1B_FRAC_I_ABOVE_135: f64 = 0.34;
pub const FIG1B_FRAC_PROGRADE: f64 = 0.03;
pub const FIG1B_MEDIAN_I_DEG: f64 = 123.3;
/// Fig. 1b (1 Ma), a-e panel: ink fraction with q < 5 AU and with
/// 5 <= q < 10 AU. The text's "most clones follow the q ~ 5-10 AU profile"
/// describes the outer envelope of this cloud, not its bulk.
pub const FIG1B_FRAC_Q_BELOW_5: f64 = 0.75;
pub const FIG1B_FRAC_Q_5_10: f64 = 0.23;
/// Fig. 1c (100 Ma), a-i panel: ink fraction with 90 <= i <= 135 deg (0.80 in
/// the e-i panel) and median inclination (deg).
pub const FIG1C_FRAC_I_90_135: f64 = 0.86;
pub const FIG1C_MEDIAN_I_DEG: f64 = 107.1;
/// Fig. 1c (100 Ma), a-e panel: ink fraction with 5 <= q < 20 AU and with
/// a > a_Neptune.
pub const FIG1C_FRAC_Q_5_20: f64 = 0.90;
pub const FIG1C_FRAC_TRANS_NEPTUNIAN: f64 = 0.92;

// ---------------------------------------------------------------------------
// Section 2.2: S2 (transfer from the polar corridor) and S3 (capture).
// ---------------------------------------------------------------------------

/// Batygin et al. (2019) particles that entered the polar corridor, out of 1e4.
pub const S2_SOURCE_PARTICLES: usize = 119;
/// Corridor entry: a < 1000 AU, q < 30.1 AU, 70 deg <= i <= 110 deg.
pub const S2_MAX_A_AU: f64 = 1000.0;
pub const S2_MAX_Q_AU: f64 = 30.1;
/// Particles held in the simulation at any time.
pub const S2_SLOTS: usize = 2000;
/// Integration span (years).
pub const S2_SPAN_YR: f64 = 1.0e9;
/// Trajectories generated over the run.
pub const S2_TRAJECTORIES: usize = 51_135;
/// Solar removal radius in S2 (AU).
pub const S2_SUN_RADIUS_AU: f64 = 4.0;
/// A particle "approaches" a planet when its semi-major axis is within this
/// many Hill radii of the planet's.
pub const S2_APPROACH_HILL_RADII: f64 = 3.0;
/// Trajectories approaching Neptune, Uranus, Saturn and Jupiter.
pub const S2_APPROACHES_NUSJ: [usize; 4] = [432, 186, 53, 2];
/// Inclinations (deg) of the two particles that reached Jupiter.
pub const S2_JUPITER_ARRIVAL_I_DEG: [f64; 2] = [41.0, 93.0];

/// Clones injected in S3.
pub const S3_CLONES: usize = 350;
/// Fractional semi-major-axis offset of an S3 clone: eps ~ U(-1, 1) * 1e-9.
pub const S3_CLONE_EPS: f64 = 1e-9;
/// S3 span (years) and output interval (years).
pub const S3_SPAN_YR: f64 = 1.0e4;
pub const S3_OUTPUT_INTERVAL_YR: f64 = 1.0;
/// Solar removal radius in S3 (AU).
pub const S3_SUN_RADIUS_AU: f64 = 1.7;
/// Minimum libration time (years) to count as a capture.
pub const S3_MIN_LIBRATION_YR: f64 = 500.0;
/// Clones captured into the 1:-1 resonance, and their median libration time.
pub const S3_CAPTURED: usize = 14;
pub const S3_MEDIAN_LIBRATION_YR: f64 = 4500.0;

// ---------------------------------------------------------------------------
// NOT from the paper: inputs of this crate's supporting secular analysis.
// ---------------------------------------------------------------------------

/// Perturber used by the supporting octupole analysis: the Batygin & Brown
/// (2016) nominal Planet Nine, a_9 = 700 AU, e_9 = 0.6, m_9 = 10 M_earth.
/// Köhne & Batygin (2020) do not state Planet Nine parameters; their S2 run
/// inherits them from Batygin et al. (2019).
pub const P9_A_AU: f64 = 700.0;
pub const P9_E: f64 = 0.6;
pub const P9_MASS_EARTH: f64 = 10.0;

/// Prototype semi-major-axis ratio of the supporting analysis: a clustered
/// distant object at a ~ 250 AU (alpha ~ 0.36), where the octupole strength
/// epsilon_oct = 4 K_OCT alpha e_9 / (1 - e_9^2) is ~1.4.
pub const PROTOTYPE_ALPHA: f64 = 250.0 / 700.0;

/// Result of the supporting analysis (computed in [`crate::libration`]): the
/// coplanar quadrupole gives apsidal circulation, the octupole a libration
/// island. Not a claim of Köhne & Batygin (2020).
pub const OCTUPOLE_PRODUCES_LIBRATION: bool = true;
