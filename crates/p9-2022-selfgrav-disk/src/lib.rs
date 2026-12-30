//! Reproduction of V. V. Emel'yanenko (2022), "Dynamical evolution of a
//! self-gravitating planetesimal disk in the distant trans-Neptunian region",
//! A&A Letters (arXiv:2205.12297).
//!
//! The paper integrates the four giant planets with 1000 planetesimals (170
//! of them massive, total disk mass M_d = 5–40 M_E) for 4 Gyr with full
//! N-body self-gravity ("each 4 Gyr run takes months of CPU time", §2). It
//! finds that most survivors end with q > 40 au, that for a > 150 au the
//! eccentricities slowly fall and perihelia rise, and attributes the rise to
//! secular resonances between distant planetesimals (Appendix D).
//!
//! # Published numbers and where they are
//!
//! - §2: 170 massive planetesimals out of 1000; M_d ∈ {5, …, 40} M_E.
//!   §4: "each massive planetesimal has a mass ranging from 0.03 M_E to
//!   0.24 M_E".
//! - §3.3: the Kuiper-type statistic λ = (D⁺ − D⁻)√n rejects uniformity with
//!   asymptotic probabilities p = 0.99, 0.95, 0.9 at λ = 2.00, 1.74, 1.62.
//! - §3.3: the 18 observed multiple-opposition TNOs with q > 40 au,
//!   150 < a < 1000 au have λ_ϖ = 1.83 and λ_ω = 1.76.
//! - Appendix D, Fig. D.2: a massless planetesimal drawn into a secular
//!   resonance with two massive planetesimals (a* > 150 au) has q* raised
//!   "from 35 au to 116 au"; Fig. D.1: q* up to 132 au.
//! - §4: the secular change of q > 40 au, a > 150 au orbits "appears after
//!   several hundred million years".
//! - §3.3: mean inclination 19° (simulated) and 18° (observed) for
//!   40 < q* < 80 au, 150 < a* < 1000 au.
//!
//! # What is computed here
//!
//! - **Model output**, [`kuiper`]: the asymptotic Kuiper tail is inverted for
//!   the three rejection thresholds; a seeded Monte Carlo gives the finite-n
//!   (n = 18) tail probability of the observed λ_ϖ and λ_ω.
//! - **Model output**, [`resonance`]: a reduced secular model of the
//!   Appendix D mechanism. A massless body at q₀ = 35 au is placed at the
//!   semi-major axis a_res ≈ 373 au where the orbit-averaged giant planets
//!   alone would turn its apse at the same rate as that of one
//!   massive planetesimal of the M_d = 40 M_E run (40/170 M_E) on a fixed
//!   (a_p, q_p) = (250, 50) au orbit, and its
//!   (e, ϖ) are evolved for 4 Gyr with the exact Gauss-ring double-averaged
//!   interaction from `p9_core::analysis::secular`. The perihelion lift and
//!   its rise time are outputs; the initial apsidal offset is scanned, not
//!   chosen.
//! - **Bookkeeping**, [`setup`]: per-planetesimal masses M_d/170 against the
//!   quoted 0.03–0.24 M_E range.
//!
//! # What does not reproduce, and why
//!
//! - **Perihelion lift.** One 0.24 M_E planetesimal with the massless body at a_res
//!   lifts q from 35 au to ≈ 54.5 au (ratio 0.47 to the published 116 au)
//!   in ≈ 700 Myr. The lift grows with the perturber mass (resonance
//!   width): the reduced model needs a co-precessing mass of ≈ 1.3 M_E
//!   (about 6 massive planetesimals acting coherently, or the collective
//!   disk) to reach 116 au (an `#[ignore]`d test, ≈ 45 s). Moving the
//!   massless body inward to a ≈ 224 au, where the mutual interaction
//!   itself locks Δϖ, one 0.24 M_E body reaches ≈ 111 au (ratio 0.96), but
//!   that case has near-coincident crossing orbits and is softening-
//!   sensitive (105–112 au), so it is reported, not used as the headline.
//!   Beyond a_res Δϖ circulates and the lift stays < 10 au. The paper's Fig.
//!   D.2 case has two massive planetesimals in mutual resonance inside a
//!   live disk, so a single fixed perturber is a lower bound.
//! - **Observed λ_ϖ = 1.83, λ_ω = 1.76.** The 18-object multiple-opposition
//!   sample of 9 January 2022 is not in `p9_core::data` (which holds the
//!   10-object Brown 2017 sample), so these are not recomputed; only their
//!   significance at n = 18 is.
//! - **Inclinations, survival fractions, "a third of the surviving objects
//!   have a* > 150 au" (§3.1), first object at 26.8 Myr (Fig. 3).** These
//!   come from the full N-body runs and are not attempted.
//!
//! # Simplifications of the secular model
//!
//! Coplanar orbits with a 0.05 a_p softening standing in for mutual
//! inclination; the perturber's (a_p, q_p) = (250, 50) au orbit is held
//! fixed and precesses at its planet-driven rate; planets on present orbits
//! (the paper rescales to a_N = 30 au via a* = a·30/a_N, which this
//! present-day model does by construction); no Neptune scattering and no
//! galactic tide.

pub mod kuiper;
pub mod resonance;
pub mod setup;

/// Numbers quoted by the paper (section noted on each).
pub mod published {
    /// §2: number of massive planetesimals.
    pub const N_MASSIVE: usize = 170;
    /// §2: total number of planetesimals.
    pub const N_PLANETESIMALS: usize = 1000;
    /// §2: total disk masses explored (Earth masses).
    pub const DISK_MASSES_EARTH: [f64; 8] = [5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0];
    /// §4: smallest and largest massive-planetesimal mass (Earth masses).
    pub const MASSIVE_PLANETESIMAL_RANGE_EARTH: (f64, f64) = (0.03, 0.24);
    /// §3.3: asymptotic λ thresholds for p = 0.99, 0.95, 0.9.
    pub const KUIPER_THRESHOLDS: [(f64, f64); 3] = [(0.99, 2.00), (0.95, 1.74), (0.90, 1.62)];
    /// §3.3: number of observed multiple-opposition TNOs, q > 40 au, 150 < a < 1000 au.
    pub const N_OBSERVED: usize = 18;
    /// §3.3: observed λ for longitudes of perihelion.
    pub const LAMBDA_VARPI_OBS: f64 = 1.83;
    /// §3.3: observed λ for arguments of perihelion.
    pub const LAMBDA_OMEGA_OBS: f64 = 1.76;
    /// Appendix D, Fig. D.2: perihelion before and after the secular resonance (au).
    pub const Q_BEFORE_AU: f64 = 35.0;
    /// Appendix D, Fig. D.2.
    pub const Q_AFTER_AU: f64 = 116.0;
    /// §2/§4: the M_d of the fiducial variant (Earth masses).
    pub const MD_FIDUCIAL_EARTH: f64 = 40.0;
}
