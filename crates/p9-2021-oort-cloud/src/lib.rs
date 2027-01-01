//! Reproduction of Batygin & Brown (2021)
//! "Injection of Inner Oort Cloud Objects Into the Distant Kuiper Belt by Planet Nine"
//! arXiv:2104.05799
//!
//! This paper investigates how Planet Nine shepherds inner Oort cloud (IOC) objects
//! into the distant Kuiper belt (a > 250 AU). The key finding is that IOC objects
//! injected by P9 show weaker longitude-of-perihelion confinement (~67%) compared
//! to scattered disk objects (~88%), and preferentially populate the a > 2000 AU
//! region of the distant Kuiper belt.
//!
//! The birth cluster environment (Plummer sphere, M ~ 1200 Msun, r ~ 0.35 pc)
//! generates the IOC population through stellar encounters during the Sun's
//! early cluster membership.
//!
//! Legacy implementation: secular evolution at reduced scale — Planet Nine as a
//! softened, dwell-time-weighted Gauss ring (the doubly-averaged secular
//! picture), with the ring mass boosted and the integration time shortened by
//! the same factor; injection classified by q(t) crossings; f_ϖ measured from
//! end-state Δϖ with the anti-aligned convention; and a genuine P9-free
//! control run. These selected end states differ from the paper's late-time
//! footprint observable; they must not be graded against its 67%/88%.

//! The new `footprints` module instead integrates Neptune/P9 directly with
//! JSU J2/J4 and the Galactic vertical tide, at physical time and mass. It
//! counts the paper's late observable time samples, retaining counts per
//! particle. The initial IOC is synthetic and field stars are omitted; this
//! is a reduced-population physical experiment, not the full paper model.

pub mod injection_simulation;
pub mod oort_cloud;
pub mod plots;
pub mod population_comparison;

pub mod footprints;
