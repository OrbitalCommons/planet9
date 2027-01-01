//! Reproduction of Batygin & Morbidelli (2017)
//! "Dynamical Evolution Induced by Planet Nine"
//! arXiv:1710.01804
//!
//! Characterizes dynamical mechanisms by which Planet Nine reproduces observed
//! orbital clustering, facilitates perihelion detachment from Neptune, and excites
//! extreme inclinations in long-period centaurs. Key finding: secular-only models
//! are insufficient; mean-motion resonances play a crucial role in long-term KBO
//! survival. The critical transition from secular to resonance-dominated dynamics
//! occurs at P/P_9 > 0.1-0.15.
//!
//! Fiducial parameters: a_9 = 700 AU, e_9 = 0.6, m_9 = 10 Earth masses.
//! The paper also considers a_9 = 600 AU, e_9 = 0.5, and masses 5, 10, 20 Earth masses.
//!
//! # Integration status
//!
//! The 6,000-particle, 4 Gyr ignored integration has not been run on the
//! depth-20 core. A full-particle-count 10,000-step prefix took 25.38 s,
//! extrapolating to about 343 h (14.3 days) at initial throughput; the loop
//! is serial even with a six-thread environment. Later particle losses can
//! change the runtime. The reviewed git history and documentation contain no
//! completed full-scale result; 38% is the paper's target, not our measurement.
//! The film result is the secular transition from [`resonance`], not this
//! unexecuted 4 Gyr statistic. See reports/numerics/hybrid-paper-scale-audit.md.

pub mod hamiltonian;
pub mod phase_space;
pub mod plots;
pub mod resonance;
pub mod simulation;
