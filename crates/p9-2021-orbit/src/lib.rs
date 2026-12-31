//! Reproduction of Brown & Batygin (2021)
//! "The Orbit of Planet Nine"
//! arXiv:2108.09868
//!
//! The paper tests the clustering of 11 distant KBOs against their
//! observational biases (99.6% significant), then derives the Planet Nine
//! posterior by MCMC over a GP emulation of likelihoods computed from 121
//! N-body simulations: m = 6.2 (+2.2/-1.3) Earth masses, a = 380 (+140/-80)
//! AU, i = 16 +/- 5 degrees, q = 300 (+85/-60) AU.
//!
//! What is computed here, and from what:
//!
//! 1. **Clustering significance** ([`statistical_measures`]): the paper's
//!    test on its own sample ([`sample`], Table 1) with each object's
//!    detection-ensemble bias ([`bias`], the BB19 method) rebuilt from the
//!    MPC TNO list as archived on 2021-08-28. 99.06% against 99.6% (chance
//!    0.94% against 0.4%): a documented miss, see `tests/headline.rs`.
//! 2. **Orbit posterior from the published simulations**
//!    ([`published_grid`]): the paper's emulator form and MCMC priors rerun
//!    on its Table 2 likelihoods. Medians within half a published sigma
//!    under the uniform prior; under the cluster-scattering prior a9 and e9
//!    sit 0.7 sigma high.
//! 3. **From-scratch inference pipeline** (the paper's models 1-4):
//!    [`sim_grid`] integrates scattered-disk particles over (m9, a9, e9, i9)
//!    (at `Paper` scale the 121 Table 2 points), [`kde`] turns them into
//!    bias-weighted likelihoods of the 11 objects, [`gp`] emulates the
//!    surface and [`mcmc`] samples it; [`pipeline`] wires them. Only reduced
//!    scales run (the paper scale is ~3,000 CPU-days); they validate the
//!    machinery, not the posterior.
//!
//! What still blocks a full recomputation: the authors' per-object bias
//! maps (their discovery positions and magnitudes come from MPC observation
//! records), Brown (2017)'s refit latitude distribution, the 121
//! simulations' particle histories (only their maximum likelihoods are
//! printed, not the angular likelihood maps), and the emulator's artificial
//! points and prior box.
//!
//! Downstream survey crates consume the *published* posterior through
//! [`p9_core::data::posterior`], not this crate.

pub mod bias;
pub mod gp;
pub mod kde;
pub mod mcmc;
pub mod pipeline;
pub mod plots;
pub mod published_grid;
pub mod sample;
pub mod sim_grid;
pub mod statistical_measures;
