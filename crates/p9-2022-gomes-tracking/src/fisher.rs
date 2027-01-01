//! The paper's Fisher forecast (Sections 3-5).
//!
//! Every observation of Table 3 ([`crate::observations`]) is differentiated
//! with respect to every parameter of the dynamical model of Section 3.2
//! along an N-body integration ([`crate::nbody`]):
//!
//! | parameters | number | prior |
//! |---|---|---|
//! | state of each planet at MJD 60000 | 48 | none |
//! | mass of each planet | 8 | Table 2 |
//! | mass of the Sun | 1 | none |
//! | solar J2 | 1 | 0.05e-7 |
//! | mass of the Pluto system | 1 | Table 2 |
//! | masses of two main-belt rings | 2 | 3.3e-5 M_earth each |
//! | masses of two Kuiper-belt rings | 2 | 0.5e-2 M_earth each |
//! | masses of the 343 asteroids of DE430 | 343 | 20 measured; 50% for the rest |
//! | common rescaling of the 323 unmeasured asteroid masses | 1 | 20% |
//! | masses of the five canonical Planet X's | 5 | none |
//!
//! 412 in all, the paper's "(8 x 7) + 1 = 57" plus its other gravity
//! sources. The information is kept in square-root form: the whitened
//! partial derivatives of the observations of each [`Part`] are reduced by
//! orthogonal transformations to an upper-triangular factor `R` with
//! `R^T R = F` (eq. 14), which is far better conditioned than `F` when
//! millimetre ranges and arcsecond astrometry constrain the same orbits. A
//! scenario stacks the factors of its parts and the priors, triangularises
//! once more with the five tidal parameters last, and reads the
//! marginalised 5 x 5 Fisher matrix of eq. (17) off the last block.
//!
//! The uncertainty for a Planet X in any direction follows from eq. (A10),
//! `1/sigma_M^2 = a^T F a`, with `a` the decomposition of that direction's
//! tidal tensor over the five canonical ones. The Kuiper-belt covariance of
//! Sections 3.3-3.4 ([`crate::kuiper`]) is added to `F^-1` first.

use crate::bodies::{
    measured_asteroid_prior, SolarSystem, ASTEROID_GLOBAL_PRIOR, ASTEROID_INDIVIDUAL_PRIOR,
    EPOCH_MJD, J2_PRIOR, KUIPER_RING_PRIOR_EARTH, MAIN_BELT_RING_PRIOR_EARTH,
    PLANET_MASS_PRIOR_EARTH, PLUTO_MASS_PRIOR_EARTH,
};
use crate::nbody::{celestial_pole, Integrator, Layout, EARTH, N_PLANETS, N_TIDE};
use crate::observations::{observations, CassiniRanging, Measurement, Observation, Part};
use nalgebra::{DMatrix, SMatrix, SVector, Vector3};
use p9_core::forces::tidal_basis::canonical_directions;
use std::collections::BTreeMap;

/// Resolution of a forecast.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ForecastConfig {
    /// Integration step, days.
    pub step_days: f64,
    /// Number of asteroids (the most massive first) with a free mass.
    pub n_asteroids: usize,
    /// Which Cassini range points, and weights, stand for Table 3's row.
    pub cassini: CassiniRanging,
}

impl ForecastConfig {
    /// The paper's model, all 343 asteroids of DE430, at a half-day step
    /// (176 steps per orbit of Mercury).
    pub const PAPER: Self = Self {
        step_days: 0.5,
        n_asteroids: 343,
        cassini: CassiniRanging::JplPlusInpop,
    };
    /// The same model at a two-day step, four times quicker, for the
    /// default test suite. With fewer asteroids the forecast is quicker
    /// still but no longer the paper's: with the 40 most massive only, Mars
    /// ranging is not held back and "Old + Mars" drops from a median of 1.2
    /// to 0.2 M_earth.
    pub const REDUCED: Self = Self {
        step_days: 2.0,
        n_asteroids: 343,
        cassini: CassiniRanging::JplPlusInpop,
    };
}

/// An upper-triangular square-root information factor, built up row by row.
struct SqrtInformation {
    n: usize,
    r: DMatrix<f64>,
    pending: Vec<f64>,
}

impl SqrtInformation {
    fn new(n: usize) -> Self {
        Self {
            n,
            r: DMatrix::zeros(n, n),
            pending: Vec::new(),
        }
    }

    fn push(&mut self, row: &[f64]) {
        self.pending.extend_from_slice(row);
        if self.pending.len() >= 2 * self.n * self.n {
            self.reduce();
        }
    }

    /// Fold the pending rows into the factor.
    fn reduce(&mut self) {
        if self.pending.is_empty() {
            return;
        }
        let rows = self.pending.len() / self.n;
        let mut stacked = DMatrix::zeros(self.n + rows, self.n);
        stacked
            .view_mut((0, 0), (self.n, self.n))
            .copy_from(&self.r);
        for i in 0..rows {
            for j in 0..self.n {
                stacked[(self.n + i, j)] = self.pending[i * self.n + j];
            }
        }
        self.r = stacked.qr().r();
        self.pending.clear();
    }
}

/// Which data a scenario of Table 4 uses.
#[derive(Debug, Clone)]
pub struct Scenario {
    /// The parts included, each with a factor multiplying its measurement
    /// uncertainties (1 for the data as tabulated; Section 5.2.2 degrades
    /// them).
    pub parts: Vec<(Part, f64)>,
}

impl Scenario {
    fn of(parts: &[Part]) -> Self {
        Self {
            parts: parts.iter().map(|p| (*p, 1.0)).collect(),
        }
    }

    /// Section 5.2: published data plus the presumed Mars and Juno ranging
    /// up to 2021.
    pub fn nominal() -> Self {
        Self::of(&[
            Part::Old,
            Part::JunoCassini,
            Part::JunoPresumedTo2021,
            Part::Mars,
            Part::MarsPresumedTo2021,
        ])
    }

    /// Section 5.2.1: ranging restricted to observations already published.
    pub fn published_ranging() -> Self {
        Self::of(&[Part::Old, Part::JunoCassini, Part::Mars])
    }

    /// Section 5.2.1: all presumed data, Juno to 2025 and Mars to 2034.
    pub fn ranging_through_2034() -> Self {
        Self::of(&Part::ALL)
    }

    /// Section 5.3: neither Juno/Cassini nor Mars ranging.
    pub fn old_only() -> Self {
        Self::of(&[Part::Old])
    }

    /// Section 5.3: old data plus the nominal Juno/Cassini ranging.
    pub fn old_juno_cassini() -> Self {
        Self::of(&[Part::Old, Part::JunoCassini, Part::JunoPresumedTo2021])
    }

    /// Section 5.3: old data plus the nominal Mars ranging.
    pub fn old_mars() -> Self {
        Self::of(&[Part::Old, Part::Mars, Part::MarsPresumedTo2021])
    }

    /// Section 5.2.2: the nominal case with the Juno/Cassini or the Mars
    /// ranging uncertainties multiplied by `factor`.
    pub fn degraded(juno_cassini: f64, mars: f64) -> Self {
        Self {
            parts: vec![
                (Part::Old, 1.0),
                (Part::JunoCassini, juno_cassini),
                (Part::JunoPresumedTo2021, juno_cassini),
                (Part::Mars, mars),
                (Part::MarsPresumedTo2021, mars),
            ],
        }
    }
}

/// The square-root information of every part of the data on every
/// parameter, before priors.
pub struct Forecast {
    layout: Layout,
    /// Prior sigma of each parameter, `None` where the paper sets none.
    priors: Vec<Option<f64>>,
    parts: Vec<DMatrix<f64>>,
}

impl Forecast {
    /// Integrate the model over the span of the observations and gather
    /// their partial derivatives.
    pub fn build(system: &SolarSystem, config: ForecastConfig) -> Self {
        let n_asteroids = config.n_asteroids.min(system.asteroids.len());
        let layout = Layout { n_asteroids };
        // Parameters: the variational columns up to the tides, then the
        // common asteroid rescaling, then the five tides.
        let n_params = layout.n_columns() + 1;
        let global = layout.tide();
        let unmeasured: Vec<usize> = (0..n_asteroids)
            .filter(|i| measured_asteroid_prior(&system.asteroids[*i]).is_none())
            .map(|i| Layout::ASTEROID + i)
            .collect();

        // Observations by integration step from the epoch.
        let mut by_step: BTreeMap<i64, Vec<Observation>> = BTreeMap::new();
        for obs in observations(config.cassini) {
            let step = ((obs.mjd - EPOCH_MJD) / config.step_days).round() as i64;
            by_step.entry(step).or_default().push(obs);
        }
        let first = *by_step.keys().next().expect("observations");
        let last = *by_step.keys().next_back().expect("observations");

        let mut factors: Vec<SqrtInformation> = Part::ALL
            .iter()
            .map(|_| SqrtInformation::new(n_params))
            .collect();
        let pole = celestial_pole();
        let mut row = vec![0.0; n_params];
        let mut record = |integrator: &Integrator, list: &[Observation]| {
            for obs in list {
                let offset = integrator.position(obs.planet) - integrator.position(EARTH);
                let distance = offset.norm();
                let los = offset / distance;
                let east = pole.cross(&los).normalize();
                let north = los.cross(&east);
                let directions: Vec<Vector3<f64>> = match obs.measurement {
                    Measurement::Range => vec![los],
                    Measurement::Sky => vec![east / distance, north / distance],
                    Measurement::Baseline(angle) => {
                        vec![(angle.cos() * east + angle.sin() * north) / distance]
                    }
                };
                let weight = obs.count.sqrt() / obs.sigma;
                for u in directions {
                    row.fill(0.0);
                    for k in 0..3 {
                        let target = integrator.partials(obs.planet, k);
                        let earth = integrator.partials(EARTH, k);
                        let w = weight * u[k];
                        for c in 0..layout.tide() {
                            row[c] += w * (target[c] - earth[c]);
                        }
                        for c in 0..N_TIDE {
                            row[global + 1 + c] +=
                                w * (target[layout.tide() + c] - earth[layout.tide() + c]);
                        }
                    }
                    row[global] = unmeasured.iter().map(|c| row[*c]).sum();
                    factors[obs.part.index()].push(&row);
                }
            }
        };

        // Backward from the epoch, then forward.
        let mut back = Integrator::new(system, n_asteroids);
        for step in (first..=0).rev() {
            if let Some(list) = by_step.get(&step) {
                record(&back, list);
            }
            if step > first {
                back.step(-config.step_days);
            }
        }
        let mut forward = Integrator::new(system, n_asteroids);
        for step in 1..=last {
            forward.step(config.step_days);
            if let Some(list) = by_step.get(&step) {
                record(&forward, list);
            }
        }

        let mut priors: Vec<Option<f64>> = vec![None; n_params];
        for p in 0..N_PLANETS {
            priors[Layout::PLANET_MASS + p] = Some(PLANET_MASS_PRIOR_EARTH[p]);
        }
        priors[Layout::J2] = Some(J2_PRIOR);
        priors[Layout::PLUTO] = Some(PLUTO_MASS_PRIOR_EARTH);
        for k in 0..2 {
            priors[Layout::MAIN_RING + k] = Some(MAIN_BELT_RING_PRIOR_EARTH);
            priors[Layout::KUIPER_RING + k] = Some(KUIPER_RING_PRIOR_EARTH);
        }
        for (i, asteroid) in system.asteroids.iter().take(n_asteroids).enumerate() {
            priors[Layout::ASTEROID + i] =
                Some(measured_asteroid_prior(asteroid).unwrap_or(ASTEROID_INDIVIDUAL_PRIOR));
        }
        priors[global] = Some(ASTEROID_GLOBAL_PRIOR);

        Self {
            layout,
            priors,
            parts: factors
                .into_iter()
                .map(|mut f| {
                    f.reduce();
                    f.r
                })
                .collect(),
        }
    }

    pub fn layout(&self) -> Layout {
        self.layout
    }

    pub fn n_parameters(&self) -> usize {
        self.priors.len()
    }

    /// Eq. (17): the Fisher matrix of the five tidal masses for a scenario,
    /// marginalised over every other parameter.
    pub fn tidal(&self, scenario: &Scenario) -> TidalFisher {
        self.tidal_with(scenario, |_| true)
    }

    /// The same, with the nuisance parameters for which `free` returns
    /// `false` held fixed (their index is the column of [`Layout`]; the
    /// asteroid rescaling follows the last asteroid).
    pub fn tidal_with(&self, scenario: &Scenario, free: impl Fn(usize) -> bool) -> TidalFisher {
        let n = self.n_parameters();
        let n_nuisance = n - N_TIDE;
        let keep: Vec<usize> = (0..n).filter(|c| *c >= n_nuisance || free(*c)).collect();
        let n_prior = self.priors.iter().flatten().count();
        let mut stacked = DMatrix::zeros(scenario.parts.len() * n + n_prior, keep.len());
        for (k, (part, scale)) in scenario.parts.iter().enumerate() {
            let r = &self.parts[part.index()];
            for (j, c) in keep.iter().enumerate() {
                for i in 0..n {
                    stacked[(k * n + i, j)] = r[(i, *c)] / scale;
                }
            }
        }
        let mut next = scenario.parts.len() * n;
        for (j, c) in keep.iter().enumerate() {
            if let Some(sigma) = self.priors[*c] {
                stacked[(next, j)] = 1.0 / sigma;
                next += 1;
            }
        }
        // Unit column norms, so the triangular factor can be checked for
        // unconstrained nuisance parameters.
        let m = keep.len();
        let mut norms = vec![0.0; m];
        for (j, norm) in norms.iter_mut().enumerate() {
            *norm = stacked.column(j).norm();
            assert!(*norm > 0.0, "parameter {} is unconstrained", keep[j]);
            stacked.column_mut(j).scale_mut(1.0 / *norm);
        }
        let r = stacked.qr().r();
        for j in 0..m - N_TIDE {
            assert!(
                r[(j, j)].abs() > 1.0e-13,
                "nuisance parameter {} is degenerate ({:e})",
                keep[j],
                r[(j, j)]
            );
        }
        let block = SMatrix::<f64, 5, 5>::from_fn(|i, j| {
            r[(m - N_TIDE + i, m - N_TIDE + j)] * norms[m - N_TIDE + j]
        });
        TidalFisher {
            matrix: block.transpose() * block,
        }
    }
}

/// The marginalised Fisher matrix of the five canonical tidal masses, in
/// (Earth masses at 400 AU)^-2.
#[derive(Debug, Clone)]
pub struct TidalFisher {
    pub matrix: SMatrix<f64, 5, 5>,
}

impl TidalFisher {
    /// The information left when the covariance `extra` of an independent
    /// tidal field (the Kuiper belt's, Sections 3.3-3.4) is added to the
    /// covariance of the measurement.
    pub fn with_added_covariance(&self, extra: &SMatrix<f64, 5, 5>) -> Self {
        let covariance = self
            .matrix
            .try_inverse()
            .expect("tidal Fisher matrix is singular")
            + extra;
        Self {
            matrix: covariance
                .try_inverse()
                .expect("tidal covariance is singular"),
        }
    }

    /// The information of a field known only through its covariance.
    pub fn from_covariance(covariance: &SMatrix<f64, 5, 5>) -> Self {
        Self {
            matrix: covariance
                .try_inverse()
                .expect("tidal covariance is singular"),
        }
    }

    /// Eq. (A10): 1-sigma uncertainty (Earth masses) on the mass of a Planet
    /// X at 400 AU toward the ecliptic unit vector `n`.
    pub fn sigma_m(&self, n: &Vector3<f64>) -> f64 {
        let a = tidal_decomposition(n);
        1.0 / (a.transpose() * self.matrix * a)[(0, 0)].sqrt()
    }

    /// `sigma_M` over `n_points` directions spread evenly over the sky
    /// (a Fibonacci lattice), with the direction of each.
    pub fn sky_map(&self, n_points: usize) -> Vec<(Vector3<f64>, f64)> {
        let golden = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
        (0..n_points)
            .map(|k| {
                let z = 1.0 - (2.0 * k as f64 + 1.0) / n_points as f64;
                let rho = (1.0 - z * z).sqrt();
                let phi = golden * k as f64;
                let n = Vector3::new(rho * phi.cos(), rho * phi.sin(), z);
                (n, self.sigma_m(&n))
            })
            .collect()
    }

    /// Table 4 summary over a sky map of `n_points` directions.
    pub fn summary(&self, n_points: usize) -> SkySummary {
        SkySummary::of(&self.sky_map(n_points))
    }
}

/// Independent components (xx, yy, xy, xz, yz) of the traceless tidal
/// tensor `3 n n^T - 1` of a unit vector.
pub fn tidal_components(n: &Vector3<f64>) -> SVector<f64, 5> {
    SVector::<f64, 5>::new(
        3.0 * n.x * n.x - 1.0,
        3.0 * n.y * n.y - 1.0,
        3.0 * n.x * n.y,
        3.0 * n.x * n.z,
        3.0 * n.y * n.z,
    )
}

/// The five canonical masses whose tides add up to the tidal tensor with
/// these [`tidal_components`].
pub fn canonical_masses(components: &SVector<f64, 5>) -> SVector<f64, 5> {
    let dirs = canonical_directions();
    let basis = SMatrix::<f64, 5, 5>::from_fn(|row, col| tidal_components(&dirs[col])[row]);
    basis
        .lu()
        .solve(components)
        .expect("canonical directions span the tidal fields")
}

/// Eq. (A9): coefficients `a_i` such that the tidal field of a unit mass
/// toward `n` is the sum of `a_i` times the fields of the five canonical
/// masses.
pub fn tidal_decomposition(n: &Vector3<f64>) -> SVector<f64, 5> {
    canonical_masses(&tidal_components(&n.normalize()))
}

/// Summary of a sky map of `sigma_M`, as in the paper's Table 4.
#[derive(Debug, Clone, Copy)]
pub struct SkySummary {
    pub min: f64,
    pub median: f64,
    pub max: f64,
    /// Ecliptic latitude of the worst direction, degrees.
    pub max_latitude_deg: f64,
    /// Fraction of the sky with `sigma_M < 1`: 5 M_earth at 400 AU is a
    /// 5-sigma detection.
    pub f400: f64,
    /// Fraction of the sky with `sigma_M < 0.125`: the same at 800 AU.
    pub f800: f64,
    /// `sigma_M` below which 90% of the sky lies.
    pub p90: f64,
}

impl SkySummary {
    pub fn of(map: &[(Vector3<f64>, f64)]) -> Self {
        let mut sorted: Vec<&(Vector3<f64>, f64)> = map.iter().collect();
        sorted.sort_by(|a, b| a.1.total_cmp(&b.1));
        let n = sorted.len();
        let below = |x: f64| sorted.iter().filter(|p| p.1 < x).count() as f64 / n as f64;
        let worst = sorted[n - 1];
        Self {
            min: sorted[0].1,
            median: sorted[n / 2].1,
            max: worst.1,
            max_latitude_deg: worst.0.z.asin().to_degrees(),
            f400: below(1.0),
            f800: below(0.125),
            p90: sorted[(0.9 * n as f64) as usize].1,
        }
    }
}

/// Directions in the sky maps behind the Table 4 summaries.
pub const SKY_POINTS: usize = 20_000;

/// The rows of Table 4 that use no Trojan data, as (index of the row in
/// [`crate::published::TABLE_4`], our summary): the nominal case, published
/// ranging, ranging through 2034, old only, old + Juno/Cassini, old + Mars,
/// and the KBO floor. `kuiper` is the covariance of the Kuiper belt's tidal
/// field ([`crate::kuiper`]), added to every row.
pub fn table_4(forecast: &Forecast, kuiper: &SMatrix<f64, 5, 5>) -> Vec<(usize, SkySummary)> {
    let scenarios = [
        (0, Scenario::nominal()),
        (1, Scenario::published_ranging()),
        (2, Scenario::ranging_through_2034()),
        (3, Scenario::old_only()),
        (4, Scenario::old_juno_cassini()),
        (5, Scenario::old_mars()),
    ];
    let mut rows: Vec<(usize, SkySummary)> = scenarios
        .iter()
        .map(|(index, scenario)| {
            let fisher = forecast.tidal(scenario).with_added_covariance(kuiper);
            (*index, fisher.summary(SKY_POINTS))
        })
        .collect();
    rows.push((13, TidalFisher::from_covariance(kuiper).summary(SKY_POINTS)));
    rows
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use nalgebra::Matrix3;

    /// Any direction's tidal tensor is reproduced by the five canonical
    /// ones, and a canonical direction decomposes into itself.
    #[test]
    fn decomposition_reproduces_the_tidal_tensor() {
        let dirs = canonical_directions();
        let n = Vector3::new(0.3, -0.5, 0.8).normalize();
        let a = tidal_decomposition(&n);
        let mut sum = Matrix3::zeros();
        for (ai, d) in a.iter().zip(dirs.iter()) {
            sum += *ai * (3.0 * d * d.transpose() - Matrix3::identity());
        }
        let want = 3.0 * n * n.transpose() - Matrix3::identity();
        assert_relative_eq!(sum, want, epsilon = 1e-12);

        let a3 = tidal_decomposition(&dirs[2]);
        for k in 0..5 {
            assert_relative_eq!(a3[k], if k == 2 { 1.0 } else { 0.0 }, epsilon = 1e-12);
        }
    }

    /// The square-root factor reproduces the normal matrix of its rows.
    #[test]
    fn sqrt_information_matches_normal_equations() {
        let n = 4;
        let mut f = SqrtInformation::new(n);
        let mut normal = DMatrix::<f64>::zeros(n, n);
        for i in 0..50 {
            let row: Vec<f64> = (0..n)
                .map(|j| ((i * 7 + j * 13) % 11) as f64 - 5.0 + 0.1 * j as f64)
                .collect();
            for a in 0..n {
                for b in 0..n {
                    normal[(a, b)] += row[a] * row[b];
                }
            }
            f.push(&row);
        }
        f.reduce();
        let rebuilt = f.r.transpose() * &f.r;
        assert_relative_eq!(rebuilt, normal, epsilon = 1e-9);
    }
}
