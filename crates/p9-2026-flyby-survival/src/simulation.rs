//! The flyby experiment of Sect. 2.2.
//!
//! The Sun–star relative motion is the exact two-body hyperbola, advanced
//! with [`kepler_drift`] under μ = GM☉(1 + M⋆). Planet 9 is a massless
//! tracer in the heliocentric frame, integrated with a drift–kick–drift
//! splitting: an exact Kepler drift about the Sun, and a kick from the
//! star's direct pull plus the indirect term (the star's pull on the Sun),
//! [`perturbation_acceleration`]. The step is adaptive, a fraction
//! [`STEP_ETA`] of the shortest of the tracer–star and Sun–star crossing
//! and free-fall times and of the tracer's orbital period.
//!
//! The known planets only decide whether an ejection is clean or messy, so
//! they are integrated only in runs where Planet 9 is ejected: as massive
//! bodies with their mutual gravity ([`planets_through_flyby`], as the
//! paper's rebound runs do), and, for comparison with the reduced model,
//! as Sun-only tracers.
//!
//! A [`Setup`] fixes everything the paper leaves open or the first
//! author's repository states differently: the stellar population, the
//! draws, the schedule and the messy criterion. [`Setup::AUTHOR_CODE`] is
//! the headline, [`Setup::AUTHOR_CODE_SNAPSHOT`] the repository as it
//! stands, and [`Setup::paper_text`] our earlier reading of the text alone
//! (what [`run_ensemble`] runs).

use p9_core::constants::{AU_KM, DAY_S, GM_SUN, TWO_PI, YEAR_DAYS};
use p9_core::integrator::kepler_step::kepler_drift;
use p9_core::integrator::kick::perturbation_acceleration;
use p9_core::types::{cartesian_to_elements, elements_to_cartesian, StateVector};
use rand::rngs::StdRng;
use rand::SeedableRng;
use rayon::prelude::*;

use crate::planets::{known_planets_j2000, planets_through_flyby_on};
use crate::sampling::{
    sample_flyby, sample_flyby_cone, sample_p9, sample_p9_author_code, Draws, FlybyDraw, P9Draw,
    Population,
};
use crate::{Schedule, DE_MESSY, DE_RELATIVE_SNAPSHOT, ROOT_TWO_MINUS_ONE, SUN_KICK_MS};

/// What makes a known planet "perturbed", and so an ejection messy.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MessyCriterion {
    /// The paper (Sect. 2.2 step 4, Table 3): some known body's
    /// eccentricity differs from the unperturbed run's by ≥ 0.05.
    AbsoluteDe,
    /// The repository (`p9Functions.py` lines 427–430): some known body's
    /// eccentricity is more than 10% above or below the unperturbed run's,
    /// or exceeds 1.
    RelativeDe,
}

/// One complete recipe for the experiment: who the stars are, how Planet 9
/// and the trajectory are drawn, when the star appears and the run ends,
/// and what counts as messy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Setup {
    pub population: Population,
    pub draws: Draws,
    pub schedule: Schedule,
    pub messy: MessyCriterion,
    /// Integrate the known planets in every run rather than only when
    /// Planet 9 is ejected. Needed for the repository's four classes
    /// ([`EnsembleSummary::n_known_perturbed`],
    /// [`EnsembleSummary::n_resonance_only`]); about ten times slower.
    pub planets_in_every_run: bool,
}

impl Setup {
    /// Our reading of the paper's text for population `pop`: an aim point
    /// uniform in area within 1 kAU, the paper's schedule and its 0.05
    /// criterion. What [`run_ensemble`] runs.
    pub const fn paper_text(population: Population) -> Setup {
        Setup {
            population,
            draws: Draws::PaperText,
            schedule: Schedule::Paper,
            messy: MessyCriterion::AbsoluteDe,
            planets_in_every_run: false,
        }
    }

    /// THE HEADLINE. Sampling as read from the first author's repository
    /// ([`Population::AUTHOR_CODE`], [`Draws::AuthorCode`]); where the
    /// repository and the paper's text disagree, the paper's stated value:
    /// a 60,000 yr run with the star generated at 15,000 yr, and
    /// |Δe| ≥ 0.05 for messy.
    pub const AUTHOR_CODE: Setup = Setup {
        population: Population::AUTHOR_CODE,
        draws: Draws::AuthorCode,
        schedule: Schedule::Paper,
        messy: MessyCriterion::AbsoluteDe,
        planets_in_every_run: false,
    };

    /// The repository snapshot as it stands, including the two values the
    /// paper's text contradicts: the launcher's 15,000 yr run (star at
    /// 3,750 yr) and the 10% relative eccentricity criterion; and the
    /// repository's own resonance test in place of ours.
    pub const AUTHOR_CODE_SNAPSHOT: Setup = Setup {
        population: Population::AUTHOR_CODE,
        draws: Draws::AuthorCode,
        schedule: Schedule::Snapshot,
        messy: MessyCriterion::RelativeDe,
        planets_in_every_run: false,
    };
}

/// Step-size fraction of the local crossing / free-fall times and of the
/// tracer's orbital period. The ensemble statistics are unchanged between
/// 0.03 and 0.003 (identical classifications of 20,000 runs), so 0.02
/// leaves margin.
pub const STEP_ETA: f64 = 0.02;

/// What one tracer did during the flyby.
#[derive(Debug, Clone, Copy)]
pub struct TracerTrack {
    /// Heliocentric state at the end of the run.
    pub final_state: StateVector,
    /// Closest tracer–star distance seen (AU).
    pub min_star_distance_au: f64,
}

/// Integrate one massless tracer from heliocentric `init` through the
/// flyby (star starting at `flyby.initial` relative to the Sun) for
/// `t_end` days, with step fraction `eta`.
pub fn integrate_tracer(init: StateVector, flyby: &FlybyDraw, t_end: f64, eta: f64) -> TracerTrack {
    let gm_star = GM_SUN * flyby.mass_solar;
    let mu_rel = GM_SUN * (1.0 + flyby.mass_solar);
    let star_at = |t: f64| kepler_drift(&flyby.initial, t, mu_rel);

    let mut x = init;
    let mut star = flyby.initial;
    let mut t = 0.0;
    let mut min_d = (x.pos - star.pos).norm();
    while t < t_end {
        let d_vec = x.pos - star.pos;
        let d = d_vec.norm();
        let v_rel = (x.vel - star.vel).norm().max(1e-12);
        let rs = star.pos.norm();
        let vs = star.vel.norm().max(1e-12);
        let mut dt = (d / v_rel)
            .min((d.powi(3) / gm_star).sqrt())
            .min(rs / vs)
            .min((rs.powi(3) / mu_rel).sqrt())
            * eta;
        let r = x.pos.norm();
        let energy = 0.5 * x.vel.norm_squared() - GM_SUN / r;
        if energy < 0.0 {
            let a = -GM_SUN / (2.0 * energy);
            let period = TWO_PI * (a.powi(3) / GM_SUN).sqrt();
            dt = dt.min(period * eta);
        }
        dt = dt.min(t_end - t);

        x = kepler_drift(&x, 0.5 * dt, GM_SUN);
        let star_mid = star_at(t + 0.5 * dt);
        let acc = perturbation_acceleration(&x.pos, &star_mid.pos, gm_star);
        x.vel += acc * dt;
        x = kepler_drift(&x, 0.5 * dt, GM_SUN);
        t += dt;
        star = star_at(t);

        min_d = min_d.min((x.pos - star.pos).norm());
    }
    TracerTrack {
        final_state: x,
        min_star_distance_au: min_d,
    }
}

/// Classification of one run (Table 3).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Outcome {
    /// Planet 9 still bound to the Sun.
    NoEjection,
    /// Clean, flyby passed through the Eq. 6 danger cross section.
    P9Ejection,
    /// Clean, missed the cross section, Sun's final velocity > 200 m/s.
    SolarEjection,
    /// Clean, missed the cross section, Sun's final velocity < 200 m/s.
    HybridEjection,
    /// Some known planet changed eccentricity by ≥ 0.05. The paper also
    /// counts a broken Pluto–Neptune resonance as messy but found that it
    /// never added a case (Sect. 3.1); we find that it does, so resonance
    /// breaking is recorded separately ([`RunRecord::resonance_broken`]) to
    /// keep the class comparable with the published counts.
    Messy,
}

/// Everything recorded about one run.
#[derive(Debug, Clone, Copy)]
pub struct RunRecord {
    pub p9: P9Draw,
    pub flyby: FlybyDraw,
    pub outcome: Outcome,
    /// Whether the flyby passed inside the Eq. 6 impact parameter of P9.
    pub in_cross_section: bool,
    /// Closest approach of the star to Planet 9 (AU).
    pub min_dist_p9_au: f64,
    /// Closest approach of the star to the Sun (AU).
    pub min_dist_sun_au: f64,
    /// The Sun's speed at the end, in the frame where it started at rest (m/s).
    pub sun_final_speed_ms: f64,
    /// Largest |Δe| among Jupiter … Pluto at the end of the run relative
    /// to the unperturbed run, with mutual planetary gravity (only
    /// computed when P9 is ejected or [`Setup::planets_in_every_run`]).
    pub max_planet_de: f64,
    /// Largest relative change of the Jacobi eccentricities, the quantity
    /// of [`MessyCriterion::RelativeDe`] (computed with `max_planet_de`).
    pub max_planet_relative_de: f64,
    /// The same as `max_planet_de` with the planets as Sun-only tracers
    /// (the reduced model; only computed when P9 is ejected).
    pub max_planet_de_sun_only: f64,
    /// Whether the Pluto–Neptune resonance broke: on [`Schedule::Paper`],
    /// the 3:2 resonant argument circulated; on [`Schedule::Snapshot`],
    /// the repository's own test failed.
    pub resonance_broken: bool,
    /// Whether the known planets were integrated in this run.
    pub planets_integrated: bool,
}

impl RunRecord {
    /// Whether a known planet counts as perturbed under `criterion`.
    pub fn known_perturbed(&self, criterion: MessyCriterion) -> bool {
        match criterion {
            MessyCriterion::AbsoluteDe => self.max_planet_de >= DE_MESSY,
            MessyCriterion::RelativeDe => self.max_planet_relative_de > DE_RELATIVE_SNAPSHOT,
        }
    }

    /// The outcome class under `criterion` (the recorded [`Self::outcome`]
    /// is this for the criterion of the run's [`Setup`]).
    pub fn outcome_under(&self, criterion: MessyCriterion) -> Outcome {
        if self.outcome == Outcome::NoEjection {
            Outcome::NoEjection
        } else if self.known_perturbed(criterion) {
            Outcome::Messy
        } else if self.in_cross_section {
            Outcome::P9Ejection
        } else if self.sun_final_speed_ms > SUN_KICK_MS {
            Outcome::SolarEjection
        } else {
            Outcome::HybridEjection
        }
    }
}

/// Closest approach of the Sun–star hyperbola within [0, t_end] (AU).
fn sun_closest_approach(flyby: &FlybyDraw, t_end: f64) -> f64 {
    let mu = GM_SUN * (1.0 + flyby.mass_solar);
    let s = &flyby.initial;
    let h = s.pos.cross(&s.vel);
    let e_vec = s.vel.cross(&h) / mu - s.pos / s.pos.norm();
    let e = e_vec.norm();
    let p = h.norm_squared() / mu;
    let q = p / (1.0 + e);
    // If the first pericentre passage is reached within the window, it is
    // q; otherwise it is the end-point distance (the star is still
    // inbound). A very slow, heavy star can be bound to the Sun; then the
    // first passage is at (2π − M₀)/n, M₀ the (inbound) mean anomaly.
    if e < 1.0 {
        let el = cartesian_to_elements(s, mu);
        let n = (mu / el.a.powi(3)).sqrt();
        let t_peri = (TWO_PI - el.mean_anomaly).rem_euclid(TWO_PI) / n;
        return if t_peri <= t_end {
            q
        } else {
            kepler_drift(s, t_end, mu).pos.norm()
        };
    }
    let end = kepler_drift(s, t_end, mu);
    if end.pos.dot(&end.vel) > 0.0 {
        q
    } else {
        end.pos.norm()
    }
}

/// The Eq. 6 impact parameter for ejection, b = 2GM⋆ / ((√2 − 1) v_orb v∞),
/// with v_orb the circular speed at Planet 9's semi-major axis (AU).
pub fn ejection_impact_parameter_au(mass_solar: f64, a_au: f64, v_inf_au_day: f64) -> f64 {
    let v_orb = (GM_SUN / a_au).sqrt();
    2.0 * GM_SUN * mass_solar / (ROOT_TWO_MINUS_ONE * v_orb * v_inf_au_day)
}

/// Simulate one random flyby (steps 1–5 of Sect. 2.2) of population `pop`
/// under our reading of the paper's text, [`Setup::paper_text`].
pub fn run_one(seed: u64, index: u64, pop: &Population) -> RunRecord {
    run_one_with(seed, index, &Setup::paper_text(*pop))
}

/// Simulate one random flyby under `setup`.
pub fn run_one_with(seed: u64, index: u64, setup: &Setup) -> RunRecord {
    let mut rng = StdRng::seed_from_u64(seed ^ index.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let pop = &setup.population;
    let (p9, flyby) = match setup.draws {
        Draws::PaperText => {
            let p9 = sample_p9(&mut rng);
            (p9, sample_flyby(&mut rng, pop))
        }
        Draws::AuthorCode => {
            let p9 = sample_p9_author_code(&mut rng);
            (p9, sample_flyby_cone(&mut rng, pop))
        }
    };
    let schedule = setup.schedule;
    let t_end = schedule.flyby_yr() * YEAR_DAYS;

    // Planet 9 coasts until the star is generated.
    let p9_start = kepler_drift(
        &elements_to_cartesian(&p9.elements, GM_SUN),
        schedule.settle_yr() * YEAR_DAYS,
        GM_SUN,
    );
    let track = integrate_tracer(p9_start, &flyby, t_end, STEP_ETA);
    let e_final = cartesian_to_elements(&track.final_state, GM_SUN).e;
    let ejected = e_final > 1.0;

    let b_crit =
        ejection_impact_parameter_au(flyby.mass_solar, p9.elements.a, flyby.initial.vel.norm());
    let in_cross_section = track.min_star_distance_au < b_crit;

    let mu_rel = GM_SUN * (1.0 + flyby.mass_solar);
    let star_end = kepler_drift(&flyby.initial, t_end, mu_rel);
    let frac = flyby.mass_solar / (1.0 + flyby.mass_solar);
    let sun_final_speed_ms =
        frac * (star_end.vel - flyby.initial.vel).norm() * AU_KM * 1000.0 / DAY_S;

    let mut max_planet_de = 0.0_f64;
    let mut max_planet_relative_de = 0.0_f64;
    let mut max_planet_de_sun_only = 0.0_f64;
    let mut resonance_broken = false;
    let planets_integrated = ejected || setup.planets_in_every_run;
    if planets_integrated {
        let planets = planets_through_flyby_on(&flyby, schedule);
        max_planet_de = planets.max_de;
        max_planet_relative_de = planets.max_relative_de;
        resonance_broken = match schedule {
            Schedule::Paper => planets.resonance_broken(),
            Schedule::Snapshot => planets.snapshot_resonance_failed,
        };
    }
    if ejected {
        for body in known_planets_j2000() {
            let e0 = cartesian_to_elements(&body.state, GM_SUN).e;
            let end = integrate_tracer(body.state, &flyby, t_end, STEP_ETA);
            let e1 = cartesian_to_elements(&end.final_state, GM_SUN).e;
            max_planet_de_sun_only = max_planet_de_sun_only.max((e1 - e0).abs());
        }
    }

    let mut record = RunRecord {
        p9,
        flyby,
        // Any ejected class; settled by `outcome_under` just below.
        outcome: if ejected {
            Outcome::Messy
        } else {
            Outcome::NoEjection
        },
        in_cross_section,
        min_dist_p9_au: track.min_star_distance_au,
        min_dist_sun_au: sun_closest_approach(&flyby, t_end),
        sun_final_speed_ms,
        max_planet_de,
        max_planet_relative_de,
        max_planet_de_sun_only,
        resonance_broken,
        planets_integrated,
    };
    record.outcome = record.outcome_under(setup.messy);
    record
}

/// Width of the closest-approach-to-Planet-9 bins of Fig. 3 (AU).
pub const FIG3_BIN_AU: f64 = 5.0;
/// Number of Fig. 3 bins (0–1000 AU).
pub const FIG3_BINS: usize = 200;

/// Counts over an ensemble of runs (Sect. 3, Tables 2 and 3, Figs. 3 and 5).
#[derive(Debug, Clone)]
pub struct EnsembleSummary {
    pub n_runs: usize,
    pub n_clean: usize,
    pub n_messy: usize,
    pub n_p9: usize,
    pub n_solar: usize,
    pub n_hybrid: usize,
    /// Non-messy runs inside the cross section that did not eject P9.
    pub n_cross_no_impact: usize,
    /// Messy runs inside the cross section.
    pub n_messy_in_cross: usize,
    /// Messy runs where the star came closer to the Sun than to Planet 9.
    pub n_messy_closer_to_sun: usize,
    /// Messy runs where the star never came within 200 AU of Planet 9.
    pub n_messy_beyond_200: usize,
    /// Clean runs with both of the above.
    pub n_clean_sunward_and_beyond_200: usize,
    /// Clean ejections (|Δe| < 0.05 everywhere) after which the
    /// Pluto–Neptune resonant argument circulates; the paper's resonance
    /// criterion would make these messy, but it reports none (Sect. 3.1).
    pub n_clean_resonance_broken: usize,
    /// Ejections the reduced model (Sun-only planet tracers, |Δe| ≥ 0.05
    /// from the initial orbit) would call messy.
    pub n_messy_sun_only: usize,
    /// Ejections whose clean/messy label differs between the two models.
    pub n_label_changed: usize,
    /// Runs in which the known planets were integrated: the ejections, or
    /// every run with [`Setup::planets_in_every_run`].
    pub n_planets_integrated: usize,
    /// Of those, runs with a known planet perturbed under the setup's
    /// criterion, whether or not Planet 9 was ejected: the repository's
    /// "known planets perturbed" class (`p9MassRun.py` lines 110–126).
    /// Zero after [`EnsembleSummary::reclassified`].
    pub n_known_perturbed: usize,
    /// Of those, runs with no known planet perturbed but the resonance
    /// broken: the repository's "off resonance" class (lines 128–135).
    /// Zero after [`EnsembleSummary::reclassified`].
    pub n_resonance_only: usize,
    /// Runs per closest-approach-to-P9 bin (Fig. 3).
    pub fig3_runs: [u32; FIG3_BINS],
    /// Ejections (any) per bin.
    pub fig3_ejected: [u32; FIG3_BINS],
    /// Clean ejections per bin.
    pub fig3_clean: [u32; FIG3_BINS],
    /// Every run that ejected Planet 9 (Fig. 5's coloured points).
    pub ejections: Vec<RunRecord>,
}

impl Default for EnsembleSummary {
    fn default() -> Self {
        Self {
            n_runs: 0,
            n_clean: 0,
            n_messy: 0,
            n_p9: 0,
            n_solar: 0,
            n_hybrid: 0,
            n_cross_no_impact: 0,
            n_messy_in_cross: 0,
            n_messy_closer_to_sun: 0,
            n_messy_beyond_200: 0,
            n_clean_sunward_and_beyond_200: 0,
            n_clean_resonance_broken: 0,
            n_messy_sun_only: 0,
            n_label_changed: 0,
            n_planets_integrated: 0,
            n_known_perturbed: 0,
            n_resonance_only: 0,
            fig3_runs: [0; FIG3_BINS],
            fig3_ejected: [0; FIG3_BINS],
            fig3_clean: [0; FIG3_BINS],
            ejections: Vec::new(),
        }
    }
}

impl EnsembleSummary {
    pub fn n_ejected(&self) -> usize {
        self.n_clean + self.n_messy
    }
    /// Fraction of flybys within 1 kAU that eject Planet 9 (paper: 0.262%).
    pub fn ejection_rate(&self) -> f64 {
        self.n_ejected() as f64 / self.n_runs as f64
    }
    /// Fraction that eject it cleanly (paper: 0.176%).
    pub fn clean_rate(&self) -> f64 {
        self.n_clean as f64 / self.n_runs as f64
    }
    /// Messy share of all ejections (paper: 32.9%).
    pub fn messy_fraction(&self) -> f64 {
        self.n_messy as f64 / self.n_ejected() as f64
    }
    /// Shares of the clean ejections: (P9, Solar, Hybrid) (paper: 59.4,
    /// 32.3, 8.4%).
    pub fn subtype_fractions(&self) -> (f64, f64, f64) {
        let c = self.n_clean as f64;
        (
            self.n_p9 as f64 / c,
            self.n_solar as f64 / c,
            self.n_hybrid as f64 / c,
        )
    }
    /// Fraction of (non-messy) flybys through the cross section that end
    /// in a clean ejection (paper: 22.3%, Table 2).
    pub fn cross_section_success(&self) -> f64 {
        self.n_p9 as f64 / (self.n_p9 + self.n_cross_no_impact) as f64
    }
    /// Fraction of all flybys that are non-messy and pass through the
    /// cross section (paper: (3830 + 1097)/1,050,040 = 0.469%, Table 2).
    pub fn clean_cross_fraction(&self) -> f64 {
        (self.n_p9 + self.n_cross_no_impact) as f64 / self.n_runs as f64
    }
    /// Fig. 3: (bin centre AU, any-ejection %, clean %) for bins with runs,
    /// merging `merge` adjacent 5 AU bins.
    pub fn fig3_curve(&self, merge: usize) -> Vec<(f64, f64, f64)> {
        let mut out = Vec::new();
        for k in (0..FIG3_BINS).step_by(merge) {
            let hi = (k + merge).min(FIG3_BINS);
            let runs: u32 = self.fig3_runs[k..hi].iter().sum();
            if runs == 0 {
                continue;
            }
            let ej: u32 = self.fig3_ejected[k..hi].iter().sum();
            let cl: u32 = self.fig3_clean[k..hi].iter().sum();
            let centre = FIG3_BIN_AU * 0.5 * (k + hi) as f64;
            out.push((
                centre,
                100.0 * ej as f64 / runs as f64,
                100.0 * cl as f64 / runs as f64,
            ));
        }
        out
    }

    fn merge(mut self, b: Self) -> Self {
        self.n_runs += b.n_runs;
        self.n_clean += b.n_clean;
        self.n_messy += b.n_messy;
        self.n_p9 += b.n_p9;
        self.n_solar += b.n_solar;
        self.n_hybrid += b.n_hybrid;
        self.n_cross_no_impact += b.n_cross_no_impact;
        self.n_messy_in_cross += b.n_messy_in_cross;
        self.n_messy_closer_to_sun += b.n_messy_closer_to_sun;
        self.n_messy_beyond_200 += b.n_messy_beyond_200;
        self.n_clean_sunward_and_beyond_200 += b.n_clean_sunward_and_beyond_200;
        self.n_clean_resonance_broken += b.n_clean_resonance_broken;
        self.n_messy_sun_only += b.n_messy_sun_only;
        self.n_label_changed += b.n_label_changed;
        self.n_planets_integrated += b.n_planets_integrated;
        self.n_known_perturbed += b.n_known_perturbed;
        self.n_resonance_only += b.n_resonance_only;
        for k in 0..FIG3_BINS {
            self.fig3_runs[k] += b.fig3_runs[k];
            self.fig3_ejected[k] += b.fig3_ejected[k];
            self.fig3_clean[k] += b.fig3_clean[k];
        }
        self.ejections.extend(b.ejections);
        self
    }

    /// Fig. 5 summary for one outcome class: the given quantile of the
    /// star's closest approach to the Sun and to Planet 9 (AU), and of the
    /// star's mass (M☉) and speed (km/s). `None` if the class is empty.
    pub fn class_quantiles(&self, class: Outcome, q: f64) -> Option<[f64; 4]> {
        let runs: Vec<&RunRecord> = self
            .ejections
            .iter()
            .filter(|r| r.outcome == class)
            .collect();
        if runs.is_empty() {
            return None;
        }
        let quantile = |f: &dyn Fn(&RunRecord) -> f64| {
            let mut v: Vec<f64> = runs.iter().map(|r| f(r)).collect();
            v.sort_by(f64::total_cmp);
            v[((v.len() - 1) as f64 * q).round() as usize]
        };
        Some([
            quantile(&|r| r.min_dist_sun_au),
            quantile(&|r| r.min_dist_p9_au),
            quantile(&|r| r.flyby.mass_solar),
            quantile(&|r| r.flyby.speed_kms),
        ])
    }
}

/// Run `n` flybys of population `pop` in parallel, under our reading of
/// the paper's text ([`Setup::paper_text`]), and tally them.
pub fn run_ensemble(n: usize, seed: u64, pop: &Population) -> EnsembleSummary {
    run_ensemble_with(n, seed, &Setup::paper_text(*pop))
}

/// Run `n` flybys under `setup` in parallel and tally them.
pub fn run_ensemble_with(n: usize, seed: u64, setup: &Setup) -> EnsembleSummary {
    (0..n as u64)
        .into_par_iter()
        .map(|i| run_one_with(seed, i, setup))
        .fold(EnsembleSummary::default, |mut s, r| {
            tally_run(&mut s, &r, setup.messy);
            tally_ejection(&mut s, &r);
            s
        })
        .reduce(EnsembleSummary::default, EnsembleSummary::merge)
}

impl EnsembleSummary {
    /// The same ensemble with its ejections classified clean or messy
    /// under `criterion` instead (both eccentricity comparisons are
    /// recorded for every ejection, so this needs no new integration).
    /// The repository's all-run classes, [`Self::n_known_perturbed`] and
    /// [`Self::n_resonance_only`], are not carried over.
    pub fn reclassified(&self, criterion: MessyCriterion) -> EnsembleSummary {
        let mut out = EnsembleSummary {
            n_runs: self.n_runs,
            n_cross_no_impact: self.n_cross_no_impact,
            n_planets_integrated: self.n_planets_integrated,
            fig3_runs: self.fig3_runs,
            ..EnsembleSummary::default()
        };
        for r in &self.ejections {
            let mut r = *r;
            r.outcome = r.outcome_under(criterion);
            out.ejections.push(r);
            tally_ejection(&mut out, &r);
        }
        out
    }
}

/// Counts that do not depend on how an ejection is labelled.
fn tally_run(s: &mut EnsembleSummary, r: &RunRecord, criterion: MessyCriterion) {
    s.n_runs += 1;
    let bin = (r.min_dist_p9_au / FIG3_BIN_AU) as usize;
    if bin < FIG3_BINS {
        s.fig3_runs[bin] += 1;
    }
    if r.planets_integrated {
        s.n_planets_integrated += 1;
        if r.known_perturbed(criterion) {
            s.n_known_perturbed += 1;
        } else if r.resonance_broken {
            s.n_resonance_only += 1;
        }
    }
    if r.outcome == Outcome::NoEjection {
        s.n_cross_no_impact += r.in_cross_section as usize;
    } else {
        s.ejections.push(*r);
    }
}

/// Counts of one ejection under its recorded [`RunRecord::outcome`].
fn tally_ejection(s: &mut EnsembleSummary, r: &RunRecord) {
    if r.outcome == Outcome::NoEjection {
        return;
    }
    let sunward = r.min_dist_sun_au < r.min_dist_p9_au;
    let beyond = r.min_dist_p9_au > 200.0;
    let bin = (r.min_dist_p9_au / FIG3_BIN_AU) as usize;
    if bin < FIG3_BINS {
        s.fig3_ejected[bin] += 1;
        if r.outcome != Outcome::Messy {
            s.fig3_clean[bin] += 1;
        }
    }
    let sun_only_messy = r.max_planet_de_sun_only >= DE_MESSY;
    s.n_messy_sun_only += sun_only_messy as usize;
    s.n_label_changed += (sun_only_messy != (r.outcome == Outcome::Messy)) as usize;
    match r.outcome {
        Outcome::NoEjection => {}
        Outcome::Messy => {
            s.n_messy += 1;
            s.n_messy_in_cross += r.in_cross_section as usize;
            s.n_messy_closer_to_sun += sunward as usize;
            s.n_messy_beyond_200 += beyond as usize;
        }
        clean => {
            s.n_clean += 1;
            s.n_clean_resonance_broken += r.resonance_broken as usize;
            s.n_clean_sunward_and_beyond_200 += (sunward && beyond) as usize;
            match clean {
                Outcome::P9Ejection => s.n_p9 += 1,
                Outcome::SolarEjection => s.n_solar += 1,
                _ => s.n_hybrid += 1,
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use nalgebra::Vector3;
    use p9_core::constants::KMS_TO_AUDAY;
    use p9_core::types::OrbitalElements;

    fn flyby(mass_solar: f64, speed_kms: f64, b_au: f64) -> FlybyDraw {
        let along = (5000.0_f64.powi(2) - b_au * b_au).sqrt();
        FlybyDraw {
            mass_solar,
            speed_kms,
            impact_parameter_au: b_au,
            initial: StateVector::new(
                Vector3::new(-along, b_au, 0.0),
                Vector3::new(speed_kms * KMS_TO_AUDAY, 0.0, 0.0),
            ),
        }
    }

    fn p9_state() -> StateVector {
        let el = OrbitalElements {
            a: 500.0,
            e: 0.25,
            i: 0.3,
            omega_big: 0.0,
            omega: 2.0,
            mean_anomaly: 3.0,
        };
        elements_to_cartesian(&el, GM_SUN)
    }

    #[test]
    fn negligible_star_leaves_the_orbit_alone() {
        let f = flyby(1e-9, 20.0, 300.0);
        let t_end = 45_000.0 * YEAR_DAYS;
        let end = integrate_tracer(p9_state(), &f, t_end, STEP_ETA);
        let e0 = cartesian_to_elements(&p9_state(), GM_SUN);
        let e1 = cartesian_to_elements(&end.final_state, GM_SUN);
        assert!((e1.a - e0.a).abs() < 1e-6 * e0.a);
        assert!((e1.e - e0.e).abs() < 1e-8);
    }

    #[test]
    fn strong_encounter_is_step_converged() {
        // A 1 M☉ star at 8 km/s aimed 150 AU from the Sun, through the
        // region Planet 9 occupies: the outcome must not depend on the step.
        let f = flyby(1.0, 8.0, 150.0);
        let t_end = 45_000.0 * YEAR_DAYS;
        let a = integrate_tracer(p9_state(), &f, t_end, STEP_ETA);
        let b = integrate_tracer(p9_state(), &f, t_end, STEP_ETA / 4.0);
        let ea = cartesian_to_elements(&a.final_state, GM_SUN);
        let eb = cartesian_to_elements(&b.final_state, GM_SUN);
        assert!((ea.e - eb.e).abs() < 1e-3 * eb.e, "e {} vs {}", ea.e, eb.e);
        assert!(
            (ea.a - eb.a).abs() < 1e-3 * eb.a.abs(),
            "a {} vs {}",
            ea.a,
            eb.a
        );
    }

    #[test]
    fn sun_closest_approach_matches_impact_parameter_for_fast_light_star() {
        // Focusing is negligible for 0.1 M☉ at 40 km/s: q ≈ b.
        let f = flyby(0.1, 40.0, 600.0);
        let q = sun_closest_approach(&f, 45_000.0 * YEAR_DAYS);
        assert!((q - 600.0).abs() < 1.0, "q = {q}");
    }

    #[test]
    fn sun_closest_approach_of_a_bound_star_is_its_pericentre() {
        // 8 M☉ at 0.3 km/s from 5000 AU is bound to the Sun and falls in
        // nearly radially; by 45 kyr it is past pericentre and inbound again.
        let f = flyby(8.0, 0.3, 500.0);
        let q = sun_closest_approach(&f, 45_000.0 * YEAR_DAYS);
        assert!(q < 100.0, "q = {q}");
    }
}
