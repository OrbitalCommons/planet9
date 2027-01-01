//! Single-annulus statistical coagulation code after Kenyon & Bromley (2015)
//! §3 (their *Orchestra* coagulation module, which is not public).
//!
//! # What follows the paper's text
//!
//! - Grid (§3.1): one annulus of width δa at semimajor axis a; mass batches
//!   spaced by δ = m_(k+1)/m_k with fixed boundaries and a floating mean mass
//!   m̄_k = M_k/N_k; r_min = 1 µm; the grid grows upward as needed; batches
//!   with fewer than 10⁹ bodies hold whole numbers of bodies (the paper uses
//!   integers below 10¹⁵; above 10⁹ the distinction is far below f64 rounding
//!   of the mass budget).
//! - Initial conditions (§3.2, §4): mono-disperse swarm, ρ_p = 1.5 g cm⁻³,
//!   e = 1.6 (h/V_K)², sin i = √2 v/V_K, i₀ = e₀/2, no gas.
//! - Collision rate n σ v f_g, particle-in-a-box (§3.3), with the cross-section
//!   and focusing factors of [`crate::rates`].
//! - Isolation of the largest bodies, eqs. 1–2.
//! - Outcomes, eqs. 3–6, with m_max,d = 0.2 m_esc and an r^(−q) debris tail
//!   placed in successively smaller bins; anything below the smallest bin
//!   leaves the grid (radiation pressure).
//! - Kinetic energy (§3.3): the merged body and every fragment get the
//!   mass-weighted specific horizontal and vertical energy of the colliding
//!   pair.
//! - Collisional damping, eqs. A3–A4, in the form of Kenyon & Luu (1998) eqs.
//!   A25–A26: each body is damped by collisions with bodies of its own bin
//!   and of smaller bins.
//! - Viscous stirring and dynamical friction: Ohtsuki et al. (2002), see
//!   [`crate::stirring`].
//!
//! # Where the text leaves a choice (none of these is tuned to a result)
//!
//! - α_coll: the paper says "0.57–0.855" without saying where each applies.
//!   The default is the upper value; growth times scale as 1/α_coll.
//! - Eqs. A3–A4 as printed are missing the 1/(m_k + m_l)² that makes them
//!   dimensionally consistent; with it the bracket is exactly the energy a
//!   body loses in a perfectly inelastic collision, so that is the form used.
//!   The anisotropy integrals I_e(β), I_i(β) (Hornung et al. 1985, not
//!   reprinted anywhere open) are replaced by their isotropic value: every
//!   collision damps h² and v² by the same fraction.
//! - Long-range stirring by distant oligarchs (Weidenschilling 1989) is left
//!   out: in Kenyon & Bromley (2008) eq. 13 it acts between annuli.
//! - Time stepping. Orchestra steps explicitly; with micron-sized debris that
//!   needs ~10⁶ steps per Gyr. Here populations are advanced with a
//!   linearly-implicit (Patankar) solve for the number and mean mass of every
//!   batch at the end of the step, followed by a conservative event pass that
//!   draws whole numbers of collisions where fewer than 10⁹ are expected, and
//!   velocities with a per-batch implicit update. A step is then limited by
//!   accuracy (`Config::tol`) rather than by the shortest collision time.
//!   Mass is conserved to rounding; `Sim::ledger` records any remainder.
//! - A collision whose remnant stays within half a bin of the larger body
//!   changes that batch's mass and leaves its number alone. A batch whose
//!   mean mass crosses a bin edge sheds bodies into the neighbouring bin
//!   until its mean is back at the edge if it is populous (N ≥ 10⁹), and
//!   moves whole to the bin of its mean mass if it is sparse, so that the
//!   largest bodies are followed without numerical diffusion.

use crate::rates::{debris_tail_weights, ejected_fraction, focusing, radius_of, PairGeometry};
use crate::stirring::stirring_rates;
use crate::{
    earth_mass_g, g_cgs, solar_mass_g, AU_CM, K_ISOLATION, LARGEST_FRAGMENT_FRAC, RHO_P,
    RING_WIDTH_FRAC,
};
use p9_core::constants::DAY_S;
use rayon::prelude::*;

/// Seconds per Julian year.
pub const YEAR_S: f64 = 365.25 * DAY_S;
/// Batches with fewer bodies than this hold whole numbers of bodies.
const SMALL_N: f64 = 1.0e9;

/// Set-up of one coagulation calculation.
#[derive(Clone, Debug)]
pub struct Config {
    /// Semimajor axis of the annulus (AU).
    pub a_au: f64,
    /// Width of the annulus as a fraction of a.
    pub width_frac: f64,
    /// Initial mass in solids (M⊕).
    pub m0_earth: f64,
    /// Initial planetesimal radius r₀ (cm).
    pub r0_cm: f64,
    /// Initial eccentricity e₀; the inclination starts at e₀/2.
    pub e0: f64,
    /// Mass spacing δ between adjacent bins.
    pub delta: f64,
    /// Smallest radius kept in the grid (cm).
    pub r_min_cm: f64,
    /// Bulk density of the solids (g cm⁻³).
    pub rho: f64,
    /// Exponent b of eq. 6.
    pub b: f64,
    /// Slope q of the debris size distribution.
    pub q: f64,
    /// Collision-rate constant α_coll.
    pub alpha_coll: f64,
    /// Whether collisions change masses (off for pure stirring/damping tests).
    pub collisions: bool,
    /// Seed for the stochastic rounding of collision numbers.
    pub seed: u64,
    /// Worker threads for the pair table.
    pub threads: usize,
    /// Accuracy scale: fractional change allowed per step.
    pub tol: f64,
}

impl Config {
    /// The paper's set-up (§3–4): M₀ = 15.79 M⊕ in a δa = 0.2a annulus,
    /// δ = 2^(1/4), r_min = 1 µm, and e₀ chosen by r₀ as in §4.
    pub fn paper(a_au: f64, r0_cm: f64, b: f64, q: f64) -> Self {
        let e0 = if r0_cm <= 1.0e5 * 1.001 {
            1.0e-4
        } else if r0_cm <= 1.0e6 * 1.001 {
            1.0e-3
        } else {
            1.0e-2
        };
        Self {
            a_au,
            width_frac: RING_WIDTH_FRAC,
            m0_earth: 15.79,
            r0_cm,
            e0,
            delta: 2.0_f64.powf(0.25),
            r_min_cm: 1.0e-4,
            rho: RHO_P,
            b,
            q,
            alpha_coll: 0.855,
            collisions: true,
            seed: 1,
            threads: 6,
            tol: 1.0,
        }
    }
}

/// One line of the recorded history.
#[derive(Clone, Copy, Debug)]
pub struct Sample {
    /// Time (yr).
    pub t_yr: f64,
    /// Radius of the largest body (cm).
    pub r_max_cm: f64,
    /// Mass still in the grid (g).
    pub mass_g: f64,
    /// Mass-weighted r.m.s. eccentricity of bodies smaller than 0.1 km, in
    /// units of the Hill eccentricity of the largest body (eq. 9).
    pub e_small_rel: f64,
}

#[derive(Clone, Copy)]
struct Pair {
    /// ε_ij A_ij: collisions per second per pair of bodies.
    a: f64,
    fesc: f64,
    /// Bin of the remnant (−1: none or below the grid).
    p: i32,
    /// Bin of the largest fragment (−1: none or below the grid).
    b: i32,
    /// The larger body keeps its batch: the collision changes its mass by
    /// less than half a bin, so it is booked as accretion or erosion of the
    /// batch (whose mean mass floats) rather than as a move between bins.
    stay: bool,
    /// Low-velocity viscous stirring of e², i².
    sv_p: f64,
    sv_q: f64,
    /// High-velocity viscous stirring of e², i².
    sv_ph: f64,
    sv_qh: f64,
    sd_p: f64,
    sd_q: f64,
}

struct Table {
    act: Vec<usize>,
    rows: Vec<Vec<Pair>>,
    m: Vec<f64>,
    /// Per active bin: stirring sources and sinks for e², i²; damping
    /// sources for h², v² and the common damping sink.
    se: Vec<f64>,
    de: Vec<f64>,
    si: Vec<f64>,
    /// High-velocity stirring sources, which scale as 1/e², 1/i².
    seh: Vec<f64>,
    sih: Vec<f64>,
    di: Vec<f64>,
    sh: Vec<f64>,
    sv: Vec<f64>,
    dd: Vec<f64>,
    top_bin: usize,
}

#[derive(Clone)]
struct State {
    n: Vec<f64>,
    mass: Vec<f64>,
    h2: Vec<f64>,
    v2: Vec<f64>,
    pend_n: Vec<f64>,
    pend_m: Vec<f64>,
    lost: f64,
    ledger: f64,
}

/// Implicit update of one velocity component x (h² or v²) over `dt`:
/// solves (1 + dt d) x = x_mix + dt s_c + dt s_h x_ref / x.
///
/// `s_c` is the part of the source that does not depend on x (low-velocity
/// stirring, dynamical-friction heating, damping gains), `d` the sink rate,
/// and `s_h` the high-velocity viscous stirring evaluated at `x_ref`, which
/// scales as 1/x (P_VS, Q_VS ∝ 1/(ẽ ĩ)); treating that dependence implicitly
/// keeps stirring-versus-damping equilibria stable for long steps.
///
/// The high-velocity integrals change sign (I_PVS < 0 for i/e < 0.36,
/// I_QVS < 0 for i/e > 0.72): stirring then moves energy between e and i. A
/// negative source is applied as a sink, limited to a factor of two per step
/// so that it cannot push the component through the sign change.
fn relax(x_mix: f64, x_ref: f64, s_c: f64, s_h: f64, d: f64, dt: f64) -> f64 {
    let (mut s_c, mut s_h, mut d, mut lo) = (s_c, s_h, d, 0.0);
    if s_h < 0.0 {
        d -= s_h / x_ref.max(1.0e-300);
        s_h = 0.0;
        lo = 0.5 * x_mix;
    }
    if s_c < 0.0 {
        d -= s_c / x_mix.max(1.0e-300);
        s_c = 0.0;
        lo = 0.5 * x_mix;
    }
    let a = 1.0 + dt * d;
    let b = x_mix + dt * s_c;
    let c = dt * s_h * x_ref;
    ((b + (b * b + 4.0 * a * c).sqrt()) / (2.0 * a))
        .max(lo)
        .max(1.0e-40)
}

/// A single-annulus coagulation calculation.
pub struct Sim {
    /// The set-up.
    pub cfg: Config,
    s: State,
    /// Time (s).
    pub t: f64,
    dt: f64,
    a: f64,
    da: f64,
    area: f64,
    omega: f64,
    vk: f64,
    m_min: f64,
    ln_delta: f64,
    tail: Vec<f64>,
    rng: u64,
    pool: rayon::ThreadPool,
    table: Option<Table>,
    /// Accepted steps so far.
    pub steps: u64,
    /// Rejected steps so far.
    pub rejects: u64,
    /// What limited the last step: (0 velocity, 1 mass, 2 growth; bin).
    pub limiter: (u8, usize),
    /// Size of the last accepted step (s).
    pub last_dt: f64,
    /// Recorded history, one sample per ~1% of elapsed time.
    pub history: Vec<Sample>,
    m_initial: f64,
}

impl Sim {
    /// Set up the initial mono-disperse swarm.
    pub fn new(cfg: Config) -> Self {
        let a = cfg.a_au * AU_CM;
        let da = cfg.width_frac * a;
        let omega = (g_cgs() * solar_mass_g() / a.powi(3)).sqrt();
        let m_min = 4.0 / 3.0 * std::f64::consts::PI * cfg.rho * cfg.r_min_cm.powi(3);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(cfg.threads.max(1))
            .build()
            .expect("thread pool");
        let mut sim = Self {
            s: State {
                n: Vec::new(),
                mass: Vec::new(),
                h2: Vec::new(),
                v2: Vec::new(),
                pend_n: Vec::new(),
                pend_m: Vec::new(),
                lost: 0.0,
                ledger: 0.0,
            },
            t: 0.0,
            dt: YEAR_S,
            a,
            da,
            area: 2.0 * std::f64::consts::PI * a * da,
            omega,
            vk: omega * a,
            m_min,
            ln_delta: cfg.delta.ln(),
            tail: debris_tail_weights(cfg.q, cfg.delta),
            rng: cfg.seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1,
            pool,
            table: None,
            steps: 0,
            rejects: 0,
            limiter: (0, 0),
            last_dt: 0.0,
            history: Vec::new(),
            m_initial: cfg.m0_earth * earth_mass_g(),
            cfg,
        };
        let m0 = 4.0 / 3.0 * std::f64::consts::PI * sim.cfg.rho * sim.cfg.r0_cm.powi(3);
        let k = sim.bin_of(m0).max(0) as usize;
        sim.ensure_len(k + 1);
        sim.s.mass[k] = sim.m_initial;
        sim.s.n[k] = sim.m_initial / m0;
        let (e0, i0) = (sim.cfg.e0, 0.5 * sim.cfg.e0);
        sim.s.h2[k] = e0 * e0 * sim.vk * sim.vk / 1.6;
        sim.s.v2[k] = i0 * i0 * sim.vk * sim.vk / 2.0;
        sim.record();
        sim
    }

    fn ensure_len(&mut self, len: usize) {
        if self.s.n.len() < len {
            for v in [
                &mut self.s.n,
                &mut self.s.mass,
                &mut self.s.h2,
                &mut self.s.v2,
                &mut self.s.pend_n,
                &mut self.s.pend_m,
            ] {
                v.resize(len, 0.0);
            }
        }
    }

    fn bin_of(&self, m: f64) -> i64 {
        ((m / self.m_min).ln() / self.ln_delta).round() as i64
    }

    fn center(&self, k: usize) -> f64 {
        self.m_min * (self.ln_delta * k as f64).exp()
    }

    fn rand(&mut self) -> f64 {
        // xorshift64*
        self.rng ^= self.rng >> 12;
        self.rng ^= self.rng << 25;
        self.rng ^= self.rng >> 27;
        (self.rng.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Time in years.
    pub fn t_yr(&self) -> f64 {
        self.t / YEAR_S
    }

    /// Mass currently in the grid (g), including fractional bodies waiting to
    /// become whole.
    pub fn grid_mass(&self) -> f64 {
        self.s.mass.iter().sum::<f64>() + self.s.pend_m.iter().sum::<f64>()
    }

    /// Mass removed from the grid below r_min (g).
    pub fn lost_mass(&self) -> f64 {
        self.s.lost
    }

    /// Bookkeeping residual (g): mass the limiter had to write off. Zero in a
    /// well-resolved run; reported so that conservation can be asserted.
    pub fn ledger(&self) -> f64 {
        self.s.ledger
    }

    /// Initial mass (g).
    pub fn initial_mass(&self) -> f64 {
        self.m_initial
    }

    fn top(&self) -> Option<usize> {
        (0..self.s.n.len()).rev().find(|&k| self.s.n[k] >= 1.0)
    }

    /// Mass of the largest body (g).
    pub fn m_max(&self) -> f64 {
        self.top().map_or(0.0, |k| self.s.mass[k] / self.s.n[k])
    }

    /// Radius of the largest body (cm).
    pub fn r_max_cm(&self) -> f64 {
        radius_of(self.m_max(), self.cfg.rho)
    }

    /// Number of bodies with radius at least `r_cm`.
    pub fn count_larger_than(&self, r_cm: f64) -> f64 {
        (0..self.s.n.len())
            .filter(|&k| {
                self.s.n[k] > 0.0 && radius_of(self.s.mass[k] / self.s.n[k], self.cfg.rho) >= r_cm
            })
            .map(|k| self.s.n[k])
            .sum()
    }

    /// (radius cm, number, mass g, eccentricity, inclination) of each batch.
    pub fn batches(&self) -> Vec<(f64, f64, f64, f64, f64)> {
        (0..self.s.n.len())
            .filter(|&k| self.s.n[k] > 0.0)
            .map(|k| {
                (
                    radius_of(self.s.mass[k] / self.s.n[k], self.cfg.rho),
                    self.s.n[k],
                    self.s.mass[k],
                    (1.6 * self.s.h2[k]).sqrt() / self.vk,
                    (2.0 * self.s.v2[k]).sqrt() / self.vk,
                )
            })
            .collect()
    }

    fn e_small_rel(&self) -> f64 {
        let e_hill = (self.m_max() / (3.0 * solar_mass_g())).cbrt();
        let (mut num, mut den) = (0.0, 0.0);
        for (r, _, m, e, _) in self.batches() {
            if r < 1.0e4 {
                num += m * e * e;
                den += m;
            }
        }
        if den > 0.0 && e_hill > 0.0 {
            (num / den).sqrt() / e_hill
        } else {
            0.0
        }
    }

    fn record(&mut self) {
        let s = Sample {
            t_yr: self.t_yr(),
            r_max_cm: self.r_max_cm(),
            mass_g: self.grid_mass(),
            e_small_rel: self.e_small_rel(),
        };
        self.history.push(s);
    }

    /// First recorded time (yr) at which r_max reached `r_cm`.
    pub fn time_to_reach(&self, r_cm: f64) -> Option<f64> {
        self.history
            .iter()
            .find(|s| s.r_max_cm >= r_cm)
            .map(|s| s.t_yr)
    }

    /// Largest r_max (cm) recorded up to time `t_yr`.
    pub fn r_max_at(&self, t_yr: f64) -> f64 {
        self.history
            .iter()
            .take_while(|s| s.t_yr <= t_yr)
            .map(|s| s.r_max_cm)
            .fold(0.0, f64::max)
    }

    // ----------------------------------------------------------------- rates

    fn build_table(&mut self) {
        let s = &self.s;
        let act: Vec<usize> = (0..s.n.len()).filter(|&k| s.n[k] > 0.0).collect();
        let na = act.len();
        let m: Vec<f64> = act.iter().map(|&k| s.mass[k] / s.n[k]).collect();
        let r: Vec<f64> = m.iter().map(|&x| radius_of(x, self.cfg.rho)).collect();
        let h2: Vec<f64> = act.iter().map(|&k| s.h2[k]).collect();
        let v2: Vec<f64> = act.iter().map(|&k| s.v2[k]).collect();
        let nn: Vec<f64> = act.iter().map(|&k| s.n[k]).collect();
        let m_sun = solar_mass_g();
        let grav = g_cgs();
        let vk2 = self.vk * self.vk;

        // Isolated bodies, eqs. 1–2: the largest bodies whose summed
        // gravitational ranges fit inside the annulus.
        let mut iso = vec![false; na];
        let mut sum = 0.0;
        for idx in (0..na).rev() {
            let e = (1.6 * h2[idx] / vk2).sqrt();
            let rg = self.a * (K_ISOLATION * (2.0 * m[idx] / (3.0 * m_sun)).cbrt() + 2.0 * e);
            sum += nn[idx] * rg;
            if sum <= self.da {
                iso[idx] = true;
            } else {
                break;
            }
        }

        let cfg = &self.cfg;
        let (a, da, omega, area) = (self.a, self.da, self.omega, self.area);
        let (m_min, ln_delta) = (self.m_min, self.ln_delta);
        let row = |j: usize| -> Vec<Pair> {
            (0..=j)
                .map(|i| {
                    let mc = m[i] + m[j];
                    let rs = r[i] + r[j];
                    let vv = v2[i] + v2[j];
                    let hh = h2[i] + h2[j];
                    let v_rel2 = hh + vv;
                    let v_rel = v_rel2.sqrt();
                    let ve2 = 2.0 * grav * mc / rs;
                    let hill = (mc / (3.0 * m_sun)).cbrt();
                    let scale_height = ((2.0 * vv).sqrt() / omega).max(rs);
                    let geom = PairGeometry {
                        v: v_rel,
                        v_vert: vv.sqrt(),
                        v_esc: ve2.sqrt(),
                        v_hill: omega * a * hill,
                        r_hill: a * hill,
                        r_tiss: a * (mc / m_sun).powf(0.4),
                        r_sum: rs,
                        scale_height,
                    };
                    let mut a_ij = cfg.alpha_coll * v_rel * focusing(&geom) * rs * rs
                        / (4.0 * scale_height * a * da);
                    if i == j {
                        a_ij *= 0.5;
                    }
                    if iso[i] && iso[j] {
                        a_ij = 0.0;
                    }
                    let (mut fesc, mut p, mut b) = (0.0, -1_i32, -1_i32);
                    let mut stay = false;
                    if cfg.collisions {
                        fesc = ejected_fraction(m[i], m[j], v_rel2, ve2, cfg.b);
                        if fesc < 1.0 {
                            let k = (((1.0 - fesc) * mc / m_min).ln() / ln_delta).round();
                            p = if k >= 0.0 { k as i32 } else { -1 };
                            stay = i != j && ((1.0 - fesc) * mc / m[j]).ln().abs() < 0.5 * ln_delta;
                        }
                        if fesc > 0.0 {
                            let ml = LARGEST_FRAGMENT_FRAC * fesc * mc;
                            let k = ((ml / m_min).ln() / ln_delta).round();
                            b = if k >= 0.0 { k as i32 } else { -1 };
                        }
                    }
                    // Stirring, Ohtsuki et al. (2002).
                    let e2 = 1.6 * hh / vk2;
                    let i2 = 2.0 * vv / vk2;
                    let h2r = hill * hill;
                    let st = stirring_rates(e2 / h2r, i2 / h2r);
                    let g = a * a * omega * h2r * h2r / (mc * mc * area);
                    Pair {
                        a: a_ij,
                        fesc,
                        p,
                        b,
                        stay,
                        sv_p: g * (st.p_vs - st.p_vs_high),
                        sv_q: g * (st.q_vs - st.q_vs_high),
                        sv_ph: g * st.p_vs_high,
                        sv_qh: g * st.q_vs_high,
                        sd_p: g * st.p_df / e2.max(1.0e-300),
                        sd_q: g * st.q_df / i2.max(1.0e-300),
                    }
                })
                .collect()
        };
        let rows: Vec<Vec<Pair>> = if na < 48 {
            (0..na).map(row).collect()
        } else {
            self.pool
                .install(|| (0..na).into_par_iter().map(row).collect())
        };

        // Velocity-evolution coefficients per batch.
        let mut t = Table {
            se: vec![0.0; na],
            de: vec![0.0; na],
            si: vec![0.0; na],
            seh: vec![0.0; na],
            sih: vec![0.0; na],
            di: vec![0.0; na],
            sh: vec![0.0; na],
            sv: vec![0.0; na],
            dd: vec![0.0; na],
            top_bin: 0,
            act,
            rows,
            m,
        };
        for j in 0..na {
            let (ej2, ij2) = (1.6 * h2[j] / vk2, 2.0 * v2[j] / vk2);
            for i in 0..=j {
                let pr = t.rows[j][i];
                let (ei2, ii2) = (1.6 * h2[i] / vk2, 2.0 * v2[i] / vk2);
                let (mi, mj) = (t.m[i], t.m[j]);
                // Batch j stirred by distinct partners in batch i. A body
                // cannot stir or collisionally damp itself in the same bin.
                let partners = if i == j {
                    (nn[i] - 1.0).max(0.0)
                } else {
                    nn[i]
                };
                let c = partners * mi;
                t.se[j] += c * mi * (pr.sv_p + ei2 * pr.sd_p);
                t.de[j] += c * mj * pr.sd_p;
                t.si[j] += c * mi * (pr.sv_q + ii2 * pr.sd_q);
                t.di[j] += c * mj * pr.sd_q;
                t.seh[j] += c * mi * pr.sv_ph;
                t.sih[j] += c * mi * pr.sv_qh;
                if i != j {
                    let c = nn[j] * mj;
                    t.se[i] += c * mj * (pr.sv_p + ej2 * pr.sd_p);
                    t.de[i] += c * mi * pr.sd_p;
                    t.si[i] += c * mj * (pr.sv_q + ij2 * pr.sd_q);
                    t.di[i] += c * mi * pr.sd_q;
                    t.seh[i] += c * mj * pr.sv_ph;
                    t.sih[i] += c * mj * pr.sv_qh;
                }
                // Collisional damping of the larger batch j by batch i ≤ j,
                // eqs. A3–A4: C_in [m_i h_i² − m_j h_j² − (m_i+m_j) h_j²].
                let c = pr.a * partners * mi / ((mi + mj) * (mi + mj));
                t.sh[j] += c * mi * h2[i];
                t.sv[j] += c * mi * v2[i];
                t.dd[j] += c * (2.0 * mj + mi);
            }
        }
        let mut top = t.act.last().copied().unwrap_or(0);
        for row in &t.rows {
            for pr in row {
                top = top.max(pr.p.max(0) as usize).max(pr.b.max(0) as usize);
            }
        }
        t.top_bin = top;
        self.table = Some(t);
    }

    // ------------------------------------------------------------------ step

    /// Advance by `dt`; returns the largest change relative to its tolerance.
    fn advance(&mut self, dt: f64, t: &Table) -> f64 {
        let na = t.act.len();
        let m_tot = self.grid_mass();
        let floor = 1.0e-3 * m_tot;
        let tol = self.cfg.tol;
        let mut ratio: f64 = 0.0;

        let (h_start, v_start) = (self.s.h2.clone(), self.s.v2.clone());
        if !self.cfg.collisions {
            return self.stir(dt, t, &h_start, &v_start, floor, 0.0);
        }

        let len = self.s.n.len().max(t.top_bin + 1);
        self.ensure_len(len);
        let centers: Vec<f64> = (0..len).map(|k| self.center(k)).collect();

        // Implicit batch numbers Ñ: Ñ_k = (N_k + dt G_k(Ñ)) / (1 + dt Λ_k(Ñ)).
        let pair_count = |ni: f64, nj: f64, same: bool| -> f64 {
            if same {
                if ni < SMALL_N {
                    (ni * (ni - 1.0)).max(0.0)
                } else {
                    ni * ni
                }
            } else {
                ni * nj
            }
        };
        // The mean mass m̃_k = M̃_k/Ñ_k of the bodies each batch gives up is
        // solved with the numbers, M̃_k = (M_k + dt GM_k(m̃)) / (1 + dt (Λ_k +
        // E_k)), E_k the erosion rate, so that the mass a batch hands on can
        // never exceed what it holds and receives during the step.
        let mut nt = self.s.n.clone();
        let mut mt: Vec<f64> = (0..len)
            .map(|k| {
                if self.s.n[k] > 0.0 {
                    self.s.mass[k] / self.s.n[k]
                } else {
                    centers[k]
                }
            })
            .collect();
        let mut loss = vec![0.0; len];
        let mut eros = vec![0.0; len];
        let mut gain = vec![0.0; len];
        let mut gm = vec![0.0; len];
        let mut dtail = vec![0.0; len];
        let mut converged = false;
        for _ in 0..400 {
            loss.iter_mut().for_each(|x| *x = 0.0);
            eros.iter_mut().for_each(|x| *x = 0.0);
            gain.iter_mut().for_each(|x| *x = 0.0);
            gm.iter_mut().for_each(|x| *x = 0.0);
            dtail.iter_mut().for_each(|x| *x = 0.0);
            for j in 0..na {
                let kj = t.act[j];
                for i in 0..=j {
                    let pr = &t.rows[j][i];
                    if pr.a == 0.0 {
                        continue;
                    }
                    let ki = t.act[i];
                    let rate = pr.a * pair_count(nt[ki], nt[kj], i == j);
                    if rate <= 0.0 {
                        continue;
                    }
                    let mc = mt[ki] + mt[kj];
                    loss[ki] += rate;
                    if pr.stay {
                        gm[kj] += rate * (1.0 - pr.fesc) * mt[ki];
                        eros[kj] += rate * pr.fesc;
                    } else {
                        loss[kj] += rate;
                        if pr.p >= 0 {
                            gain[pr.p as usize] += rate;
                            gm[pr.p as usize] += rate * (1.0 - pr.fesc) * mc;
                        }
                    }
                    if pr.b >= 0 {
                        let d = rate * pr.fesc * mc;
                        gain[pr.b as usize] += rate;
                        gm[pr.b as usize] += LARGEST_FRAGMENT_FRAC * d;
                        dtail[pr.b as usize] += (1.0 - LARGEST_FRAGMENT_FRAC) * d;
                    }
                }
            }
            for b in 0..len {
                if dtail[b] > 0.0 {
                    for (s, w) in self.tail.iter().enumerate() {
                        if s > b {
                            break;
                        }
                        gain[b - s] += dtail[b] * w / centers[b - s];
                        gm[b - s] += dtail[b] * w;
                    }
                }
            }
            let mut change: f64 = 0.0;
            for &k in &t.act {
                let lam = dt * loss[k] / nt[k].max(1.0e-300);
                let ero = dt * eros[k] / nt[k].max(1.0e-300);
                let supply = self.s.n[k] + dt * gain[k];
                let new = supply / (1.0 + lam);
                let new_m =
                    (self.s.mass[k] + dt * gm[k]) / supply * (1.0 + lam) / (1.0 + lam + ero);
                let c = if new.is_finite() && new_m.is_finite() {
                    let cn = (new - nt[k]).abs() / new.max(nt[k]).max(1.0e-300);
                    let cm = (new_m - mt[k]).abs() / new_m.max(mt[k]);
                    cn.max(cm)
                } else {
                    f64::INFINITY
                };
                change = change.max(c);
                nt[k] = new;
                mt[k] = new_m;
            }
            converged = change < 1.0e-4;
            if change < 1.0e-6 || !change.is_finite() {
                break;
            }
        }
        if !converged {
            // The fixed-point iteration did not settle: ask for a shorter step.
            self.limiter = (3, 0);
            return 10.0;
        }
        // Mean mass of the bodies leaving each batch during the step.
        let m_rem = mt;

        // Event pass: integer numbers of collisions where numbers are small.
        let mut dn = vec![0.0; len];
        let mut rm = vec![0.0; len];
        let mut gmass = vec![0.0; len];
        let mut geh = vec![0.0; len];
        let mut gev = vec![0.0; len];
        let mut tail_m = vec![0.0; len];
        let mut tail_eh = vec![0.0; len];
        let mut tail_ev = vec![0.0; len];
        let mut stay_gain = vec![0.0; len];
        let mut avail_n = self.s.n.clone();
        let mut avail_m: Vec<f64> = (0..len).map(|k| self.s.mass[k] + dt * gm[k]).collect();
        let mut lost = 0.0;
        for j in 0..na {
            let kj = t.act[j];
            for i in 0..=j {
                let pr = t.rows[j][i];
                if pr.a == 0.0 {
                    continue;
                }
                let ki = t.act[i];
                let mut ev = pr.a * pair_count(nt[ki], nt[kj], i == j) * dt;
                if ev <= 0.0 {
                    continue;
                }
                if ev < SMALL_N {
                    let fl = ev.floor();
                    ev = fl + f64::from(self.rand() < ev - fl);
                }
                let stay = pr.stay;
                if self.s.n[ki] < SMALL_N {
                    let per = if i == j { 2.0 } else { 1.0 };
                    ev = ev.min((avail_n[ki] / per).floor());
                }
                if !stay && i != j && self.s.n[kj] < SMALL_N {
                    ev = ev.min(avail_n[kj].floor());
                }
                if stay && pr.fesc > 0.0 {
                    // Erosion cannot remove more than what is left.
                    let cap = avail_m[kj].max(0.0) / (pr.fesc * m_rem[kj]);
                    if ev > cap {
                        ev = if ev < SMALL_N { cap.floor() } else { cap };
                    }
                }
                if ev <= 0.0 {
                    continue;
                }
                let (mu_i, mu_j) = (ev * m_rem[ki], ev * m_rem[kj]);
                let (hi, vi) = (self.s.h2[ki], self.s.v2[ki]);
                let (hj, vj) = (self.s.h2[kj], self.s.v2[kj]);
                let fe = pr.fesc;
                dn[ki] -= ev;
                rm[ki] += mu_i;
                avail_n[ki] -= ev;
                avail_m[ki] -= mu_i;
                if stay {
                    let erosion = fe * mu_j;
                    rm[kj] += erosion;
                    avail_m[kj] -= erosion;
                    gmass[kj] += (1.0 - fe) * mu_i;
                    geh[kj] += (1.0 - fe) * mu_i * hi;
                    gev[kj] += (1.0 - fe) * mu_i * vi;
                    stay_gain[kj] += (1.0 - fe) * mu_i - erosion;
                } else {
                    dn[kj] -= ev;
                    rm[kj] += mu_j;
                    avail_n[kj] -= ev;
                    avail_m[kj] -= mu_j;
                    let rem = (1.0 - fe) * (mu_i + mu_j);
                    if pr.p >= 0 {
                        let p = pr.p as usize;
                        dn[p] += ev;
                        gmass[p] += rem;
                        geh[p] += (1.0 - fe) * (mu_i * hi + mu_j * hj);
                        gev[p] += (1.0 - fe) * (mu_i * vi + mu_j * vj);
                    } else {
                        lost += rem;
                    }
                }
                let d = fe * (mu_i + mu_j);
                if d > 0.0 {
                    if pr.b >= 0 {
                        let b = pr.b as usize;
                        let (deh, dev) =
                            (fe * (mu_i * hi + mu_j * hj), fe * (mu_i * vi + mu_j * vj));
                        dn[b] += ev;
                        gmass[b] += LARGEST_FRAGMENT_FRAC * d;
                        geh[b] += LARGEST_FRAGMENT_FRAC * deh;
                        gev[b] += LARGEST_FRAGMENT_FRAC * dev;
                        tail_m[b] += (1.0 - LARGEST_FRAGMENT_FRAC) * d;
                        tail_eh[b] += (1.0 - LARGEST_FRAGMENT_FRAC) * deh;
                        tail_ev[b] += (1.0 - LARGEST_FRAGMENT_FRAC) * dev;
                    } else {
                        lost += d;
                    }
                }
            }
        }
        for b in 0..len {
            if tail_m[b] > 0.0 {
                let mut placed = 0.0;
                for (s, w) in self.tail.iter().enumerate() {
                    if s > b {
                        break;
                    }
                    let k = b - s;
                    dn[k] += tail_m[b] * w / centers[k];
                    gmass[k] += tail_m[b] * w;
                    geh[k] += tail_eh[b] * w;
                    gev[k] += tail_ev[b] * w;
                    placed += w;
                }
                lost += tail_m[b] * (1.0 - placed).max(0.0);
            }
        }
        self.s.lost += lost;

        // Apply, and measure the step against its tolerances.
        for k in 0..len {
            if dn[k] == 0.0 && rm[k] == 0.0 && gmass[k] == 0.0 {
                continue;
            }
            let old_m = self.s.mass[k];
            let surv = (old_m - rm[k]).max(0.0);
            let mut new_m = old_m - rm[k] + gmass[k];
            let mut new_n = self.s.n[k] + dn[k];
            if new_m <= 0.0 || new_n <= 0.0 {
                if new_m > 1.0e-12 * centers[k] {
                    new_n = new_m / centers[k];
                } else {
                    self.s.ledger += new_m;
                    new_m = 0.0;
                    new_n = 0.0;
                }
            }
            let denom = surv + gmass[k];
            if denom > 0.0 {
                self.s.h2[k] = ((surv * self.s.h2[k] + geh[k]) / denom).max(1.0e-40);
                self.s.v2[k] = ((surv * self.s.v2[k] + gev[k]) / denom).max(1.0e-40);
            }
            // Sparse batches change by whole bodies, which no step size can
            // make smooth; they are held to the growth criterion instead.
            let sparse = self.s.n[k] < SMALL_N && new_n < SMALL_N;
            let change = (new_m - old_m).abs() / (new_m.max(old_m) + floor);
            if !sparse && change / (0.05 * tol) > ratio {
                ratio = change / (0.05 * tol);
                self.limiter = (1, k);
            }
            if self.s.n[k] > 0.0 && self.s.n[k] < SMALL_N && old_m > 0.0 {
                let r = stay_gain[k].abs() / old_m / (0.2 * tol);
                if r > ratio {
                    ratio = r;
                    self.limiter = (2, k);
                }
            }
            self.s.mass[k] = new_m;
            self.s.n[k] = new_n;
        }
        let ratio = self.stir(dt, t, &h_start, &v_start, floor, ratio);
        self.rebin();
        self.make_whole();
        ratio
    }

    /// Stirring and damping: per-batch implicit update of h², v², applied to
    /// the velocities left by this step's collisions. Returns the larger of
    /// `base` and the largest change since the start of the step relative to
    /// its tolerance.
    fn stir(
        &mut self,
        dt: f64,
        t: &Table,
        h_start: &[f64],
        v_start: &[f64],
        floor: f64,
        base: f64,
    ) -> f64 {
        let vk2 = self.vk * self.vk;
        let mut ratio = base;
        for idx in 0..t.act.len() {
            let k = t.act[idx];
            let h_new = relax(
                self.s.h2[k],
                h_start[k],
                t.se[idx] * vk2 / 1.6 + t.sh[idx],
                t.seh[idx] * vk2 / 1.6,
                t.de[idx] + t.dd[idx],
                dt,
            );
            let v_new = relax(
                self.s.v2[k],
                v_start[k],
                t.si[idx] * vk2 / 2.0 + t.sv[idx],
                t.sih[idx] * vk2 / 2.0,
                t.di[idx] + t.dd[idx],
                dt,
            );
            if self.s.mass[k] > floor && self.s.n[k] >= SMALL_N {
                let ch = (h_new - h_start[k]).abs() / h_new.max(h_start[k]);
                let cv = (v_new - v_start[k]).abs() / v_new.max(v_start[k]);
                let r = ch.max(cv) / (0.3 * self.cfg.tol);
                if r > ratio {
                    ratio = r;
                    self.limiter = (0, k);
                }
            }
            self.s.h2[k] = h_new;
            self.s.v2[k] = v_new;
        }
        ratio
    }

    /// Move any batch whose mean mass left its bin to the bin it belongs to.
    fn rebin(&mut self) {
        let half = 0.5 * self.ln_delta;
        let mut moves = Vec::new();
        for k in 0..self.s.n.len() {
            if self.s.n[k] > 0.0 {
                let (n, m) = (self.s.n[k], self.s.mass[k]);
                let mean = m / n;
                let center = self.center(k);
                let off = (mean / center).ln();
                if off.abs() <= half * 1.000_001 {
                    continue;
                }
                // A populous batch that has drifted over an edge sheds just
                // enough bodies, at the neighbouring bin's central mass, to
                // bring its mean back to the edge. This keeps the mass
                // distribution smooth; a sparse batch moves whole instead, so
                // that the largest bodies are followed without diffusion.
                let (edge, next, kn) = if off > 0.0 {
                    (center * half.exp(), center * self.cfg.delta, k + 1)
                } else {
                    (
                        center / half.exp(),
                        center / self.cfg.delta,
                        k.wrapping_sub(1),
                    )
                };
                let shed = (m - n * edge) / (next - edge);
                if n >= SMALL_N && k > 0 && shed < n {
                    self.ensure_len(kn + 1);
                    let dm = shed * next;
                    let (h, v) = (self.s.h2[k], self.s.v2[k]);
                    self.s.n[k] -= shed;
                    self.s.mass[k] -= dm;
                    let tot = self.s.mass[kn] + dm;
                    self.s.h2[kn] = (self.s.mass[kn] * self.s.h2[kn] + dm * h) / tot;
                    self.s.v2[kn] = (self.s.mass[kn] * self.s.v2[kn] + dm * v) / tot;
                    self.s.mass[kn] = tot;
                    self.s.n[kn] += shed;
                } else {
                    moves.push((k, self.bin_of(mean)));
                }
            }
        }
        for (k, target) in moves {
            let (n, m, h, v) = (self.s.n[k], self.s.mass[k], self.s.h2[k], self.s.v2[k]);
            self.s.n[k] = 0.0;
            self.s.mass[k] = 0.0;
            if target < 0 {
                self.s.lost += m;
                continue;
            }
            let p = target as usize;
            self.ensure_len(p + 1);
            let tot = self.s.mass[p] + m;
            self.s.h2[p] = (self.s.mass[p] * self.s.h2[p] + m * h) / tot;
            self.s.v2[p] = (self.s.mass[p] * self.s.v2[p] + m * v) / tot;
            self.s.mass[p] = tot;
            self.s.n[p] += n;
        }
    }

    /// Keep whole numbers of bodies in sparsely populated batches: fractional
    /// bodies (from the debris tail) wait, without interacting, until their
    /// bin has collected a whole one.
    fn make_whole(&mut self) {
        for k in 0..self.s.n.len() {
            let n = self.s.n[k];
            if n > 0.0 && n < SMALL_N {
                let frac = n - n.floor();
                if frac > 0.0 {
                    let dm = self.s.mass[k] * frac / n;
                    self.s.pend_n[k] += frac;
                    self.s.pend_m[k] += dm;
                    self.s.n[k] = n - frac;
                    self.s.mass[k] -= dm;
                }
            }
            if self.s.pend_n[k] >= 1.0 {
                let whole = self.s.pend_n[k].floor();
                let dm = self.s.pend_m[k] * whole / self.s.pend_n[k];
                if self.s.n[k] == 0.0 {
                    // Released into an empty batch: take the velocities of
                    // the nearest occupied batch below.
                    if let Some(src) = (0..k).rev().find(|&j| self.s.n[j] > 0.0) {
                        self.s.h2[k] = self.s.h2[src];
                        self.s.v2[k] = self.s.v2[src];
                    }
                }
                self.s.n[k] += whole;
                self.s.mass[k] += dm;
                self.s.pend_n[k] -= whole;
                self.s.pend_m[k] -= dm;
            }
            if self.s.n[k] == 0.0 && self.s.mass[k] != 0.0 {
                self.s.pend_m[k] += self.s.mass[k];
                self.s.mass[k] = 0.0;
            }
        }
    }

    /// Take one accepted step, no longer than `dt_max` seconds.
    pub fn step(&mut self, dt_max: f64) {
        if self.table.is_none() {
            self.build_table();
        }
        let table = self.table.take().expect("table");
        loop {
            let dt = self.dt.min(dt_max);
            let snap = self.s.clone();
            let ratio = self.advance(dt, &table).max(1.0e-3);
            if ratio > 1.5 && dt > 1.0 {
                self.s = snap;
                self.dt = dt * (0.8 / ratio).max(0.2);
                self.rejects += 1;
                continue;
            }
            self.t += dt;
            self.last_dt = dt;
            self.dt = dt * (0.8 / ratio).clamp(0.3, 1.5);
            break;
        }
        self.steps += 1;
        let last = self.history.last().map_or(0.0, |s| s.t_yr);
        if self.t_yr() >= last * 1.01 + 1.0e-3 {
            self.record();
        }
    }

    /// Run to `t_end_yr`.
    pub fn run_until(&mut self, t_end_yr: f64) {
        let t_end = t_end_yr * YEAR_S;
        while self.t < t_end * (1.0 - 1.0e-12) {
            self.step(t_end - self.t);
        }
        self.record();
    }
}
