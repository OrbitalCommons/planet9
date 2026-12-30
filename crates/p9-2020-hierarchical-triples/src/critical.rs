//! Critical perturber mass above which the double average stops tracking
//! N-body `e_max` (paper §3, Eqns 8, 11, 13–16).
//!
//! The single-averaged (SA) correction of Luo et al. (2016) / Grishin et al.
//! (2018) shifts `e_max` by `δe_corr` (Eqn 14). The critical mass is the `m₂`
//! at which the fractional change `f_e = δe_corr / (1 − e_max^DA)` (Eqn 13)
//! reaches `C = 0.01`. Eqn 16 is its first-order-in-`ε_SA` closed form.
//! All masses are in units of the central mass `m`.

/// Threshold on the fractional `1 − e_max` change that defines the critical
/// mass (Eqn 8 and the text after Eqn 13).
pub const C_CRIT: f64 = 0.01;

/// SA strength `ε_SA` (Eqn 11) for `α = a₁/a₂`, outer eccentricity `e2` and
/// mass ratio `mu = m₂/m`.
pub fn eps_sa(alpha: f64, e2: f64, mu: f64) -> f64 {
    (alpha / (1.0 - e2 * e2)).powf(1.5) * (mu * mu / (1.0 + mu)).sqrt()
}

/// SA-corrected quadrupole `ē_max` (Eqn 15, Grishin et al. 2018 Eqn 38).
pub fn emax_sa(i0: f64, eps: f64) -> f64 {
    let c = i0.cos();
    let ratio = (1.0 + 9.0 / 8.0 * eps * c) / (1.0 - 9.0 / 8.0 * eps * c);
    (1.0 - 5.0 / 3.0 * c * c * ratio).sqrt()
}

/// SA correction to `e_max` (Eqn 14, Grishin et al. 2018 Eqn 33).
pub fn delta_e_corr(ebar: f64, eps: f64) -> f64 {
    135.0 / 128.0
        * ebar
        * eps
        * (16.0 / 9.0 * (3.0_f64 / 5.0).sqrt() * (1.0 - ebar * ebar).sqrt() + eps
            - 2.0 * eps * ebar * ebar)
}

/// Fractional change `f_e` (Eqn 13) for a circular perturber, given the
/// double-averaged `e_max` used in the denominator.
pub fn fractional_change(alpha: f64, i0: f64, mu: f64, e_da: f64) -> f64 {
    let eps = eps_sa(alpha, 0.0, mu);
    delta_e_corr(emax_sa(i0, eps), eps) / (1.0 - e_da)
}

/// Critical mass ratio `m₂,crit/m`, Eqn 16 (first order in `ε_SA`, `m₂ ≪ m`).
pub fn critical_mass_eqn16(alpha: f64, i0: f64, c: f64) -> f64 {
    let cos2 = i0.cos().powi(2);
    4.0 * c * (6.0 - (6.0 - 30.0 * (2.0 * i0).cos()).sqrt())
        / (15.0 * alpha.powf(1.5) * (cos2 * (9.0 - 15.0 * cos2)).sqrt())
}

/// Critical mass ratio from the full Eqns 13–15 (no linearisation): bisection
/// in `log μ` for `f_e(μ) = c`, with `e_da` in the Eqn 13 denominator.
pub fn critical_mass_numeric(alpha: f64, i0: f64, c: f64, e_da: f64) -> f64 {
    let (mut lo, mut hi) = (-8.0_f64, 0.0_f64);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if fractional_change(alpha, i0, 10f64.powf(mid), e_da) < c {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    10f64.powf(0.5 * (lo + hi))
}
