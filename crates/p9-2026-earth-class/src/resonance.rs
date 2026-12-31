//! Mean-motion-resonance check with Neptune, standing in for the paper's
//! RESTICK classification (Section 2.3, class 1: "bodies that exhibited
//! libration for longer than 2 Gyr and up to 4.5 Gyr", resonances of order
//! up to 100 searched near each object's semimajor axis).
//!
//! For every p:q commensurability near a particle's period ratio with
//! Neptune, the resonant angle φ = p λ − q λ_N − (p − q) ϖ is sampled over a
//! window and binned in 36 bins of 10°. φ librates in the window when at
//! least one bin stays empty (a circulating angle fills all of them; the
//! slowest circulation for a candidate within the ratio tolerance is far
//! shorter than the window). The N-body driver opens three 10 Myr windows
//! ending at 2.5, 3.5 and 4.5 Gyr and calls a particle resonant when the
//! same p:q librates in all three, our proxy for "longer than 2 Gyr and up
//! to 4.5 Gyr". Only eccentricity-type angles are tested.

use p9_core::constants::TWO_PI;

/// Bins of the resonant angle.
pub const N_BINS: u32 = 36;

/// Relative tolerance on the period ratio for a candidate p:q (covers the
/// ~1% oscillation of a during libration).
pub const PERIOD_RATIO_TOL: f64 = 0.03;

/// Largest q (Neptune's integer) searched.
pub const MAX_Q: u32 = 12;

/// Largest order p − q searched (RESTICK goes to 100).
pub const MAX_ORDER: u32 = 100;

fn gcd(a: u32, b: u32) -> u32 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

/// Commensurabilities p:q (p > q, coprime, order ≤ [`MAX_ORDER`],
/// q ≤ [`MAX_Q`]) within [`PERIOD_RATIO_TOL`] of `period_ratio` = P/P_N.
pub fn candidates(period_ratio: f64) -> Vec<(u32, u32)> {
    let mut out = Vec::new();
    for q in 1..=MAX_Q {
        let lo = (period_ratio * q as f64 * (1.0 - PERIOD_RATIO_TOL)).ceil() as u32;
        let hi = (period_ratio * q as f64 * (1.0 + PERIOD_RATIO_TOL)).floor() as u32;
        for p in lo.max(q + 1)..=hi {
            if p - q <= MAX_ORDER && gcd(p, q) == 1 {
                out.push((p, q));
            }
        }
    }
    out
}

/// One libration window of one particle: candidate resonances and the bins
/// their angles have visited.
#[derive(Debug, Clone)]
pub struct Window {
    candidates: Vec<(u32, u32)>,
    visited: Vec<u64>,
}

impl Window {
    pub fn new(period_ratio: f64) -> Self {
        let candidates = candidates(period_ratio);
        let visited = vec![0; candidates.len()];
        Self {
            candidates,
            visited,
        }
    }

    /// Record one sample: the particle's mean longitude λ and longitude of
    /// perihelion ϖ, and Neptune's mean longitude λ_N (radians).
    pub fn add(&mut self, lambda: f64, varpi: f64, lambda_n: f64) {
        for (&(p, q), bits) in self.candidates.iter().zip(self.visited.iter_mut()) {
            let phi = (p as f64 * lambda - q as f64 * lambda_n - (p - q) as f64 * varpi)
                .rem_euclid(TWO_PI);
            let bin = ((phi / TWO_PI * N_BINS as f64) as u32).min(N_BINS - 1);
            *bits |= 1 << bin;
        }
    }

    /// Candidates whose angle left at least one bin empty.
    pub fn librating(&self) -> Vec<(u32, u32)> {
        let full = (1u64 << N_BINS) - 1;
        self.candidates
            .iter()
            .zip(&self.visited)
            .filter(|(_, &bits)| bits != full)
            .map(|(&c, _)| c)
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn candidates_near_five_to_two() {
        // a = 55.4 au: P/P_N = (55.4/30.1)^1.5 ≈ 2.497.
        let c = candidates((55.4f64 / 30.1).powf(1.5));
        assert!(c.contains(&(5, 2)));
        assert!(!c.contains(&(3, 1)));
        assert!(!c.contains(&(10, 4)));
    }

    #[test]
    fn librating_and_circulating_angles() {
        let mut w = Window::new(2.5);
        let k = w.candidates.iter().position(|&c| c == (5, 2)).unwrap();
        // λ_N advances 2.5 times faster than λ; φ_52 = 5λ − 2λ_N − 3ϖ
        // oscillates by ±60° about 180° when λ is offset accordingly.
        for s in 0..20_000 {
            let t = s as f64 * 0.37;
            let lambda_n = 2.5 * t;
            let varpi = 0.3;
            let phi = std::f64::consts::PI + 1.0 * (0.001 * t).sin();
            let lambda = (phi + 2.0 * lambda_n + 3.0 * varpi) / 5.0;
            w.add(lambda, varpi, lambda_n);
        }
        let lib = w.librating();
        assert!(lib.contains(&(5, 2)), "{lib:?}");
        // The other candidates' angles circulate and fill every bin.
        assert_eq!(lib.len(), 1, "{lib:?} of {:?}", w.candidates);
        // 180° ± 57° covers bins 12-23.
        assert_eq!(w.visited[k].count_ones(), 12);
    }
}
