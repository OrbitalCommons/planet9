//! Resonance test on the sequence of perihelion longitudes relative to Neptune.
//!
//! In an N:k resonance the longitude `psi` ahead of Neptune at perihelion takes
//! k values in turn, each librating, so `k psi` avoids part of the circle and
//! Neptune makes exactly N/k revolutions per orbit on average.

/// Largest k of the N:k resonances looked for.
pub const K_MAX: usize = 3;
const BINS: usize = 36;
/// Bins of `k psi` that must stay empty: 30 deg.
const MIN_GAP: usize = 3;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Resonance {
    /// Neptune revolutions per `k` orbits.
    pub n: u32,
    pub k: u32,
}

#[derive(Debug, Clone, Default)]
pub struct PhaseHistory {
    seen: [u64; K_MAX],
    last_psi: Option<f64>,
    /// Longitude Neptune has gained on successive perihelia (deg).
    gained: f64,
    orbits: usize,
}

fn longest_gap(seen: u64) -> usize {
    let (mut best, mut run) = (0, 0);
    for i in 0..2 * BINS {
        run = if seen >> (i % BINS) & 1 == 1 {
            0
        } else {
            run + 1
        };
        best = best.max(run);
    }
    best
}

impl PhaseHistory {
    /// Record a perihelion passage at `psi_deg`, `neptune_revs` Neptune periods
    /// after the previous one (used only to count whole revolutions).
    pub fn record(&mut self, psi_deg: f64, neptune_revs: f64) {
        for (i, seen) in self.seen.iter_mut().enumerate() {
            let folded = ((i + 1) as f64 * psi_deg).rem_euclid(360.0);
            *seen |= 1 << ((folded / 360.0 * BINS as f64) as usize).min(BINS - 1);
        }
        if let Some(last) = self.last_psi {
            let fraction = (last - psi_deg) / 360.0;
            self.gained += 360.0 * (fraction + (neptune_revs - fraction).round());
            self.orbits += 1;
        }
        self.last_psi = Some(psi_deg);
    }

    /// Orbits completed since the first recorded perihelion.
    pub fn orbits(&self) -> usize {
        self.orbits
    }

    /// Whether some `k psi` has avoided part of the circle so far.
    pub fn may_librate(&self) -> bool {
        self.seen.iter().any(|&s| longest_gap(s) >= MIN_GAP)
    }

    /// The N:k resonance held for `cycles` cycles (k orbits each), if any.
    pub fn resonance(&self, cycles: usize) -> Option<Resonance> {
        let ratio = self.gained / 360.0 / self.orbits as f64;
        (1..=K_MAX).find_map(|k| {
            let n = k as f64 * ratio;
            // Libration moves the total by under one turn.
            let locked = (n - n.round()).abs() * (self.orbits as f64) < k as f64;
            (locked && self.orbits >= cycles * k && longest_gap(self.seen[k - 1]) >= MIN_GAP)
                .then_some(Resonance {
                    n: n.round() as u32,
                    k: k as u32,
                })
        })
    }
}
