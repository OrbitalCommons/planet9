//! The survey figure of merit σ_tot of Section 3, Eq. (2).
//!
//! σ_tot⁻² is the sum of σ_x⁻² over every occultation that counts. For a
//! population at one distance a_T this is a double integral over occulter
//! size and star magnitude:
//!
//! σ_tot⁻² = ∫ dH (dN/dH) ∫ dm (d⟨N_e⟩/dm) P(m) / σ_x²(d_T, m)
//!
//! * d⟨N_e⟩/dm is the derivative of Eq. (4) with the effective array
//!   length N × min(d_T, D);
//! * σ_x² = σ_γ² + σ_G² + σ_SN² ([`crate::noise`]), for a dark sky plus the
//!   occulter's own reflected light;
//! * an event counts only if σ_γ < d_T / 4 (Section 3.2) and only if at
//!   least three better events exist for the same body (Section 3.3).
//!   σ_x rises with m, so "better" means "brighter star", and with Poisson
//!   counts of mean Λ = ⟨N_e⟩(<m) the weight is
//!   P(m) = 1 − e^(−Λ) (1 + Λ + Λ²/2).

use crate::array::{expected_events, fresnel_scale_m};
use crate::noise::{
    apparent_magnitude, diameter_km, sigma_gaia_along_m, sigma_photon_m, sky_rate_hz, star_rate_hz,
    ALBEDO_DEFAULT, DETECTION_RATIO, SHAPE_NOISE_ONE_CHORD,
};
use crate::population::Population;
use crate::reference::{DUTY_CYCLE, GAIA_SLOPE, SURVEY_YEARS, V_PERP_M_S};

/// One survey of Section 3.
#[derive(Debug, Clone, Copy)]
pub struct Scenario {
    pub population: Population,
    /// Number of telescopes N.
    pub telescopes: f64,
    /// Telescope diameter d (m).
    pub telescope_m: f64,
    /// Spacing D (km).
    pub spacing_km: f64,
    /// Survey duration T (yr).
    pub years: f64,
    /// Sky brightness in units of the dark zenith sky.
    pub sky_factor: f64,
    /// Events before a body starts to count (3 in Section 3.3).
    pub events_for_orbit: u32,
}

impl Scenario {
    /// Fig. 3: main belt, 200 telescopes of 0.4 m. The caption says
    /// D = 2 km; the label inside the right-hand panel, and the vertical
    /// part of its ⟨N_e⟩ = 4 line at G = 14.3, say D = 5 km.
    pub fn main_belt(spacing_km: f64) -> Self {
        Self {
            population: Population::MainBelt,
            telescopes: 200.0,
            telescope_m: 0.4,
            spacing_km,
            years: SURVEY_YEARS,
            sky_factor: 1.0,
            events_for_orbit: 3,
        }
    }

    /// Fig. 4: Trojans, the same telescopes "spread out over 1000 km".
    pub fn trojan() -> Self {
        Self {
            population: Population::Trojan,
            spacing_km: 5.0,
            ..Self::main_belt(5.0)
        }
    }

    /// Fig. 5: trans-Neptunian objects, 100 telescopes of 0.4 m, 100 km
    /// apart.
    pub fn tno() -> Self {
        Self {
            population: Population::Tno,
            telescopes: 100.0,
            spacing_km: 100.0,
            ..Self::main_belt(100.0)
        }
    }

    /// Effective array length N × min(d_T, D) (km).
    pub fn effective_length_km(&self, diameter_km: f64) -> f64 {
        self.telescopes * diameter_km.min(self.spacing_km)
    }

    /// Photon noise of one chord (m) for a body of absolute magnitude `h`
    /// against a star of magnitude `m_g`, at the population's distance and
    /// the Table 1 shadow speed.
    pub fn sigma_photon_m(&self, h: f64, m_g: f64) -> f64 {
        let a = self.population.a_au();
        let background = sky_rate_hz(self.telescope_m, self.sky_factor)
            + star_rate_hz(apparent_magnitude(h, a, a), self.telescope_m);
        sigma_photon_m(
            1.0e3 * diameter_km(h, ALBEDO_DEFAULT),
            fresnel_scale_m(a),
            V_PERP_M_S,
            star_rate_hz(m_g, self.telescope_m),
            background,
        )
    }

    /// Total along-track uncertainty of one chord (m).
    pub fn sigma_x_m(&self, h: f64, m_g: f64) -> f64 {
        let d_m = 1.0e3 * diameter_km(h, ALBEDO_DEFAULT);
        let photon = self.sigma_photon_m(h, m_g);
        let gaia = sigma_gaia_along_m(m_g, self.population.a_au());
        let shape = SHAPE_NOISE_ONE_CHORD * d_m;
        (photon * photon + gaia * gaia + shape * shape).sqrt()
    }

    /// Faintest star whose occultation by a body of magnitude `h` is
    /// detected, σ_γ = d_T / 4.
    pub fn detection_limit_mag(&self, h: f64) -> f64 {
        let threshold = 1.0e3 * diameter_km(h, ALBEDO_DEFAULT) / DETECTION_RATIO;
        let (mut lo, mut hi) = (M_BRIGHT, M_FAINT);
        if self.sigma_photon_m(h, lo) > threshold {
            return lo;
        }
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if self.sigma_photon_m(h, mid) < threshold {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// Expected number of events on stars brighter than `m_g` for a body of
    /// magnitude `h`, Eq. (4).
    pub fn events(&self, h: f64, m_g: f64) -> f64 {
        expected_events(
            self.years,
            DUTY_CYCLE,
            m_g,
            self.population.a_au(),
            self.effective_length_km(diameter_km(h, ALBEDO_DEFAULT)),
        )
    }

    /// Evaluate Eq. (2) and the bookkeeping that goes with it.
    pub fn evaluate(&self) -> Merit {
        let pop = self.population;
        let dh = 0.02;
        let dm = 0.01;
        let n_h = ((pop.h_limit() - pop.h_bright()) / dh).ceil() as usize;
        let dh = (pop.h_limit() - pop.h_bright()) / n_h as f64;
        let mut information = 0.0;
        let mut detected = 0.0;
        let mut counted = 0.0;
        let mut bodies_with_orbit = 0.0;
        let mut peak = (0.0, 0.0, 0.0);
        for ih in 0..n_h {
            let h = pop.h_bright() + (ih as f64 + 0.5) * dh;
            let bodies = pop.differential(h) * dh;
            let m_limit = self.detection_limit_mag(h);
            let n_m = ((m_limit - M_BRIGHT) / dm).ceil() as usize;
            for im in 0..n_m {
                let m = M_BRIGHT + (im as f64 + 0.5) * dm;
                let brighter = self.events(h, m);
                let rate = std::f64::consts::LN_10 * GAIA_SLOPE * brighter * dm;
                let weight = at_least(self.events_for_orbit, brighter);
                let sigma = self.sigma_x_m(h, m);
                let cell = bodies * rate * weight / (sigma * sigma);
                information += cell;
                detected += bodies * rate;
                counted += bodies * rate * weight;
                let density = cell / (dh * dm);
                if density > peak.0 {
                    peak = (density, h, m);
                }
            }
            bodies_with_orbit +=
                bodies * at_least(self.events_for_orbit + 1, self.events(h, m_limit));
        }
        Merit {
            sigma_tot_m: information.sqrt().recip(),
            events_detected: detected,
            events_counted: counted,
            bodies_contributing: bodies_with_orbit,
            peak_diameter_km: diameter_km(peak.1, ALBEDO_DEFAULT),
            peak_star_mag: peak.2,
        }
    }
}

/// Brightest and faintest star magnitudes integrated over.
const M_BRIGHT: f64 = 6.0;
const M_FAINT: f64 = 21.0;

/// Probability that a Poisson variable of mean `mean` is at least `k`.
pub fn at_least(k: u32, mean: f64) -> f64 {
    let mut term = (-mean).exp();
    let mut below = 0.0;
    for j in 0..k {
        below += term;
        term *= mean / (j as f64 + 1.0);
    }
    (1.0 - below).max(0.0)
}

/// Result of [`Scenario::evaluate`].
#[derive(Debug, Clone, Copy)]
pub struct Merit {
    /// Eq. (2) (m).
    pub sigma_tot_m: f64,
    /// Detected occultations over the survey, whether or not they count.
    pub events_detected: f64,
    /// Those that follow at least three better ones on the same body.
    pub events_counted: f64,
    /// Bodies with at least four detected occultations.
    pub bodies_contributing: f64,
    /// Where the information density in (H, m_G) peaks.
    pub peak_diameter_km: f64,
    pub peak_star_mag: f64,
}
