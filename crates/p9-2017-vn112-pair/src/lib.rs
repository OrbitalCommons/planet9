//! Reproduction of de León, de la Fuente Marcos & de la Fuente Marcos (2017),
//! "Visible spectra of (474640) 2004 VN112–2013 RF98 with OSIRIS at the 10.4 m
//! GTC: evidence for binary dissociation near aphelion among the extreme
//! trans-Neptunian objects", MNRAS Letters (arXiv:1701.02534).
//!
//! The paper is mostly observational: GTC/OSIRIS visible spectra of the two
//! ETNOs, r′ photometry and new astrometry of 2013 RF98. The spectra themselves
//! are not tabulated, so the slope fits cannot be redone. What *is* computable
//! from numbers printed in the paper is the orbital geometry of the pair, which
//! is the paper's dynamical argument for a common origin.
//!
//! # Headline numbers reproduced
//!
//! From the osculating elements in the paper (footnotes 1 and 2 for the
//! 2016 August orbits; Section 3.3 for the improved 2013 RF98 orbit) and,
//! for 474640 at the epoch of that improved orbit, Table 1 of the authors'
//! follow-up arXiv:1709.06813:
//!
//! | quantity | published | where |
//! |---|---|---|
//! | perihelion-direction separation, new orbit | 14.2° ± 0.6° | §3.3, Conclusions (iii) |
//! | orbital-pole separation, new orbit | 4.056° ± 0.003° | §3.3 |
//! | velocity-at-perihelion separation, new orbit | 14.1° ± 0.6° | §3.3 |
//! | perihelion-direction separation, 2016 Aug orbit | 9.8° | §1 |
//! | orbital-pole separation, 2016 Aug orbit | 4.1° | §1 |
//! | velocity-at-perihelion separation, 2016 Aug orbit | 9.5° | §1 |
//! | aphelion distances Q (2016 Aug orbits) | 589 au vs 577 au | §1 |
//! | mean spectral slopes (%/0.1 µm) | 12 ± 2 and 15 ± 2 | Table 1, Abstract |
//!
//! The spectral-slope means are the arithmetic mean and sample standard
//! deviation of the individual-spectrum slopes in Table 1 (the paper says the
//! mean slopes "are the means of the individual spectra and their errors, the
//! associated standard deviations", §3.1).
//!
//! # Model
//!
//! Pure two-body geometry in the J2000 ecliptic frame. For elements
//! (i, Ω, ω):
//!
//! * pole p̂ = (sin i sin Ω, −sin i cos Ω, cos i) — `p9_core::analysis::poles::pole_vector`;
//! * perihelion direction P̂ = (cos Ω cos ω − sin Ω sin ω cos i,
//!   sin Ω cos ω + cos Ω sin ω cos i, sin ω sin i);
//! * velocity direction at perihelion = p̂ × P̂ (antiparallel at aphelion,
//!   hence the paper's "perihelion/aphelion");
//! * Q = a(1 + e).
//!
//! Separations are great-circle angles between unit vectors
//! (`p9_core::analysis::poles::pole_separation_deg`, which is a generic
//! unit-vector angle).
//!
//! # Results and gaps
//!
//! * New orbit (§3.3). The paper prints the new 2013 RF98 elements at epoch
//!   2457800.5 JD, but its only 474640 elements (footnote 1) are at
//!   2457600.5. The same authors' follow-up, de la Fuente Marcos, de la
//!   Fuente Marcos & Aarseth (2017, arXiv:1709.06813), Table 1, gives both
//!   objects at 2457800.5, heliocentric and barycentric. Three element sets:
//!
//!   | 474640 elements | perihelia | poles | velocities |
//!   |---|---|---|---|
//!   | published, §3.3 | 14.2° ± 0.6° | 4.056° ± 0.003° | 14.1° ± 0.6° |
//!   | common epoch, heliocentric | 14.187° | 4.0557° | 14.062° |
//!   | common epoch, barycentric | 14.210° | 4.0589° | 14.083° |
//!   | footnote 1, 200 d earlier | 14.254° | 4.0646° | 14.131° |
//!
//!   With common-epoch heliocentric elements all three round to the printed
//!   digits; the pole separation is 0.0003° from the published value,
//!   against a formal error of 0.003°. With the footnote-1 elements it was
//!   0.009° (2.9σ) high. The barycentric columns give 4.059°, which is what
//!   the follow-up itself quotes ("4.059° ± 0.003°"), so the two papers
//!   differ by the choice of origin, and this one used heliocentric
//!   elements. The follow-up's perihelion figure (14.1° ± 0.7°) is not the
//!   nominal value of either column (14.19° and 14.21°); how it was formed
//!   is not stated.
//! * 2016 August orbits (§1): poles 4.105° (4.1), but perihelia 10.25°
//!   (published 9.8, ratio 1.045) and velocities 10.15° (9.5, ratio 1.069).
//!   Footnote 2 prints ω = 316° ± 6° for 2013 RF98, rounded to the whole
//!   degree; that rounding alone moves the perihelion direction by up to
//!   ~0.5°, and the published values sit well inside the stated ±6° ω
//!   uncertainty. Not tuned.
//! * Not reproduced: the "< 0.0002" chance-pair probability (needs the
//!   authors' Monte Carlo visibility model; Section 2.2 of the follow-up
//!   describes a related one, which `p9-2017-binary-stripping` attempts),
//!   and the backward N-body runs
//!   with a 10–20 M⊕ perturber (Fig. 4; details deferred to a later paper).

use p9_core::analysis::poles::{pole_separation_deg, pole_vector};
use p9_core::constants::DEG2RAD;

/// Heliocentric osculating elements (angles in degrees, a in au).
#[derive(Debug, Clone, Copy)]
pub struct Orbit {
    pub a: f64,
    pub e: f64,
    pub i: f64,
    pub node: f64,
    pub peri: f64,
}

/// (474640) 2004 VN112, JPL 2016 August solution, epoch 2457600.5 JD TDB
/// (footnote 1).
pub const VN112: Orbit = Orbit {
    a: 318.0,
    e: 0.8513,
    i: 25.5748,
    node: 65.9990,
    peri: 327.121,
};

/// 2013 RF98, Horizons 2016 August solution (56-d arc), epoch 2457600.5 JD
/// TDB (footnote 2).
pub const RF98_2016_AUG: Orbit = Orbit {
    a: 307.0,
    e: 0.882,
    i: 29.62,
    node: 67.51,
    peri: 316.0,
};

/// 2013 RF98, improved Horizons solution including the GTC astrometry
/// (1092-d arc), epoch 2457800.5 JD TDB (Section 3.3).
pub const RF98_NEW: Orbit = Orbit {
    a: 349.0,
    e: 0.897,
    i: 29.572,
    node: 67.596,
    peri: 311.8,
};

/// (474640) 2004 VN112 at the epoch of [`RF98_NEW`], 2457800.5 JD TDB,
/// heliocentric. Not printed in the paper: taken from Table 1 of the same
/// authors' follow-up, de la Fuente Marcos, de la Fuente Marcos & Aarseth
/// (2017), arXiv:1709.06813 ("Source: JPL's Small-Body Database"). The
/// 2013 RF98 heliocentric column of that table is [`RF98_NEW`] digit for
/// digit.
pub const VN112_COMMON_EPOCH: Orbit = Orbit {
    a: 316.4,
    e: 0.8505,
    i: 25.5848,
    node: 65.9893,
    peri: 327.061,
};

/// Barycentric columns of the same Table 1 (arXiv:1709.06813), epoch
/// 2457800.5 JD TDB: (474640) 2004 VN112.
pub const VN112_COMMON_EPOCH_BARYCENTRIC: Orbit = Orbit {
    a: 327.3,
    e: 0.8554,
    i: 25.5479,
    node: 66.0223,
    peri: 326.990,
};

/// Barycentric columns of the same Table 1 (arXiv:1709.06813): 2013 RF98.
pub const RF98_NEW_BARYCENTRIC: Orbit = Orbit {
    a: 364.0,
    e: 0.901,
    i: 29.538,
    node: 67.636,
    peri: 311.7,
};

/// Separations the follow-up (arXiv:1709.06813, Section 2) quotes for its
/// Table 1: perihelia "14.1 (14.1 +/- 0.7)", poles "4.1 (4.059 +/- 0.003)",
/// velocities 14.1.
pub const PUBLISHED_FOLLOW_UP: [f64; 3] = [14.1, 4.059, 14.1];

/// Published separations (degrees): perihelia, poles, velocities.
pub const PUBLISHED_NEW: [f64; 3] = [14.2, 4.056, 14.1];
/// Published one-sigma uncertainties on [`PUBLISHED_NEW`] (Section 3.3).
pub const PUBLISHED_NEW_SIGMA: [f64; 3] = [0.6, 0.003, 0.6];
/// Published separations with the 2016 August orbits (Section 1).
pub const PUBLISHED_2016_AUG: [f64; 3] = [9.8, 4.1, 9.5];
/// Published aphelion distances (au), 474640 and 2013 RF98 (Section 1).
pub const PUBLISHED_Q: [f64; 2] = [589.0, 577.0];

/// Individual-spectrum slopes (%/0.1 µm), Table 1.
pub const SLOPES_VN112: [f64; 2] = [10.2, 13.3];
pub const SLOPES_RF98: [f64; 4] = [14.9, 12.3, 17.1, 16.1];
/// Published mean slopes and standard deviations (Table 1): (mean, sd).
pub const PUBLISHED_SLOPE_VN112: (f64, f64) = (12.0, 2.0);
pub const PUBLISHED_SLOPE_RF98: (f64, f64) = (15.0, 2.0);

/// Unit vector from the Sun to perihelion, ecliptic frame.
pub fn perihelion_direction(o: &Orbit) -> [f64; 3] {
    let (si, ci) = (o.i * DEG2RAD).sin_cos();
    let (sn, cn) = (o.node * DEG2RAD).sin_cos();
    let (sw, cw) = (o.peri * DEG2RAD).sin_cos();
    [cn * cw - sn * sw * ci, sn * cw + cn * sw * ci, sw * si]
}

/// Unit orbital pole, ecliptic frame.
pub fn pole(o: &Orbit) -> [f64; 3] {
    pole_vector(o.i * DEG2RAD, o.node * DEG2RAD)
}

/// Unit vector along the velocity at perihelion (pole × perihelion).
pub fn perihelion_velocity_direction(o: &Orbit) -> [f64; 3] {
    let n = pole(o);
    let p = perihelion_direction(o);
    [
        n[1] * p[2] - n[2] * p[1],
        n[2] * p[0] - n[0] * p[2],
        n[0] * p[1] - n[1] * p[0],
    ]
}

/// Aphelion distance Q = a(1 + e), au.
pub fn aphelion(o: &Orbit) -> f64 {
    o.a * (1.0 + o.e)
}

/// Angular separations (degrees) between two orbits: perihelion directions,
/// orbital poles, velocity-at-perihelion directions.
pub fn separations(a: &Orbit, b: &Orbit) -> [f64; 3] {
    [
        pole_separation_deg(perihelion_direction(a), perihelion_direction(b)),
        pole_separation_deg(pole(a), pole(b)),
        pole_separation_deg(
            perihelion_velocity_direction(a),
            perihelion_velocity_direction(b),
        ),
    ]
}

/// Arithmetic mean and sample (n − 1) standard deviation.
pub fn mean_and_sd(x: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let m = x.iter().sum::<f64>() / n;
    let var = x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (n - 1.0);
    (m, var.sqrt())
}
