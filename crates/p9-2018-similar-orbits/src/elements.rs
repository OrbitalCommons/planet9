//! Table 1 of Khain et al. (2018) and the quantities derived from it.

/// Best-fit barycentric elements and 1σ uncertainties of one triplet object
/// (Table 1). Angles in degrees.
#[derive(Debug, Clone, Copy)]
pub struct TripletObject {
    pub name: &'static str,
    pub a: f64,
    pub sigma_a: f64,
    pub e: f64,
    pub sigma_e: f64,
    pub i_deg: f64,
    pub sigma_i_deg: f64,
    pub arg_peri_deg: f64,
    pub node_deg: f64,
    /// Absolute magnitude H (Table 1, no uncertainty given).
    pub h_mag: f64,
    /// Published perihelion distance (AU), Table 1.
    pub published_q: f64,
    /// Published aphelion distance (AU), Table 1.
    pub published_aphelion: f64,
    /// Published diameter (km) at albedo 10%, Section 2.2.
    pub published_diameter_km: f64,
}

impl TripletObject {
    /// Perihelion distance q = a(1 − e).
    pub fn perihelion(&self) -> f64 {
        self.a * (1.0 - self.e)
    }

    /// Aphelion distance Q = a(1 + e).
    pub fn aphelion(&self) -> f64 {
        self.a * (1.0 + self.e)
    }
}

/// The three objects in Table 1 order: 2013 UH15, 2016 QV89, 2016 QU89.
pub const TRIPLET: [TripletObject; 3] = [
    TripletObject {
        name: "2013 UH15",
        a: 173.6,
        sigma_a: 1.7,
        e: 0.798,
        sigma_e: 0.002,
        i_deg: 26.081,
        sigma_i_deg: 0.001,
        arg_peri_deg: 282.87,
        node_deg: 176.543,
        h_mag: 7.7,
        published_q: 35.0,
        published_aphelion: 312.0,
        published_diameter_km: 120.0,
    },
    TripletObject {
        name: "2016 QV89",
        a: 171.70,
        sigma_a: 0.05,
        e: 0.76731,
        sigma_e: 0.00007,
        i_deg: 21.38750,
        sigma_i_deg: 0.00007,
        arg_peri_deg: 281.093,
        node_deg: 173.2150,
        h_mag: 5.9,
        published_q: 39.95,
        published_aphelion: 303.45,
        published_diameter_km: 280.0,
    },
    TripletObject {
        name: "2016 QU89",
        a: 171.40,
        sigma_a: 0.02,
        e: 0.79439,
        sigma_e: 0.00002,
        i_deg: 16.97552,
        sigma_i_deg: 0.00002,
        arg_peri_deg: 303.337,
        node_deg: 102.8996,
        h_mag: 7.95,
        published_q: 35.249,
        published_aphelion: 307.63,
        published_diameter_km: 110.0,
    },
];

/// Abstract: "(i, ω, Ω) vary by 6, 15, and 49 deg, respectively".
pub const PUBLISHED_ANGLE_VARIATION_DEG: [f64; 3] = [6.0, 15.0, 49.0];
/// Section 5 [1]: "(i, ω, Ω) fall within ranges of 9, 20, and ∼70 degrees".
pub const PUBLISHED_ANGLE_RANGE_DEG: [f64; 3] = [9.0, 20.0, 70.0];
/// Section 2.2 / Section 5 [1]: "(a, e) varying by less than about 2 percent".
pub const PUBLISHED_AE_VARIATION_FRACTION: f64 = 0.02;
/// Section 2.2: assumed albedo for the quoted sizes.
pub const ASSUMED_ALBEDO: f64 = 0.10;
/// Section 2.2: "the two smaller objects ... have about 15% the mass of the
/// largest object".
pub const PUBLISHED_SMALL_MASS_FRACTION: f64 = 0.15;
/// Section 4.1: the most populated Neptune resonance of 2016 QV89 is 2:27,
/// "which corresponds to a semi-major axis of about a = 170 AU".
pub const PUBLISHED_NEPTUNE_2_27_A_AU: f64 = 170.0;
/// Section 4.2.1: the anti-aligned test Planet Nine, a9 = 315 AU, e9 = 0.5.
pub const P9_ANTIALIGNED_A_AU: f64 = 315.0;
/// Section 4.2.2: the circulating test Planet Nine, a9 = 505 AU, e9 = 0.5.
pub const P9_CIRCULATING_A_AU: f64 = 505.0;
/// e9 of both Section 4.2 test planets.
pub const P9_TEST_E: f64 = 0.5;
/// Section 4.2.1: "our choice of q9 ∼ 150 AU".
pub const PUBLISHED_P9_ANTIALIGNED_Q_AU: f64 = 150.0;

/// Absolute difference of two angles in degrees, folded into [0, 180].
pub fn angle_separation_deg(x: f64, y: f64) -> f64 {
    let d = (x - y).rem_euclid(360.0);
    d.min(360.0 - d)
}

fn pairwise(values: [f64; 3]) -> [f64; 3] {
    [
        angle_separation_deg(values[0], values[1]),
        angle_separation_deg(values[0], values[2]),
        angle_separation_deg(values[1], values[2]),
    ]
}

fn angles(o: &TripletObject) -> [f64; 3] {
    [o.i_deg, o.arg_peri_deg, o.node_deg]
}

fn per_angle<F: Fn([f64; 3]) -> f64>(f: F) -> [f64; 3] {
    let mut out = [0.0; 3];
    for (k, slot) in out.iter_mut().enumerate() {
        let vals = [
            angles(&TRIPLET[0])[k],
            angles(&TRIPLET[1])[k],
            angles(&TRIPLET[2])[k],
        ];
        *slot = f(vals);
    }
    out
}

/// Mean pairwise separation of (i, ω, Ω) over the three pairs, in degrees.
/// This is the statistic that reproduces the abstract's "6, 15, and 49 deg".
pub fn mean_pairwise_angle_separation_deg() -> [f64; 3] {
    per_angle(|v| pairwise(v).iter().sum::<f64>() / 3.0)
}

/// Largest pairwise separation (the full range) of (i, ω, Ω), in degrees.
/// This is the Section 5 "ranges of 9, 20, and ∼70 degrees".
pub fn angle_range_deg() -> [f64; 3] {
    per_angle(|v| pairwise(v).iter().cloned().fold(0.0, f64::max))
}

/// Largest fractional deviation of a and of e from their triplet mean.
pub fn ae_max_fractional_deviation() -> (f64, f64) {
    let dev = |vals: [f64; 3]| {
        let mean = vals.iter().sum::<f64>() / 3.0;
        vals.iter()
            .map(|v| (v - mean).abs() / mean)
            .fold(0.0, f64::max)
    };
    (dev(TRIPLET.map(|o| o.a)), dev(TRIPLET.map(|o| o.e)))
}

/// Diameter (km) from absolute magnitude and geometric albedo,
/// D = 1329 km / √p · 10^(−H/5). This is the inverse of
/// `p9_core::analysis::photometry::absolute_magnitude`.
pub fn diameter_km(h_mag: f64, albedo: f64) -> f64 {
    1329.0 / albedo.sqrt() * 10f64.powf(-h_mag / 5.0)
}

/// Mass of each smaller object relative to 2016 QV89, assuming equal albedo
/// and density (mass ∝ D³, so ∝ 10^(−3ΔH/5)). Order: [2013 UH15, 2016 QU89].
pub fn small_mass_fractions() -> [f64; 2] {
    let d_big = diameter_km(TRIPLET[1].h_mag, ASSUMED_ALBEDO);
    [TRIPLET[0], TRIPLET[2]].map(|o| (diameter_km(o.h_mag, ASSUMED_ALBEDO) / d_big).powi(3))
}
