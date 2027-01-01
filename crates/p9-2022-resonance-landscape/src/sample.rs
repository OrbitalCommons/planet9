//! The 23 objects of Table 1: barycentric J2000 elements at perihelion.

use p9_core::constants::DEG2RAD;
use p9_core::types::OrbitalElements;

/// How the text (Secs. 3.2 and 5) describes an object's best-fit orbit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Published {
    /// Consistent with stable libration in a Neptune resonance.
    Resonant,
    /// Uncertain orbit that is nonetheless ruled out as currently resonant.
    NonResonant,
    /// Far enough out, or scattering enough, that resonances hardly matter.
    Unaffected,
    /// Weakly scattering, with no stable resonance nearby.
    Scattering,
}

#[derive(Debug, Clone, Copy)]
pub struct Tno {
    pub name: &'static str,
    /// Semi-major axis and its 1-sigma uncertainty (AU).
    pub a: f64,
    pub sigma_a: f64,
    /// Perihelion distance (AU).
    pub q: f64,
    pub e: f64,
    pub i_deg: f64,
    pub omega_deg: f64,
    pub node_deg: f64,
    /// Time of perihelion passage (JD).
    pub t_peri_jd: f64,
    /// Longitude ahead of Neptune at perihelion (deg).
    pub psi_deg: f64,
    pub published: Published,
}

impl Tno {
    /// The orbit at perihelion with semi-major axis `a` and Table 1's q.
    pub fn at_perihelion(&self, a: f64) -> OrbitalElements {
        OrbitalElements {
            a,
            e: 1.0 - self.q / a,
            i: self.i_deg * DEG2RAD,
            omega_big: self.node_deg * DEG2RAD,
            omega: self.omega_deg * DEG2RAD,
            mean_anomaly: 0.0,
        }
    }

    /// Longitude of perihelion (deg).
    pub fn varpi_deg(&self) -> f64 {
        (self.omega_deg + self.node_deg).rem_euclid(360.0)
    }
}

/// Objects shared with the Brown & Batygin (2021) sample, marked in Table 1.
pub const SHARED: [&str; 9] = [
    "Sedna",
    "2013 RA109",
    "2015 RX245",
    "2010 GB174",
    "474640",
    "2013 FT28",
    "2012 VP113",
    "148209",
    "505478",
];

macro_rules! tno {
    ($name:literal, $a:literal, $sa:literal, $q:literal, $e:literal, $i:literal, $w:literal,
     $node:literal, $tp:literal, $psi:literal, $class:ident) => {
        Tno {
            name: $name,
            a: $a,
            sigma_a: $sa,
            q: $q,
            e: $e,
            i_deg: $i,
            omega_deg: $w,
            node_deg: $node,
            t_peri_jd: $tp,
            psi_deg: $psi,
            published: Published::$class,
        }
    };
}

#[rustfmt::skip]
pub const TABLE_1: [Tno; 23] = [
    tno!("2015 KG163", 679.8, 5.1, 40.49, 0.9404, 13.99, 32.1, 219.1, 2459754.81, 256.9, Unaffected),
    tno!("Sedna", 506.4, 0.17, 76.19, 0.8495, 11.93, 311.3, 144.4, 2479347.99, 345.2, Unaffected),
    tno!("2013 RA109", 463.0, 2.1, 46.01, 0.9006, 12.40, 262.9, 104.8, 2454266.49, 46.7, Scattering),
    tno!("2015 RX245", 423.7, 5.2, 45.55, 0.8925, 12.14, 65.1, 8.6, 2475608.68, 345.4, NonResonant),
    tno!("2016 SD106", 350.2, 3.8, 42.70, 0.8781, 4.81, 162.6, 219.4, 2464562.83, 359.6, NonResonant),
    tno!("2010 GB174", 348.7, 7.3, 48.59, 0.8606, 21.56, 347.3, 130.7, 2433928.47, 279.2, Resonant),
    tno!("474640", 327.7, 1.7, 47.32, 0.8556, 25.55, 327.0, 66.0, 2455064.31, 67.4, Resonant),
    tno!("2013 SL102", 314.5, 0.75, 38.13, 0.8788, 6.50, 265.5, 94.7, 2455323.11, 32.8, Scattering),
    tno!("2015 GT50", 311.2, 2.5, 38.41, 0.8765, 8.79, 129.0, 46.1, 2451595.57, 229.8, Scattering),
    tno!("2013 FT28", 291.7, 1.6, 43.50, 0.8509, 17.38, 40.7, 217.7, 2473469.28, 182.1, Resonant),
    tno!("2014 WB556", 280.4, 1.1, 42.70, 0.8477, 24.16, 235.3, 114.9, 2451283.61, 46.8, Resonant),
    tno!("2012 VP113", 261.9, 1.5, 80.52, 0.6926, 24.05, 293.9, 90.8, 2443932.38, 126.4, Unaffected),
    tno!("2016 SA59", 245.0, 0.6, 39.09, 0.8456, 21.50, 200.2, 174.6, 2453106.10, 60.8, Resonant),
    tno!("148209", 222.0, 0.6, 44.12, 0.8012, 22.76, 316.7, 128.3, 2438857.48, 216.6, Resonant),
    tno!("505478", 200.2, 0.8, 43.92, 0.7806, 10.65, 252.1, 192.0, 2476000.65, 353.4, NonResonant),
    tno!("2003 SS422", 190.7, 0.7, 39.59, 0.7924, 16.80, 206.8, 151.1, 2454394.39, 35.9, Resonant),
    tno!("2015 UN105", 185.0, 2.2, 41.41, 0.7761, 37.02, 231.5, 129.4, 2453134.01, 46.4, Resonant),
    tno!("2016 QV89", 171.62, 0.08, 39.95, 0.7672, 21.39, 281.1, 173.2, 2469915.13, 39.8, Resonant),
    tno!("2018 AD39", 165.8, 7.6, 38.67, 0.7668, 19.77, 49.22, 330.1, 2428376.33, 213.1, Resonant),
    tno!("506479", 159.6, 0.35, 38.10, 0.7613, 15.50, 10.8, 197.9, 2454873.70, 243.6, NonResonant),
    tno!("2005 RH52", 153.7, 0.18, 39.00, 0.7463, 20.45, 32.5, 306.1, 2452802.96, 26.1, Resonant),
    tno!("2015 KH163", 153.0, 0.58, 39.94, 0.7390, 27.14, 230.8, 67.6, 2471713.22, 233.0, Resonant),
    tno!("496315", 150.2, 0.19, 41.04, 0.7268, 33.54, 42.6, 210.7, 2465015.57, 227.6, NonResonant),
];
