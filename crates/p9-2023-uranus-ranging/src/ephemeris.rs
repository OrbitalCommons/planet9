//! Planet positions "sampled ... from the JPL HORIZONS database"
//! (Section 2.3), archived once in `data/cruise_states.csv`.
//!
//! The file holds heliocentric ecliptic J2000 states of the four giant
//! planet barycentres every four days and of the Earth every day, from
//! 20 Dec 2035 to 12 Dec 2044 (the two timestamps of Fig. 1). Its header
//! records the Horizons query. Between nodes the giants are interpolated
//! with a cubic Hermite polynomial on position and velocity, good to a few
//! metres; the Earth is only ever needed at the daily nodes.

use nalgebra::Vector3;

const CSV: &str = include_str!("../data/cruise_states.csv");

/// Julian date (TDB) of the first node: 2035-Dec-20 00:00.
pub const JD_START: f64 = 2_464_681.5;
/// Julian date (TDB) of the last node: 2044-Dec-12 00:00.
pub const JD_END: f64 = 2_467_961.5;
/// Spacing of the giant-planet nodes (days).
pub const GIANT_STEP_DAYS: f64 = 4.0;

/// Position (AU) and velocity (AU/day).
pub type State = (Vector3<f64>, Vector3<f64>);

/// The archived states.
pub struct Ephemeris {
    /// Jupiter, Saturn, Uranus, Neptune at every fourth day.
    giants: [Vec<State>; 4],
    /// Earth at every day.
    earth: Vec<State>,
}

impl Ephemeris {
    /// Parse the archived file.
    pub fn load() -> Self {
        let mut giants: [Vec<State>; 4] = Default::default();
        let mut earth = Vec::new();
        for line in CSV.lines().filter(|l| !l.starts_with('#')) {
            let mut fields = line.split(',');
            let body = fields.next().expect("body name");
            let v: Vec<f64> = fields.map(|f| f.parse().expect("numeric field")).collect();
            assert_eq!(v.len(), 7, "jd and six state components");
            let state = (
                Vector3::new(v[1], v[2], v[3]),
                Vector3::new(v[4], v[5], v[6]),
            );
            let (list, step) = match body {
                "jupiter" => (&mut giants[0], GIANT_STEP_DAYS),
                "saturn" => (&mut giants[1], GIANT_STEP_DAYS),
                "uranus" => (&mut giants[2], GIANT_STEP_DAYS),
                "neptune" => (&mut giants[3], GIANT_STEP_DAYS),
                "earth" => (&mut earth, 1.0),
                other => panic!("unknown body {other}"),
            };
            assert_eq!(v[0], JD_START + step * list.len() as f64, "{body} epoch");
            list.push(state);
        }
        Self { giants, earth }
    }

    /// Days covered by the archive.
    pub fn span_days(&self) -> usize {
        self.earth.len() - 1
    }

    /// Heliocentric position of giant `k` (0 = Jupiter ... 3 = Neptune)
    /// `t_days` after [`JD_START`] (AU).
    pub fn giant_position(&self, k: usize, t_days: f64) -> Vector3<f64> {
        let nodes = &self.giants[k];
        let i = ((t_days / GIANT_STEP_DAYS).floor() as usize).min(nodes.len() - 2);
        hermite(
            &nodes[i],
            &nodes[i + 1],
            GIANT_STEP_DAYS,
            t_days / GIANT_STEP_DAYS - i as f64,
        )
    }

    /// Heliocentric state of the Earth `day` days after [`JD_START`].
    pub fn earth(&self, day: usize) -> State {
        self.earth[day]
    }

    /// Node `i` of giant `k`.
    pub fn giant_node(&self, k: usize, i: usize) -> State {
        self.giants[k][i]
    }
}

/// Cubic Hermite interpolation of position between two states `h` days
/// apart, at fraction `s` of the interval.
pub fn hermite(a: &State, b: &State, h: f64, s: f64) -> Vector3<f64> {
    let (s2, s3) = (s * s, s * s * s);
    a.0 * (2.0 * s3 - 3.0 * s2 + 1.0)
        + a.1 * (h * (s3 - 2.0 * s2 + s))
        + b.0 * (-2.0 * s3 + 3.0 * s2)
        + b.1 * (h * (s3 - s2))
}

#[cfg(test)]
mod tests {
    use super::*;
    use p9_core::constants::AU_M;

    #[test]
    fn archive_covers_the_cruise() {
        let eph = Ephemeris::load();
        assert_eq!(eph.span_days(), (JD_END - JD_START) as usize);
        assert_eq!(eph.span_days(), 3280);
        for k in 0..4 {
            assert_eq!(eph.giants[k].len(), 821);
        }
        // Heliocentric distances on 20 Dec 2035 as archived: Jupiter 4.99,
        // Saturn 9.14, Uranus 18.83, Neptune 29.83 AU; the Earth, two weeks
        // before perihelion, 0.984 AU.
        let r: Vec<f64> = (0..4).map(|k| eph.giant_position(k, 0.0).norm()).collect();
        assert!((r[0] - 4.993).abs() < 0.001, "{r:?}");
        assert!((r[1] - 9.135).abs() < 0.001, "{r:?}");
        assert!((r[2] - 18.828).abs() < 0.001, "{r:?}");
        assert!((r[3] - 29.833).abs() < 0.001, "{r:?}");
        assert!((eph.earth(0).0.norm() - 0.984).abs() < 0.001);
    }

    #[test]
    fn hermite_interpolation_is_good_to_metres() {
        // Interpolate across eight days and compare with the archived node
        // in the middle. The error of the four-day interpolation actually
        // used is sixteen times smaller: 58 m here, under 4 m there.
        let eph = Ephemeris::load();
        let mut worst: f64 = 0.0;
        for k in 0..4 {
            for i in (0..818).step_by(7) {
                let mid = hermite(&eph.giant_node(k, i), &eph.giant_node(k, i + 2), 8.0, 0.5);
                worst = worst.max((mid - eph.giant_node(k, i + 1).0).norm() * AU_M);
            }
        }
        eprintln!("worst eight-day Hermite error {worst:.2} m");
        assert!(worst < 80.0, "{worst}");
    }
}
