//! Di Ruscio et al. (2020) Cassini normal points relative to INPOP19a.
//!
//! Residuals are **two-way metres**, not one-way ranges and not raw light times.
//! Epochs are decimal-year UTC reception times. The source publishes no
//! per-point uncertainty column: consumers must state any weighting assumption.
use starfield::time::{Time, Timescale};
use std::sync::LazyLock;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CassiniGroup {
    Navigation,
    Titan,
    GrandFinale,
}
#[derive(Clone, Debug)]
pub struct CassiniNormalPoint {
    pub group: CassiniGroup,
    pub station: u16,
    pub decimal_year_utc: f64,
    pub residual_two_way_m: f64,
}
impl CassiniNormalPoint {
    /// Calendar-year interpretation of the provider's decimal UTC year.
    /// Leap seconds are handled by Timescale after conversion to civil time;
    /// the fractional year itself uses 365/366 calendar days. The provider
    /// does not give a finer definition, so this convention is explicit.
    pub fn epoch(&self, ts: &Timescale) -> Time {
        let year = self.decimal_year_utc.floor() as i32;
        let leap = year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
        let lengths = [
            31,
            if leap { 29 } else { 28 },
            31,
            30,
            31,
            30,
            31,
            31,
            30,
            31,
            30,
            31,
        ];
        let days = (self.decimal_year_utc - year as f64) * if leap { 366.0 } else { 365.0 };
        let mut day = days.floor() as u32;
        let mut month = 0;
        while day >= lengths[month] {
            day -= lengths[month];
            month += 1;
        }
        let seconds = days.fract() * 86400.0;
        let hour = (seconds / 3600.0).floor() as u32;
        let minute = ((seconds - hour as f64 * 3600.0) / 60.0).floor() as u32;
        let second = seconds - hour as f64 * 3600.0 - minute as f64 * 60.0;
        ts.utc((year, month as u32 + 1, day + 1, hour, minute, second))
    }
}
pub static CASSINI_NORMAL_POINTS: LazyLock<Vec<CassiniNormalPoint>> = LazyLock::new(|| {
    include_str!("../../data/cassini/normal_points.csv")
        .lines()
        .skip(1)
        .map(|line| {
            let f: Vec<_> = line.split(',').collect();
            assert_eq!(f.len(), 4);
            let group = match f[0] {
                "navigation" => CassiniGroup::Navigation,
                "titan" => CassiniGroup::Titan,
                "grand_finale" => CassiniGroup::GrandFinale,
                _ => panic!("unknown Cassini group"),
            };
            let row = CassiniNormalPoint {
                group,
                station: f[1].parse().unwrap(),
                decimal_year_utc: f[2].parse().unwrap(),
                residual_two_way_m: f[3].parse().unwrap(),
            };
            assert!(row.decimal_year_utc.is_finite() && row.residual_two_way_m.is_finite());
            row
        })
        .collect()
});
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn preserves_all_three_sources_and_two_way_units() {
        let p = &*CASSINI_NORMAL_POINTS;
        assert_eq!(p.len(), 623);
        for (g, n) in [
            (CassiniGroup::Navigation, 572),
            (CassiniGroup::Titan, 42),
            (CassiniGroup::GrandFinale, 9),
        ] {
            assert_eq!(p.iter().filter(|p| p.group == g).count(), n);
        }
        let row = p
            .iter()
            .find(|p| (p.decimal_year_utc - 2006.2834795680).abs() < 1e-10)
            .unwrap();
        assert_eq!(row.residual_two_way_m, -4.8804);
        assert!(p
            .windows(2)
            .all(|w| w[0].decimal_year_utc <= w[1].decimal_year_utc));
    }
    #[test]
    fn decimal_year_accounts_for_leap_year() {
        let ts = Timescale::default();
        let p = CassiniNormalPoint {
            group: CassiniGroup::Navigation,
            station: 14,
            decimal_year_utc: 2008.5,
            residual_two_way_m: 0.0,
        };
        assert!((p.epoch(&ts).tdb() - ts.utc((2008, 7, 2)).tdb()).abs() < 1e-9);
    }
}
