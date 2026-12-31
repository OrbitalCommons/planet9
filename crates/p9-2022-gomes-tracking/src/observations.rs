//! The planetary observations of Table 3 (Section 5.1).
//!
//! The paper uses "the data currently available on the JPL website"
//! (<https://ssd.jpl.nasa.gov/planets/obs_data.html>) and lists each set in
//! Table 3 with its time span and its "typical uncertainty / sqrt(N)".
//! `data/observation_epochs.csv` archives the epochs of those JPL files
//! (counts per 2- or 4-day bin; the file header names the sources). Each
//! point of a set is given the uncertainty `sigma_table x sqrt(N)`, so the
//! set as a whole carries the weight Table 3 states.
//!
//! Two conventions are settled against the JPL files rather than the text:
//!
//! * **Range uncertainties are those of the round-trip light time.** The
//!   single-point entries of Table 3 equal `c` times the two-way sigma of
//!   the JPL normal-point file (Ulysses 0.061 us -> 18 m, listed as 20 m;
//!   Voyager 2 at Neptune 0.094 us -> 28 m, listed as 30 m), and the paper
//!   differentiates "round-trip light time observables" (Section 4.1). The
//!   one-way distance is therefore known to half the tabulated value.
//! * **The presumed data** follow Section 5.1: 21 more Juno points over
//!   2018-2025, and 16065 Odyssey and 5943 MRO points over the 21 years
//!   2014-2034 (the 2013 counts of the archive, 765 and 283, times 21),
//!   spread evenly.
//!
//! One set is incomplete in the archive: the JPL file of Cassini ranges
//! ends in May 2014, while Table 3 lists 2004-2017 from the INPOP data
//! base. The remaining years are filled at the mean cadence of the archive.

use p9_core::constants::{AU_M, YEAR_DAYS};
use std::collections::HashMap;

const EPOCHS_CSV: &str = include_str!("../data/observation_epochs.csv");

/// Milliarcseconds to radians.
const MAS: f64 = std::f64::consts::PI / (180.0 * 3600.0 * 1000.0);

/// Calendar year of an MJD (Julian years from J2000 = MJD 51544.5).
pub fn mjd_to_year(mjd: f64) -> f64 {
    2000.0 + (mjd - 51_544.5) / YEAR_DAYS
}

pub fn year_to_mjd(year: f64) -> f64 {
    51_544.5 + (year - 2000.0) * YEAR_DAYS
}

/// What one observation measures.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Measurement {
    /// Earth-planet distance.
    Range,
    /// Right ascension and declination.
    Sky,
    /// One angular coordinate along a VLBI baseline, at this angle (rad)
    /// from the right-ascension axis toward north.
    Baseline(f64),
}

/// The subsets of Section 5.3 and the extensions of Section 5.2.1.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Part {
    /// Everything that is not Juno/Cassini or Mars ranging.
    Old,
    /// Published Juno and Cassini ranging.
    JunoCassini,
    /// Presumed Juno ranging 2018-2021.
    JunoPresumedTo2021,
    /// Presumed Juno ranging 2022-2025.
    JunoPresumedLater,
    /// Published Mars ranging.
    Mars,
    /// Presumed Odyssey and MRO ranging 2014-2021.
    MarsPresumedTo2021,
    /// Presumed Odyssey and MRO ranging 2022-2034.
    MarsPresumedLater,
}

impl Part {
    pub const ALL: [Part; 7] = [
        Part::Old,
        Part::JunoCassini,
        Part::JunoPresumedTo2021,
        Part::JunoPresumedLater,
        Part::Mars,
        Part::MarsPresumedTo2021,
        Part::MarsPresumedLater,
    ];

    pub fn index(self) -> usize {
        Self::ALL.iter().position(|p| *p == self).unwrap()
    }
}

/// Where the epochs of a set come from.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Epochs {
    /// A set of the archive, by its key.
    Archive(&'static str),
    /// The archive set, continued at its mean cadence through the last year
    /// of the span.
    ArchiveContinued(&'static str),
    /// This many points spread evenly over the span.
    Even(f64),
}

/// The subset a row of Table 3 belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Subset {
    Old,
    JunoCassini,
    Mars,
}

/// One row of Table 3.
#[derive(Debug, Clone, Copy)]
pub struct DataSet {
    /// 1 = Mercury ... 8 = Neptune; 0 for the "Outer" rows (Jupiter to
    /// Neptune together).
    pub planet: usize,
    pub name: &'static str,
    /// `true` for range ("R"), `false` for astrometry ("A").
    pub range: bool,
    /// First and last calendar year of the "Time Span" column, inclusive.
    pub years: (f64, f64),
    /// "Typical uncertainty / sqrt(N)": metres for range, mas for
    /// astrometry.
    pub sigma: f64,
    subset: Subset,
    epochs: Epochs,
    presumed: bool,
}

const fn set(
    planet: usize,
    name: &'static str,
    range: bool,
    years: (f64, f64),
    sigma: f64,
    epochs: Epochs,
) -> DataSet {
    DataSet {
        planet,
        name,
        range,
        years,
        sigma,
        subset: Subset::Old,
        epochs,
        presumed: false,
    }
}

const fn mars(mut s: DataSet) -> DataSet {
    s.subset = Subset::Mars;
    s
}

const fn juno_cassini(mut s: DataSet) -> DataSet {
    s.subset = Subset::JunoCassini;
    s
}

const fn presumed(mut s: DataSet) -> DataSet {
    s.presumed = true;
    s
}

use Epochs::{Archive, ArchiveContinued, Even};

/// Section 5.1: points added for the presumed Juno, Odyssey and MRO ranging.
pub const JUNO_PRESUMED_POINTS: f64 = 21.0;
pub const ODYSSEY_PRESUMED_POINTS: f64 = 16_065.0;
pub const MRO_PRESUMED_POINTS: f64 = 5_943.0;

/// Table 3, "Planetary observations assumed for fitting".
pub const TABLE_3: [DataSet; 51] = [
    set(
        1,
        "Messenger",
        false,
        (2008.0, 2009.0),
        0.5,
        Archive("flyby_msgr"),
    ),
    set(
        1,
        "Messenger",
        true,
        (2008.0, 2009.0),
        20.0,
        Archive("flyby_msgr"),
    ),
    set(
        1,
        "Messenger",
        true,
        (2011.0, 2015.0),
        0.02,
        Archive("msgr_orbit"),
    ),
    set(
        2,
        "Magellan/VLBI",
        false,
        (1990.0, 1994.0),
        0.4,
        Archive("vlbi_mgn"),
    ),
    set(
        2,
        "Cassini",
        false,
        (1998.0, 1999.0),
        3.0,
        Archive("flyby_cass"),
    ),
    set(
        2,
        "Cassini",
        true,
        (1998.0, 1999.0),
        3.0,
        Archive("flyby_cass"),
    ),
    set(
        2,
        "Venus Express/VLBI",
        false,
        (2007.0, 2013.0),
        0.3,
        Archive("vlbi_vex"),
    ),
    mars(set(
        4,
        "Mariner 9",
        true,
        (1971.0, 1972.0),
        3.0,
        Archive("mariner9"),
    )),
    mars(set(
        4,
        "Viking",
        true,
        (1976.0, 1982.0),
        0.5,
        Archive("viking"),
    )),
    set(
        4,
        "Phobos 2/VLBI",
        false,
        (1989.0, 1989.0),
        3.0,
        Archive("vlbi_pho"),
    ),
    mars(set(
        4,
        "Pathfinder",
        true,
        (1997.0, 1997.0),
        4.0,
        Archive("pathfinder"),
    )),
    mars(set(4, "MGS", true, (1999.0, 2006.0), 0.002, Archive("mgs"))),
    set(
        4,
        "MGS/VLBI",
        false,
        (2001.0, 2003.0),
        0.3,
        Archive("vlbi_mgs"),
    ),
    mars(set(
        4,
        "Odyssey",
        true,
        (2002.0, 2013.0),
        0.008,
        Archive("odyssey"),
    )),
    set(
        4,
        "Odyssey/VLBI",
        false,
        (2002.0, 2013.0),
        0.03,
        Archive("vlbi_ody"),
    ),
    mars(set(4, "MRO", true, (2006.0, 2014.0), 0.02, Archive("mro"))),
    set(
        4,
        "MRO/VLBI",
        false,
        (2006.0, 2013.0),
        0.03,
        Archive("vlbi_mro"),
    ),
    presumed(mars(set(
        4,
        "Odyssey (presumed)",
        true,
        (2014.0, 2034.0),
        0.006,
        Even(ODYSSEY_PRESUMED_POINTS),
    ))),
    presumed(mars(set(
        4,
        "MRO (presumed)",
        true,
        (2014.0, 2034.0),
        0.009,
        Even(MRO_PRESUMED_POINTS),
    ))),
    set(
        5,
        "Pioneer 10/VLBI",
        false,
        (1973.0, 1973.0),
        100.0,
        Archive("flyby_p10"),
    ),
    set(
        5,
        "Pioneer 10",
        true,
        (1973.0, 1973.0),
        4.0e6,
        Archive("flyby_p10"),
    ),
    set(
        5,
        "Pioneer 11/VLBI",
        false,
        (1974.0, 1974.0),
        30.0,
        Archive("flyby_p11"),
    ),
    set(
        5,
        "Pioneer 11",
        true,
        (1974.0, 1974.0),
        3000.0,
        Archive("flyby_p11"),
    ),
    set(
        5,
        "Voyager 1/VLBI",
        false,
        (1979.0, 1979.0),
        30.0,
        Archive("flyby_vgr1"),
    ),
    set(
        5,
        "Voyager 1",
        true,
        (1979.0, 1979.0),
        3000.0,
        Archive("flyby_vgr1"),
    ),
    set(
        5,
        "Voyager 2/VLBI",
        false,
        (1979.0, 1979.0),
        3.0,
        Archive("flyby_vgr2"),
    ),
    set(
        5,
        "Voyager 2",
        true,
        (1979.0, 1979.0),
        3000.0,
        Archive("flyby_vgr2"),
    ),
    set(
        5,
        "Ulysses/VLBI",
        false,
        (1992.0, 1992.0),
        5.0,
        Archive("flyby_uly"),
    ),
    set(
        5,
        "Ulysses",
        true,
        (1992.0, 1992.0),
        20.0,
        Archive("flyby_uly"),
    ),
    set(
        5,
        "Galileo/VLBI",
        false,
        (1996.0, 1997.0),
        2.0,
        Archive("vlbi_gll"),
    ),
    set(
        5,
        "Cassini",
        false,
        (2000.0, 2000.0),
        80.0,
        Archive("flyby_cass"),
    ),
    set(
        5,
        "Cassini",
        true,
        (2000.0, 2000.0),
        4000.0,
        Archive("flyby_cass"),
    ),
    juno_cassini(set(5, "Juno", true, (2016.0, 2017.0), 7.0, Archive("juno"))),
    presumed(juno_cassini(set(
        5,
        "Juno (presumed)",
        true,
        (2018.0, 2025.0),
        3.0,
        Even(JUNO_PRESUMED_POINTS),
    ))),
    set(
        6,
        "Pioneer 11",
        true,
        (1979.0, 1979.0),
        2.0e6,
        Archive("flyby_p11"),
    ),
    set(
        6,
        "Pioneer 11",
        false,
        (1979.0, 1979.0),
        600.0,
        Archive("flyby_p11"),
    ),
    set(
        6,
        "Voyager 1",
        false,
        (1980.0, 1980.0),
        100.0,
        Archive("flyby_vgr1"),
    ),
    set(
        6,
        "Voyager 1",
        true,
        (1980.0, 1980.0),
        50.0,
        Archive("flyby_vgr1"),
    ),
    set(
        6,
        "Voyager 2",
        false,
        (1981.0, 1981.0),
        200.0,
        Archive("flyby_vgr2"),
    ),
    set(
        6,
        "Voyager 2",
        true,
        (1981.0, 1981.0),
        100.0,
        Archive("flyby_vgr2"),
    ),
    set(
        6,
        "Cassini/VLBI",
        false,
        (2004.0, 2011.0),
        0.6,
        Archive("vlba_cassini"),
    ),
    juno_cassini(set(
        6,
        "Cassini",
        true,
        (2004.0, 2017.0),
        0.2,
        ArchiveContinued("cassini"),
    )),
    set(
        7,
        "Voyager 2",
        false,
        (1986.0, 1986.0),
        10.0,
        Archive("flyby_vgr2"),
    ),
    set(
        7,
        "Voyager 2",
        true,
        (1986.0, 1986.0),
        200.0,
        Archive("flyby_vgr2"),
    ),
    set(
        8,
        "Voyager 2",
        false,
        (1989.0, 1989.0),
        4.0,
        Archive("flyby_vgr2"),
    ),
    set(
        8,
        "Voyager 2",
        true,
        (1989.0, 1989.0),
        30.0,
        Archive("flyby_vgr2"),
    ),
    set(
        0,
        "Nikolaev Obs.",
        false,
        (1966.0, 1998.0),
        4.0,
        Archive("nikolaev"),
    ),
    set(
        0,
        "La Palma Obs.",
        false,
        (1984.0, 1998.0),
        3.0,
        Archive("la_palma"),
    ),
    set(
        0,
        "Bordeaux Obs.",
        false,
        (1985.0, 1996.0),
        10.0,
        Archive("bordeaux"),
    ),
    set(
        0,
        "Flagstaff Obs.",
        false,
        (1995.0, 2015.0),
        0.9,
        Archive("flagstaff"),
    ),
    set(
        0,
        "Table Mountain Obs.",
        false,
        (1997.0, 2013.0),
        1.0,
        Archive("table_mountain"),
    ),
];

/// One observation, or several of the same kind sharing an epoch bin.
#[derive(Debug, Clone, Copy)]
pub struct Observation {
    pub mjd: f64,
    /// 1 = Mercury ... 8 = Neptune.
    pub planet: usize,
    pub measurement: Measurement,
    /// 1-sigma uncertainty of one point: AU of one-way distance, or radians
    /// per coordinate.
    pub sigma: f64,
    /// Number of points in the bin.
    pub count: f64,
    pub part: Part,
}

/// Archive rows by set key: (planet, MJD, count, baseline angle in degrees).
type Archived = HashMap<&'static str, Vec<(usize, f64, f64, Option<f64>)>>;

fn archive() -> Archived {
    let mut map: Archived = HashMap::new();
    for line in EPOCHS_CSV.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split(',').collect();
        let entry = (
            f[1].parse().expect("planet"),
            f[2].parse().expect("MJD"),
            f[3].parse().expect("count"),
            f[4].parse().ok(),
        );
        map.entry(f[0]).or_default().push(entry);
    }
    map
}

/// Epochs of one row of Table 3: (planet, MJD, count, baseline angle).
fn epochs_of(set: &DataSet, archive: &Archived) -> Vec<(usize, f64, f64, Option<f64>)> {
    let first = year_to_mjd(set.years.0);
    let last = year_to_mjd(set.years.1 + 1.0);
    let from_archive = |key: &str| -> Vec<(usize, f64, f64, Option<f64>)> {
        archive
            .get(key)
            .unwrap_or_else(|| panic!("no archived epochs for {key}"))
            .iter()
            .filter(|e| (set.planet == 0 || e.0 == set.planet) && e.1 >= first && e.1 < last)
            .copied()
            .collect()
    };
    match set.epochs {
        Archive(key) => from_archive(key),
        ArchiveContinued(key) => {
            let mut epochs = from_archive(key);
            let n: f64 = epochs.iter().map(|e| e.2).sum();
            let (t0, t1) = (epochs[0].1, epochs[epochs.len() - 1].1);
            let spacing = (t1 - t0) / (n - 1.0);
            let mut t = t1 + spacing;
            while t < last {
                epochs.push((set.planet, t.round(), 1.0, None));
                t += spacing;
            }
            epochs
        }
        Even(n) => {
            // Bins of at least two days, each holding its share of points.
            let bins = ((last - first) / 2.0).floor().min(n);
            (0..bins as usize)
                .map(|k| {
                    let t = first + (k as f64 + 0.5) * (last - first) / bins;
                    (set.planet, t.round(), n / bins, None)
                })
                .collect()
        }
    }
}

/// Every observation of Table 3, presumed ones included.
pub fn observations() -> Vec<Observation> {
    let archive = archive();
    let mut out = Vec::new();
    for set in TABLE_3 {
        let epochs = epochs_of(&set, &archive);
        let n: f64 = epochs.iter().map(|e| e.2).sum();
        assert!(n > 0.0, "{} has no epochs", set.name);
        let sigma = if set.range {
            // Table 3 lists c x sigma(round-trip time): half of it one way.
            0.5 * set.sigma * n.sqrt() / AU_M
        } else {
            set.sigma * n.sqrt() * MAS
        };
        for (planet, mjd, count, angle) in epochs {
            let measurement = match (set.range, angle) {
                (true, _) => Measurement::Range,
                (false, Some(deg)) => Measurement::Baseline(deg.to_radians()),
                (false, None) => Measurement::Sky,
            };
            let late = mjd_to_year(mjd) >= 2022.0;
            let part = match (set.subset, set.presumed, late) {
                (Subset::Old, _, _) => Part::Old,
                (Subset::JunoCassini, false, _) => Part::JunoCassini,
                (Subset::JunoCassini, true, false) => Part::JunoPresumedTo2021,
                (Subset::JunoCassini, true, true) => Part::JunoPresumedLater,
                (Subset::Mars, false, _) => Part::Mars,
                (Subset::Mars, true, false) => Part::MarsPresumedTo2021,
                (Subset::Mars, true, true) => Part::MarsPresumedLater,
            };
            out.push(Observation {
                mjd,
                planet,
                measurement,
                sigma,
                count,
                part,
            });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    fn count(part: Part) -> f64 {
        observations()
            .iter()
            .filter(|o| o.part == part)
            .map(|o| o.count)
            .sum()
    }

    /// Section 5.1: the presumed sets have the stated numbers of points, and
    /// the archive has the 2013 counts they were scaled from.
    #[test]
    fn presumed_counts_match_section_5_1() {
        let juno = count(Part::JunoPresumedTo2021) + count(Part::JunoPresumedLater);
        assert_relative_eq!(juno, JUNO_PRESUMED_POINTS, max_relative = 1e-12);
        let mars = count(Part::MarsPresumedTo2021) + count(Part::MarsPresumedLater);
        assert_relative_eq!(
            mars,
            ODYSSEY_PRESUMED_POINTS + MRO_PRESUMED_POINTS,
            max_relative = 1e-9
        );
        let archive = archive();
        let in_2013 = |key: &str| -> f64 {
            archive[key]
                .iter()
                .filter(|e| (2013.0..2014.0).contains(&mjd_to_year(e.1)))
                .map(|e| e.2)
                .sum()
        };
        assert_relative_eq!(
            in_2013("odyssey") * 21.0,
            ODYSSEY_PRESUMED_POINTS,
            max_relative = 0.01
        );
        assert_relative_eq!(
            in_2013("mro") * 21.0,
            MRO_PRESUMED_POINTS,
            max_relative = 0.01
        );
    }

    /// Every set carries the collective weight of Table 3: the sum of
    /// `count / sigma^2` over a range set is `(2 / sigma_table)^2`.
    #[test]
    fn sets_carry_the_tabulated_weight() {
        let obs = observations();
        let cassini: f64 = obs
            .iter()
            .filter(|o| o.planet == 6 && o.part == Part::JunoCassini)
            .map(|o| o.count / (o.sigma * AU_M).powi(2))
            .sum();
        assert_relative_eq!(cassini, (2.0_f64 / 0.2).powi(2), max_relative = 1e-9);
        // Published Juno: four points, 2016-2017.
        let juno: Vec<&Observation> = obs
            .iter()
            .filter(|o| o.planet == 5 && o.part == Part::JunoCassini)
            .collect();
        assert_eq!(juno.iter().map(|o| o.count).sum::<f64>(), 4.0);
        // The nominal case has ten of the presumed Juno points.
        assert_relative_eq!(count(Part::JunoPresumedTo2021), 10.0, max_relative = 1e-12);
    }
}
