//! Headline reproduction of Volk & Malhotra (2022), arXiv:2208.02248.
//!
//! The paper judges each object by eye, from maps of a against psi. Here clones
//! spread over 3 sigma in a start at the observed psi, and an object counts as
//! possibly resonant if a clone stays locked to Neptune.

use p9_2022_resonance_landscape::integrate::{neptune_longitude_deg, planets_at, survey};
use p9_2022_resonance_landscape::phase::{PhaseHistory, Resonance};
use p9_2022_resonance_landscape::sample::{Published, Tno, TABLE_1};

fn objects(names: &[&str]) -> Vec<Tno> {
    TABLE_1
        .iter()
        .filter(|t| names.contains(&t.name))
        .copied()
        .collect()
}

/// Resonances held by at least one clone, for each object.
fn held(sample: &[Tno], clones: usize, cycles: usize) -> Vec<(Tno, Vec<Resonance>)> {
    survey(sample, 3.0, clones, cycles)
        .into_iter()
        .zip(sample)
        .map(|(found, tno)| (*tno, found.into_iter().filter_map(|c| c.1).collect()))
        .collect()
}

#[test]
fn table_1_is_self_consistent() {
    assert_eq!(TABLE_1.len(), 23);
    for t in TABLE_1 {
        assert!(t.q > 38.0 && t.a > 150.0, "{}", t.name);
        // e is given to 1e-4, or 0.03 AU in q at 680 AU. 2016 SA59 is misprinted:
        // its a and e give q = 37.83 AU, not 39.09, and would fail the q cut. The
        // integrations use q.
        if t.name == "2016 SA59" {
            continue;
        }
        assert!((t.a * (1.0 - t.e) - t.q).abs() < 0.04, "{}", t.name);
    }
}

#[test]
fn neptune_phase_matches_table_1() {
    // psi is computed here from the DE440 planets carried to each perihelion
    // date, independently of the table. 1.5 deg allows for the short-period
    // wobble of Neptune's osculating longitude.
    for t in TABLE_1 {
        let psi = t.varpi_deg() - neptune_longitude_deg(&planets_at(t.t_peri_jd));
        let off = (psi - t.psi_deg + 180.0).rem_euclid(360.0) - 180.0;
        assert!(off.abs() < 1.5, "{}: {off}", t.name);
    }
}

#[test]
fn detector_tells_libration_from_circulation() {
    let run = |ratio: f64, amplitude: f64| {
        let mut h = PhaseHistory::default();
        let mut last = 0.0;
        for i in 0..=400 {
            let wobble = amplitude * (i as f64 * 0.1).sin();
            let psi: f64 = 200.0 + wobble - 360.0 * ratio * i as f64;
            h.record(psi.rem_euclid(360.0), (last - psi) / 360.0);
            last = psi;
        }
        h.resonance(100)
    };
    assert_eq!(run(20.0, 60.0), Some(Resonance { n: 20, k: 1 }));
    assert_eq!(run(20.5, 30.0), Some(Resonance { n: 41, k: 2 }));
    assert_eq!(run(61.0 / 3.0, 20.0), Some(Resonance { n: 61, k: 3 }));
    assert_eq!(run(20.13, 10.0), None);
    assert_eq!(run(20.0, 179.0), None);
}

fn is_in(found: &[Resonance], n: u32, k: u32) -> bool {
    found.contains(&Resonance { n, k })
}

#[test]
fn named_resonances_reduced() {
    // 100 cycles instead of the paper's 1000, and 13 clones instead of 61.
    let found = held(&objects(&["474640", "148209"]), 13, 100);
    assert!(is_in(&found[0].1, 36, 1), "474640: {:?}", found[0].1);
    assert!(is_in(&found[1].1, 20, 1), "148209: {:?}", found[1].1);
}

#[test]
fn ruled_out_and_unaffected_objects_reduced() {
    // Clones that hold no resonance for 100 cycles cannot hold one for 1000.
    // 505478, 2012 VP113 and 2015 KG163 need longer to shed theirs, so they
    // are checked only in the full survey.
    let names = ["Sedna", "2015 RX245", "2016 SD106", "506479", "496315"];
    for (tno, found) in held(&objects(&names), 13, 100) {
        assert!(found.is_empty(), "{}: {found:?}", tno.name);
    }
}

#[test]
#[ignore = "paper-scale survey: about 35 CPU-minutes"]
fn full_survey_matches_the_published_classes() {
    let found = held(&TABLE_1, 61, 1000);
    for (tno, resonances) in &found {
        match tno.published {
            Published::Resonant => assert!(!resonances.is_empty(), "{}", tno.name),
            Published::NonResonant | Published::Unaffected => {
                assert!(resonances.is_empty(), "{}: {resonances:?}", tno.name)
            }
            // 2013 RA109 keeps one clone of 61, at the edge of 61:1.
            Published::Scattering => assert!(resonances.len() <= 1, "{}", tno.name),
        }
        match tno.name {
            "148209" => assert!(is_in(resonances, 20, 1)),
            "474640" => assert!(is_in(resonances, 36, 1)),
            _ => {}
        }
    }
    let count = |class| TABLE_1.iter().filter(|t| t.published == class).count();
    assert_eq!(count(Published::NonResonant), 5);
    assert_eq!(count(Published::Unaffected), 3);
}
