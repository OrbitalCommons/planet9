use p9_core::coords::healpix::{ang2pix_ring, npix};
use p9_core::data::lsst_coverage::CoverageMap;
use p9_search_hull::surveys::lsst_to_date_survey;
use serde_json::{Value, json};
use std::{collections::BTreeSet, path::Path};
const REPORT: &str = include_str!("../../../../reports/rubin-watch/2026-07-23-first-90d-search.md");
fn archived_integer(key: &str) -> u64 {
    REPORT
        .lines()
        .find_map(|line| line.strip_prefix(&format!("{key}: ")))
        .unwrap()
        .parse()
        .unwrap()
}
// Area-weighted centroids of the archived nside-8 linker tiles, evaluated
// through the canonical forward pixel map on a half-degree sky mesh.
fn tile_centre(tile: usize) -> [f64; 2] {
    let mut v = [0.0_f64; 3];
    for ra in 0..720 {
        for dec in 0..360 {
            let ra = ra as f64 / 2.0 + 0.25;
            let dec = dec as f64 / 2.0 - 89.75;
            if ang2pix_ring(8, ra, dec) != tile {
                continue;
            }
            let (r, d) = (ra.to_radians(), dec.to_radians());
            let weight = d.cos();
            v[0] += weight * d.cos() * r.cos();
            v[1] += weight * d.cos() * r.sin();
            v[2] += weight * d.sin();
        }
    }
    [
        v[1].atan2(v[0]).to_degrees().rem_euclid(360.0),
        v[2].atan2(v[0].hypot(v[1])).to_degrees(),
    ]
}

pub fn export() -> Value {
    let path = Path::new("rubin_watch/lsst_coverage.json");
    let map = CoverageMap::load(path).expect("Rubin coverage map");
    let raw: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let covered: BTreeSet<usize> = map
        .bands
        .values()
        .flat_map(|b| b.pixels.iter().copied())
        .collect();
    let survey = lsst_to_date_survey(path).expect("linkable Rubin coverage");
    let linked: BTreeSet<usize> = survey
        .depth_map
        .unwrap()
        .depth
        .iter()
        .enumerate()
        .filter(|(_, d)| **d > 0.0)
        .map(|(p, _)| p)
        .collect();
    let mut sky = Vec::new();
    for ra in (0..360).step_by(2) {
        for dec in (-88..90).step_by(2) {
            let pixel = ang2pix_ring(map.nside, ra as f64, dec as f64);
            if covered.contains(&pixel) {
                sky.push(json!({"ra_deg":ra,"dec_deg":dec,"linkable":linked.contains(&pixel)}));
            }
        }
    }
    let efficiencies: Vec<Value> = REPORT.lines().filter(|s|s.starts_with("| 0")).map(|s| {
        let cells: Vec<&str> = s.split('|').map(str::trim).collect();
        let fraction = cells[5].split_whitespace().next().unwrap();
        let (n,d) = fraction.split_once('/').unwrap();
        let recovered: u64=n.parse().unwrap(); let injected: u64=d.parse().unwrap();
        let centre = tile_centre(cells[1].parse().unwrap());
        json!({"ra_deg":centre[0],"dec_deg":centre[1],"tile":cells[1],"recovered":recovered,"injected":injected,"efficiency":recovered as f64/injected as f64})
    }).collect();
    assert_eq!(efficiencies.len(), 3, "archived calibration table changed");
    let known_report =
        include_str!("../../../../reports/rubin-watch/2026-07-19-lsst-transfer-spike.md");
    let ra: f64 = known_report
        .split("RA ")
        .nth(1)
        .unwrap()
        .split('°')
        .next()
        .unwrap()
        .parse()
        .unwrap();
    let dec: f64 = known_report
        .split("Dec ")
        .nth(1)
        .unwrap()
        .split('°')
        .next()
        .unwrap()
        .replace('−', "-")
        .parse()
        .unwrap();
    json!({"alerts":raw["n_input_records"],"visits":map.n_reconstructed_visits,
        "covered_deg2":covered.len() as f64 * 4.0*std::f64::consts::PI*(180.0/std::f64::consts::PI).powi(2)/npix(map.nside) as f64,
        "linkable_pixels":linked.len(),"sky":sky,"first_night":map.first_night,"last_night":map.last_night,
        "archived":{"detections":archived_integer("rows_landed"),"nights":archived_integer("nights"),"tiles":archived_integer("tiles"),"candidates":archived_integer("candidates"),"efficiencies":efficiencies,
            "source":"reports/rubin-watch/2026-07-23-first-90d-search.md","rerun":false,
            "linked_tracklets":Value::Null, "known_ra_deg":ra,"known_dec_deg":dec,
            "known_object":"2014 JW80", "known_source":"reports/rubin-watch/2026-07-19-lsst-transfer-spike.md"}})
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn injection_tile_centroids_stay_inside_the_archived_tiles() {
        for tile in [494, 381, 349] {
            let [ra, dec] = tile_centre(tile);
            assert_eq!(ang2pix_ring(8, ra, dec), tile);
        }
    }
}
