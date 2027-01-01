//! Regenerate the compact half-day DE421 Earth/Saturn state grid.
//! Reads the existing kernel cache only; never downloads.
use starfield::{data::get_cache_dir, planetlib::Body, time::Timescale, Loader};
use std::io::{self, Write};
fn main() {
    let path = get_cache_dir().join("de421.bsp");
    let mut ephemeris = Loader::new()
        .load_ephemeris(&path)
        .expect("cached DE421 kernel required");
    let ts = Timescale::default();
    let t0 = ts.utc((2006, 1, 1)).tdb();
    let t1 = ts.utc((2018, 1, 1)).tdb();
    let mut out = io::BufWriter::new(io::stdout().lock());
    writeln!(out, "jd_tdb,ex,ey,ez,evx,evy,evz,sx,sy,sz,svx,svy,svz").unwrap();
    for k in 0..=((t1 - t0) / 0.5).ceil() as usize {
        let jd = t0 + 0.5 * k as f64;
        let t = ts.tdb_jd(jd);
        let e = ephemeris.ecliptic_state(Body::Earth, &t).unwrap();
        let s = ephemeris.ecliptic_state(Body::Saturn, &t).unwrap();
        let epos = e.position.to_vector3();
        let evel = e.velocity.to_vector3();
        let spos = s.position.to_vector3();
        let svel = s.velocity.to_vector3();
        writeln!(
            out,
            "{jd},{},{},{},{},{},{},{},{},{},{},{},{}",
            epos.x,
            epos.y,
            epos.z,
            evel.x,
            evel.y,
            evel.z,
            spos.x,
            spos.y,
            spos.z,
            svel.x,
            svel.y,
            svel.z
        )
        .unwrap();
    }
}
