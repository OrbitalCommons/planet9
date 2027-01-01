//! Archived results of paper-crate computations too slow to rerun on every
//! `make anim-data` (`crates/p9-anim-data/data/<crate>/*.json`).
//!
//! Each archive file is `{"provenance": {...}, "result": {...}}`. The
//! provenance records the generator command (without CPU pinning, which does
//! not change the result), the git commits of the
//! repository and of the paper crate, the seeds and sizes, the threads, the
//! wall time and (in archives written since it was added) a 64-bit FNV-1a
//! checksum of the `result` line. The result holds the crate's raw output (counts, orbits,
//! chain widths); the export derives every ratio and published comparison
//! from it live, as it would from a fresh run.
//!
//! Each archiving export has an `#[ignore]`d test that reruns the crate and
//! compares the result with the archive; with `P9_ANIM_ARCHIVE_WRITE=1` it
//! rewrites the archive instead.

use serde::de::DeserializeOwned;
use serde_json::Value;

/// The `result` of an archive file, deserialised.
pub fn result<T: DeserializeOwned>(text: &str) -> T {
    let mut file: Value = serde_json::from_str(text).expect("archive parses");
    serde_json::from_value(file["result"].take()).expect("archive result has the expected shape")
}

#[cfg(test)]
pub mod regenerate {
    use std::path::PathBuf;
    use std::process::Command;
    use std::time::Instant;

    use serde_json::{Value, json};

    /// Environment variable that makes the regeneration tests rewrite their
    /// archives rather than compare with them.
    const WRITE_VAR: &str = "P9_ANIM_ARCHIVE_WRITE";

    /// What an archive was computed from.
    pub struct Spec<'a> {
        /// Paper crate directory name, e.g. `p9-2026-flyby-survival`.
        pub paper_crate: &'a str,
        /// File name under `data/<paper_crate>/`.
        pub file: &'a str,
        /// Full test path of the regeneration test (for the command).
        pub test: &'a str,
        /// Seeds, sizes and other inputs of the run.
        pub inputs: Value,
        /// Rayon pool used by the crate: `None` for the global pool (one
        /// thread per available CPU), `Some(n)` for a crate-owned pool of n.
        pub crate_pool_threads: Option<usize>,
        /// Largest difference allowed between an archived and a recomputed
        /// integer (a count); 0 compares exactly. Non-integers always
        /// compare exactly.
        pub count_tolerance: u64,
    }

    /// Whether `a` and `b` have the same shape and values, integers allowed
    /// to differ by `tol`.
    fn agrees(a: &Value, b: &Value, tol: u64) -> bool {
        match (a, b) {
            (Value::Number(x), Value::Number(y)) => match (x.as_u64(), y.as_u64()) {
                (Some(x), Some(y)) => x.abs_diff(y) <= tol,
                _ => x == y,
            },
            (Value::Array(x), Value::Array(y)) => {
                x.len() == y.len() && x.iter().zip(y).all(|(x, y)| agrees(x, y, tol))
            }
            (Value::Object(x), Value::Object(y)) => {
                x.len() == y.len()
                    && x.iter()
                        .all(|(k, v)| y.get(k).is_some_and(|w| agrees(v, w, tol)))
            }
            _ => a == b,
        }
    }

    /// 64-bit FNV-1a hash: the checksum of an archive's `result` line as
    /// written (compact JSON), recorded in its provenance.
    fn fnv1a64(bytes: &[u8]) -> u64 {
        bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| {
            (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
        })
    }

    /// The command that regenerates the archive written by `test`.
    fn generator(test: &str) -> String {
        format!("{WRITE_VAR}=1 cargo test -p p9-anim-data --release -- --ignored --exact {test}")
    }

    /// The `result` line of an archive file as written: the compact JSON
    /// after `"result": ` on its own line.
    fn result_line(text: &str) -> Option<&str> {
        text.lines().find_map(|l| l.strip_prefix("\"result\": "))
    }

    /// Every archive that records a checksum matches its stored result line,
    /// and its generator is the command the writer emits for its own test.
    #[test]
    fn archive_checksums_and_generators() {
        let data: PathBuf = [env!("CARGO_MANIFEST_DIR"), "data"].iter().collect();
        let mut checked = 0;
        for dir in std::fs::read_dir(&data).expect("data dir") {
            for file in std::fs::read_dir(dir.expect("entry").path()).expect("crate dir") {
                let path = file.expect("entry").path();
                if path.extension().is_none_or(|e| e != "json") {
                    continue;
                }
                let text = std::fs::read_to_string(&path).expect("archive reads");
                let stored: Value = serde_json::from_str(&text).expect("archive parses");
                let Some(sum) = stored["provenance"]["result_fnv1a64"].as_str() else {
                    continue;
                };
                let line = result_line(&text).expect("result on its own line");
                assert_eq!(
                    format!("{:016x}", fnv1a64(line.as_bytes())),
                    sum,
                    "{} result checksum",
                    path.display()
                );
                let generator_field = stored["provenance"]["generator"]
                    .as_str()
                    .expect("generator");
                let test = generator_field
                    .rsplit(' ')
                    .next()
                    .expect("generator names its test");
                assert_eq!(
                    generator_field,
                    generator(test),
                    "{} generator",
                    path.display()
                );
                checked += 1;
            }
        }
        assert!(checked > 0, "no checksummed archives found");
    }

    fn git(args: &[&str]) -> String {
        Command::new("git")
            .args(args)
            .current_dir(env!("CARGO_MANIFEST_DIR"))
            .output()
            .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
            .unwrap_or_default()
    }

    /// Rerun `compute`, then compare its result with the archive `archived`
    /// (the file's text), to `spec.count_tolerance`; or, with
    /// `P9_ANIM_ARCHIVE_WRITE=1`, write it as the new archive with fresh
    /// provenance.
    pub fn check_or_write(spec: Spec, archived: &str, compute: impl FnOnce() -> Value) {
        let start = Instant::now();
        let fresh = compute();
        let wall_s = start.elapsed().as_secs_f64();
        let cpus = std::thread::available_parallelism().map_or(1, |n| n.get());
        eprintln!("{}: recomputed in {wall_s:.1} s on {cpus} CPUs", spec.file);
        if std::env::var_os(WRITE_VAR).is_none() {
            let stored: Value = serde_json::from_str(archived).expect("archive parses");
            assert!(
                agrees(&stored["result"], &fresh, spec.count_tolerance),
                "{}/{} differs from a fresh run (count tolerance {}); rerun with \
                 {WRITE_VAR}=1 to rewrite it\nfresh: {fresh}",
                spec.paper_crate,
                spec.file,
                spec.count_tolerance
            );
            return;
        }
        // Pathspec from the repository root (git runs in this crate's dir).
        let crate_path = format!(":(top)crates/{}", spec.paper_crate);
        let result_text = serde_json::to_string(&fresh).expect("result serialises");
        let provenance = json!({
            // No CPU pinning in the command: it does not change the result,
            // and the threads actually used are recorded under "threads".
            "generator": generator(spec.test),
            "repo_commit": git(&["rev-parse", "HEAD"]),
            "crate_commit": git(&["log", "-1", "--format=%H", "--", &crate_path]),
            "crate_dirty": !git(&["status", "--porcelain", "--", &crate_path]).is_empty(),
            "inputs": spec.inputs,
            "threads": match spec.crate_pool_threads {
                Some(n) => json!({"crate_pool": n, "cpus": cpus}),
                None => json!({"rayon_global_pool": cpus, "cpus": cpus}),
            },
            "wall_time_s": (wall_s * 10.0).round() / 10.0,
            "result_fnv1a64": format!("{:016x}", fnv1a64(result_text.as_bytes())),
        });
        let text = format!(
            "{{\n\"provenance\": {},\n\"result\": {result_text}\n}}\n",
            serde_json::to_string_pretty(&provenance).expect("provenance serialises"),
        );
        let path: PathBuf = [
            env!("CARGO_MANIFEST_DIR"),
            "data",
            spec.paper_crate,
            spec.file,
        ]
        .iter()
        .collect();
        std::fs::create_dir_all(path.parent().expect("archive directory")).expect("mkdir");
        std::fs::write(&path, text).expect("archive written");
        eprintln!("wrote {}", path.display());
    }
}
