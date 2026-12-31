//! Archived results of paper-crate computations too slow to rerun on every
//! `make anim-data` (`crates/p9-anim-data/data/<crate>/*.json`).
//!
//! Each archive file is `{"provenance": {...}, "result": {...}}`. The
//! provenance records the generator command, the git commits of the
//! repository and of the paper crate, the seeds and sizes, the threads and
//! the wall time. The result holds the crate's raw output (counts, orbits,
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
    /// (the file's text): exactly, or with `P9_ANIM_ARCHIVE_WRITE=1` write
    /// it as the new archive with fresh provenance.
    pub fn check_or_write(spec: Spec, archived: &str, compute: impl FnOnce() -> Value) {
        let start = Instant::now();
        let fresh = compute();
        let wall_s = start.elapsed().as_secs_f64();
        let cpus = std::thread::available_parallelism().map_or(1, |n| n.get());
        eprintln!("{}: recomputed in {wall_s:.1} s on {cpus} CPUs", spec.file);
        if std::env::var_os(WRITE_VAR).is_none() {
            let stored: Value = serde_json::from_str(archived).expect("archive parses");
            assert!(
                stored["result"] == fresh,
                "{}/{} differs from a fresh run; rerun with {WRITE_VAR}=1 to rewrite it",
                spec.paper_crate,
                spec.file
            );
            return;
        }
        // Pathspec from the repository root (git runs in this crate's dir).
        let crate_path = format!(":(top)crates/{}", spec.paper_crate);
        let provenance = json!({
            "generator": format!(
                "{WRITE_VAR}=1 taskset -c 0-3 cargo test -p p9-anim-data --release -- --ignored --exact {}",
                spec.test
            ),
            "repo_commit": git(&["rev-parse", "HEAD"]),
            "crate_commit": git(&["log", "-1", "--format=%H", "--", &crate_path]),
            "crate_dirty": !git(&["status", "--porcelain", "--", &crate_path]).is_empty(),
            "inputs": spec.inputs,
            "threads": match spec.crate_pool_threads {
                Some(n) => json!({"crate_pool": n, "cpus": cpus}),
                None => json!({"rayon_global_pool": cpus, "cpus": cpus}),
            },
            "wall_time_s": (wall_s * 10.0).round() / 10.0,
        });
        let text = format!(
            "{{\n\"provenance\": {},\n\"result\": {}\n}}\n",
            serde_json::to_string_pretty(&provenance).expect("provenance serialises"),
            serde_json::to_string(&fresh).expect("result serialises")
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
