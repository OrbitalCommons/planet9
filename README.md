# Planet 9

Research and analysis related to the hypothesized Planet Nine in the outer Solar System.

## Background

Planet Nine is a hypothetical large planet in the far outer Solar System, proposed to explain the unusual clustering of orbits for a group of extreme trans-Neptunian objects (ETNOs). The hypothesis was put forward by Michael E. Brown and Konstantin Batygin at Caltech in 2016.

## Key Researcher

- **Michael E. Brown** — Caltech
  - Website: https://mikebrown.caltech.edu/
  - ORCID: [0000-0002-8255-0545](https://orcid.org/0000-0002-8255-0545)

## Workspace

`crates/` is a Cargo workspace with one crate per paper plus shared code
(`p9-core`) and tools (survey, search hull, viability, Rubin watch, film
data). The 2026-12-31 inventory is **119 paper crates**, with **119 papers**
in the film ledger and **421 clips** in the expanded manifest. These are source
counts, not a claim that the latest upload contains them; see the
[computed inventory](reports/film-inventory-2026-12-31.md).
Run `make` at the top level for the build directions:

- `make check` runs `cargo fmt --check`, clippy (`--workspace --all-targets
  -D warnings`, currently clean) and the release test suite.
- `make test`, `make fmt` and `make clippy` run those steps singly.
- `make anim-data` regenerates `animations/data/anim.json`, every number the
  film shows; `make film` renders the film. Both delegate to
  `animations/Makefile`, which builds into a per-worktree
  `CARGO_TARGET_DIR` (`~/.cache/p9-target-<worktree>`) so worktrees do not
  overwrite each other's `p9-anim-data` binary. See
  [animations/README.md](animations/README.md).

## Live data watch

- `paper_watch/` — arXiv literature watch ledger and findings. A nightly
  agent follows [PAPER_SEARCH.md](PAPER_SEARCH.md): it flags new papers as
  "Planet Nine paper watch" issues, then implements the oldest flagged paper
  that has no crate yet, one draft pull request per paper. The current
  ledger is on the `meawoppl/paper-watch-ledger` branch.
- `rubin_watch/` — operational census and coverage ledgers for Rubin/LSST
  alerts and MPC publishing: discovery ingestion, coverage tracking, broker
  intake and a slow-mover search, with run reports in
  `reports/rubin-watch/`. Start at
  [rubin_watch/README.md](rubin_watch/README.md).
- `reports/space-telescope/` — where a space telescope should image
  for Planet Nine: three regions, visit lengths, cadence and calendar. Start
  at [reports/space-telescope/STRATEGY.md](reports/space-telescope/STRATEGY.md).
