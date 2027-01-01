# Planet 9

## Project Overview

Research and analysis related to the Planet Nine hypothesis.

## Key References

- Michael E. Brown (Caltech): https://mikebrown.caltech.edu/
- ORCID: https://orcid.org/0000-0002-8255-0545

## Code reuse & imports

When shared code lives in `p9-core`, call it directly — do not hide it behind
indirection in the consuming crate:

- **No alias / rename wrapper functions.** Don't wrap a core (or other-crate)
  function in a same-signature local function just to rename it or to "avoid
  naming core" (e.g. `pub fn holman_payne_orbit() -> P9Params { brown_batygin_orbit() }`).
  Call the canonical function directly at every site. A wrapper is only
  acceptable if it genuinely adds behavior (binds crate-specific arguments,
  changes units, etc.) — not if its body is a bare forwarding call.
- **No import-forwarding / re-export routers.** Don't add `pub use other::item;`
  (or a thin module that only re-exports) solely to keep old call paths working
  after code moves into core. Repoint each call site to the item's canonical
  location instead.
- **Import symbols; don't fully-qualify at the call site.** Bring a symbol into
  scope with `use p9_core::module::thing;` and call it unqualified (`thing()`),
  rather than writing `p9_core::module::thing()` inline at the call site.

## Manim film (`animations/`)

- Spec: `animations/STYLE.md`. Python draws, Rust computes: every number a scene
  shows comes from `crates/p9-anim-data` (`papers/<crate_with_underscores>.rs`,
  `preface/<file>.rs` including `finale.rs`, `synthesis/<file>.rs`) via
  `animations/data/anim.json`. The space-strategy finale scenes also read
  `figures/space_strategy.json` from `p9-space-strategy`.
- Use a per-worktree `CARGO_TARGET_DIR` when regenerating `anim.json`; a shared
  one lets worktrees overwrite each other's `p9-anim-data` binary silently.
  `make anim-data` (or `make -C animations data`) sets one for you.
- `make` at the repo root lists the workspace targets (`check`, `test`, `fmt`,
  `clippy`, `anim-data`, `film`); `make clippy` runs with `-D warnings` and
  passes. The film's Python tests run with
  `PYTHONPATH=animations ~/.cache/p9-manim-env/bin/python3 -m unittest discover -s animations/tests`
  (unittest, not pytest; the interpreter needs manim and PyYAML).
- Full renders are long; elapsed time depends on the manifest, host and cache.
  Under the Agent Portal, `assembler.py` and `soundtrack.py` show progress as a
  live bar (`agent-portal progress --id p9-film`); elsewhere they skip it. Run
  them in the background and let the bar and the `[k/n] ok:` log lines report
  progress instead of polling.
- For YouTube, `make film Q=h`, `make sound Q=h`, then `make youtube Q=h`
  writes captions, description, title, tags and thumbnail to
  `animations/out/youtube/` (see `animations/README.md`).
- Check scenes with `animations/tools/contact_sheet.py` (`python3`, wrapped in
  `timeout`), and look at every frame.
- Shared plotting/layout helpers live in `animations/p9_manim/`; reuse them
  rather than copying a helper into a scene file.
