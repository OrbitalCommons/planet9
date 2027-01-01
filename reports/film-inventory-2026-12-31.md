# Film source inventory — 2026-12-31

The source tree contains **119 paper/analysis crates**, **119 film ledger
papers**, and **421 clips** in the expanded manifest. This does not describe
the contents or duration of an older rendered film or upload.

| Act | Papers |
| --- | ---: |
| I | 20 |
| II | 35 |
| III | 20 |
| IV | 26 |
| V | 18 |

The 421 clips comprise 357 paper beats (119 × Claim/Scene/Adds), 21 preface
entries, 17 Learn cards, 10 act cards/recaps, three trends, five synthesis
scenes, five finale scenes, and three framing clips (`HowWeReproduce`,
`Scorecard`, `Credits`). The 21 preface entries include opening/framing
material placed in that manifest group; they are not 21 physics lessons.

The resolved ledger tally, computed from a fresh `anim.json` with the
Scorecard's own `acts.tally(ledger.entries())`, is **38 match (within) /
29 differ (outside) / 52 uncompared** over 119 entries (after the round-14
conversions and the Oort time-footprint correction; previously 38/30/51 on
main at 081b4ad):
`PYTHONPATH=animations ~/.cache/p9-manim-env/bin/python3 -c "from p9_manim import acts, ledger; print(acts.tally(ledger.entries()))"`.
The Cowan flux trace moved one former miss to context-only: it compared a
smaller blackbody with measured Neptune emission scaled to Planet Nine.
The Round 10 follow-ups also corrected the stellar-envelope normalization and
AKARI endpoint, and separated the IRAS/New Horizons model comparisons.
A crate's presence is not a successful reproduction: context-only comparisons
and documented misses remain visible. The tally uses generated `anim.json`,
so regenerate it before repeating the check on a changed source tree.

Every paper crate has a film entry. The five deepened crates added last
(`p9-2023-uranus-ranging`, `p9-2025-oort-structures`, `p9-2026-earth-class`,
`p9-2026-flyby-survival`, `p9-2026-orbit-disruption`) export reduced-scale
runs, except `p9-2026-flyby-survival`, which exports the crate's full
1,050,040-flyby headline run (stars sampled as in the first author's code);
`p9-2026-earth-class` is graded on an archived 4.5 Gyr PX2 #7 run
(56 particles), too long for `make anim-data` to repeat. Their slow runs (MCMC, flyby ensembles, N-body
models) are archived with provenance under `crates/p9-anim-data/data/<crate>/`
and checked against a rerun by an ignored test per crate, so `make anim-data`
reads them rather than recomputing. `p9-2020-secular-octupole` likewise reads
an archived 1 Myr S1 run (`crates/p9-anim-data/data/p9-2020-secular-octupole/`).

Run from the repository root after `make anim-data`:

```sh
PYTHONPATH=animations ~/.cache/p9-manim-env/bin/python3 - <<'PYCODE'
from collections import Counter
from pathlib import Path
from p9_manim import ledger, manifest
crates = {p.parent.name for p in Path("crates").glob("p9-[12][0-9][0-9][0-9]-*/Cargo.toml")}
entries = [p.stem for p in Path("animations/ledger").glob("*.yaml")]
order = manifest.running_order()
tally = Counter()
for name in entries:
    comparison = ledger.agreement(ledger.entry(name))
    tally["uncompared" if comparison is None else "match" if comparison[1] else "differ"] += 1
print("paper crates", len(crates), "ledger", len(entries), "clips", len(order))
print("acts", {a["act"]: len(a["papers"]) for a in manifest.acts()})
print("preface entries", len(manifest.groups()["preface"]))
print("Learn cards", sum(e["scene"].startswith("Learn_") for e in order))
print("tally", dict(tally))
print("not in film", sorted(crates - set(entries)))
PYCODE
```

The prose audit covered root and animation READMEs, AGENTS, STYLE, LITERATURE_GAPS,
PAPER_SEARCH, review-article source, and reports. The original 76-entry
ledger audit is retained as a dated historical record, with a current-scope
note. The literature-gap survey likewise retains its historical 21-crate
scope. Scientific numbers such as 76 AU and observation counts are unchanged.
No current 290/292-clip claim remained in those sources. The review article
now explicitly describes selected coverage instead of equating the workspace
crate count with papers covered or successfully reproduced.

No rendered output, chapter timing, or YouTube package was regenerated.
A current runtime requires a complete render and measurement of this manifest;
old render times are not extrapolated into a new duration.
