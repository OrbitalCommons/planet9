# Film source inventory — 2026-12-31

The source tree contains **119 paper/analysis crates**, **114 film ledger
papers**, and **406 clips** in the expanded manifest. This does not describe
the contents or duration of an older rendered film or upload.

| Act | Papers |
| --- | ---: |
| I | 20 |
| II | 32 |
| III | 19 |
| IV | 26 |
| V | 17 |

The 406 clips comprise 342 paper beats (114 × Claim/Scene/Adds), 21 preface
entries, 17 Learn cards, 10 act cards/recaps, three trends, five synthesis
scenes, five finale scenes, and three framing clips (`HowWeReproduce`,
`Scorecard`, `Credits`). The 21 preface entries include opening/framing
material placed in that manifest group; they are not 21 physics lessons.

The resolved ledger tally is **44 match / 35 differ / 35 uncompared**.
The Cowan flux trace moved one former miss to context-only: it compared a
smaller blackbody with measured Neptune emission scaled to Planet Nine.
The Round 10 follow-ups also corrected the stellar-envelope normalization and
AKARI endpoint, and separated the IRAS/New Horizons model comparisons.
A crate's presence is not a successful reproduction: context-only comparisons
and documented misses remain visible. The tally uses generated `anim.json`,
so regenerate it before repeating the check on a changed source tree.

Five paper crates have no film entry: `p9-2023-uranus-ranging`,
`p9-2025-oort-structures`, `p9-2026-earth-class`, `p9-2026-flyby-survival`, and
`p9-2026-orbit-disruption`.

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
