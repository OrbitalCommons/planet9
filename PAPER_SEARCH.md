# Planet Nine paper-watch runbook (for the cron agent)

You are an automated agent run on a schedule. You have TWO jobs, in this order:

- **Part A — flag.** Find **new** Planet Nine / distant-perturber papers on
  arXiv that this repo has not yet recorded, and open one GitHub issue listing
  them.
- **Part B — implement.** Spend the rest of your time slot implementing the
  **oldest** flagged paper that has no reproduction crate yet, and leave it in
  a state the next run can pick up.

Do not refactor unrelated code and do not do anything else. Follow the steps
**exactly and in order**.

Today's date is given to you in your context as `currentDate` (format
`YYYY-MM-DD`). Call it `$TODAY`. Use it verbatim where the steps say `$TODAY`.

The repo root is `/home/meawoppl/repos/planet9`. Call it `$ROOT`. Never change
the branch checked out in `$ROOT` itself: all your work happens in git
worktrees under `$ROOT/.worktrees/`.

---

## Your time slot

The slot is **30 minutes** unless the prompt that started you gives another
number. Call it `$SLOT`. Every run starts fresh with no memory of earlier runs,
and a run that hits the limit is killed without warning, so:

- First command of the run: `date +%s > /tmp/pw_start`
- Minutes used so far: `echo $(( ($(date +%s) - $(cat /tmp/pw_start)) / 60 ))`.
  Check it before every step of Part B.
- Part A must be finished within 10 minutes. If it is not, finish it anyway and
  skip Part B this run.
- **`$SLOT − 5` minutes is the hard stop for new work.** At that point run the
  checkpoint (Step B6) and print the summary, whatever state the code is in.
- Unpushed work is lost work. Push at every checkpoint.

---

## Output contract (what "done" means)

By the end of a run you must have:

1. Appended every arXiv ID you evaluated this run to the ledger and pushed it
   (Step A5), so the next run never re-reports them.
2. IF and only if you found ≥1 genuinely-new relevant paper: created
   `paper_watch/findings-$TODAY.md` and opened one GitHub issue (Steps A6–A7).
3. Worked on at most ONE paper from the queue (Part B) and pushed whatever you
   produced, with its pull request's **Status** section saying what is done and
   what is next.
4. Printed a one-line summary:
   `paper-watch $TODAY: N new, M evaluated; implement: <crate or none> — <state>`

If you found zero new papers: do NOT create a findings file, do NOT open an
issue. If the queue is empty: Part B does nothing. Silence is success.

---

# Part A — flag new papers

## Step A0 — Load the tools you need

The web tool may be deferred. Before using it, run:

```
ToolSearch  with query:  select:WebFetch
```

You will use `WebFetch` (NOT `curl` — raw network from `Bash` is sandboxed and
returns empty). You will use `Bash` for `grep`/`git`/`gh`/file writes.

## Step A1 — Open the ledger worktree and build the "already known" set

The ledger lives on one long-lived branch, `meawoppl/paper-watch-ledger`, in
its own worktree, so it accumulates across runs without touching `main`:

```
cd $ROOT && git fetch origin --prune
LW=$ROOT/.worktrees/paper-watch
if [ ! -d "$LW" ]; then
  if git ls-remote --exit-code --heads origin meawoppl/paper-watch-ledger >/dev/null; then
    git worktree add "$LW" -B meawoppl/paper-watch-ledger origin/meawoppl/paper-watch-ledger
  else
    # First run with this runbook: start from main and fold in the ledger of
    # every dated paper-watch branch earlier runs pushed.
    git worktree add "$LW" -b meawoppl/paper-watch-ledger origin/main
    for b in $(git branch -r | grep 'origin/meawoppl/paper-watch-20'); do
      git show "$b:paper_watch/ledger.txt" 2>/dev/null
    done | cat - "$LW/paper_watch/ledger.txt" | sort -u > /tmp/ledger.seed
    cp /tmp/ledger.seed "$LW/paper_watch/ledger.txt"
  fi
fi
cd "$LW" && git pull --ff-only origin meawoppl/paper-watch-ledger 2>/dev/null
sort -u paper_watch/ledger.txt > /tmp/known.txt
wc -l /tmp/known.txt
```

`/tmp/known.txt` is the source of truth for "already known": every arXiv ID
the repo covers plus every ID seen by past runs. Run the rest of Part A from
`$LW`.

## Step A2 — Pull recent arXiv papers

Call `WebFetch` once per URL below. For **each** call use this exact prompt:

> "List EVERY entry in this Atom feed as one line each, newest first, in the
>  format: `YYYY-MM-DD | arXivID | first-author-surname | title`. The arXivID is
>  the part after `/abs/` without the version suffix (e.g. `2507.22297`). Do not
>  summarize, do not skip any entry, do not add commentary."

URLs (call all six):

1. `http://export.arxiv.org/api/query?search_query=all:%22Planet+Nine%22&start=0&max_results=40&sortBy=submittedDate&sortOrder=descending`
2. `http://export.arxiv.org/api/query?search_query=all:%22Planet+X%22+AND+cat:astro-ph.EP&start=0&max_results=30&sortBy=submittedDate&sortOrder=descending`
3. `http://export.arxiv.org/api/query?search_query=abs:%22extreme+trans-Neptunian%22&start=0&max_results=30&sortBy=submittedDate&sortOrder=descending`
4. `http://export.arxiv.org/api/query?search_query=abs:sednoid+OR+abs:sednoids&start=0&max_results=20&sortBy=submittedDate&sortOrder=descending`
5. `http://export.arxiv.org/api/query?search_query=abs:%22trans-Neptunian%22+AND+abs:clustering&start=0&max_results=20&sortBy=submittedDate&sortOrder=descending`
6. `http://export.arxiv.org/api/query?search_query=abs:%22Kuiper+belt%22+AND+cat:astro-ph.EP&start=0&max_results=30&sortBy=submittedDate&sortOrder=descending`

Pool all the lines from all six calls into one list. Remove exact duplicate
arXivIDs (the same paper appears in several queries — that is expected).

If a `WebFetch` call errors or returns nothing, retry it ONCE. If it still
fails, note it in the summary (`web fetch failed for query N`) and continue with
whatever you got. Never invent entries.

## Step A3 — Keep only RELEVANT papers

For each pooled entry, decide KEEP or DROP from its title/author line.

KEEP if it is about any of:
- Planet Nine, Planet X, Planet Y, a distant/undiscovered Solar-System planet or
  perturber (present-day, or one that was there early and has since left), a
  hidden/dark Solar-System companion.
- Extreme trans-Neptunian objects (ETNOs), sednoids, detached Kuiper-belt
  objects, their orbital **clustering / alignment / precession**.
- Searches for a distant Solar-System planet (optical, far-IR/thermal, parallax,
  shift-stack, occultation, ephemeris/Cassini ranging, pulsar timing,
  microlensing).
- Alternatives to Planet Nine for the clustering (self-gravitating disk, MOND /
  external field, stellar flyby, rogue/primordial planet, observational bias).

DROP (these are false positives that recur — be strict):
- **Exoplanets** around other stars (WASP / Kepler / TESS / radial-velocity
  planet detections, "nine giant planets", hot Jupiters, habitability).
- Generic Kuiper-belt / Centaur / comet papers with no distant-perturber angle
  (query 6 returns many of these).
- Interstellar objects (e.g. 3I/ATLAS) unless explicitly about Planet Nine.
- Anything clearly off-topic (machine learning, instrumentation-only, cosmology,
  galaxies, brown dwarfs from the "Backyard Worlds: Planet 9" project).

When unsure, KEEP it (a human reviews the findings; a false keep is cheap, a
missed paper is not).

## Step A4 — Drop the ones we already know

For each KEPT entry, in order:

1. **By ID.** If its arXivID is in `/tmp/known.txt`, DROP it (already known).
   Quick check: `grep -qxF "<arXivID>" /tmp/known.txt && echo KNOWN || echo NEW`.

2. **By author+title (catches papers implemented without the ID written down).**
   For entries still NEW after step 1, run a repo grep using the author surname
   and TWO distinctive title words, e.g.:
   `grep -rilE "russell|albedo" crates/ LITERATURE_GAPS.md`
   - If that finds a file whose content clearly matches the same paper, this is
     **AMBIGUOUS**: list it in the report under "Probably already covered —
     human check" instead of "New", and still add its ID to the ledger.
   - If nothing matches, it is genuinely **NEW**.

Keep two lists: `NEW` and `AMBIGUOUS`.

Hard rule against a known trap: **the only date that matters is the arXiv
submission date in the feed.** Ignore press coverage, anniversaries, or "news"
framing. A 2017 paper resurfacing in 2026 news is NOT new.

## Step A5 — Record every evaluated ID in the ledger (idempotency)

Append EVERY arXivID you evaluated this run (KEPT or DROPPED, NEW, AMBIGUOUS, or
already-known) to the ledger, then de-duplicate it:

```
# write all evaluated IDs (one per line) to /tmp/seen.txt first, then, in $LW:
cat paper_watch/ledger.txt /tmp/seen.txt | sort -u -o paper_watch/ledger.txt
```

## Step A6 — Write the findings file (only if NEW or AMBIGUOUS is non-empty)

Create `paper_watch/findings-$TODAY.md` in `$LW` with exactly this shape:

```
# Planet Nine paper watch — $TODAY

## New
- **<arXivID>** (<date>) <surname> — <title>
  https://arxiv.org/abs/<arXivID>
  why relevant: <one short clause>

## Probably already covered — human check
- **<arXivID>** (<date>) <surname> — <title>  (matches: <repo file>)
  https://arxiv.org/abs/<arXivID>
```

Omit a section if its list is empty. One bullet per paper. No other prose.

## Step A7 — Open ONE GitHub issue (only if the `New` list is non-empty)

```
gh issue create \
  --title "Planet Nine paper watch: N new ($TODAY)" \
  --body-file paper_watch/findings-$TODAY.md
```

Replace `N` with the count in the `New` section. Do this at most once per run.
If `gh` fails, leave the findings file in place and report the failure in the
summary; do not retry more than once.

## Step A8 — Commit and push the ledger

In `$LW`, on `meawoppl/paper-watch-ledger`. Add files individually (never
`git add -A`). If nothing changed, skip the commit.

```
git add paper_watch/ledger.txt
git add paper_watch/findings-$TODAY.md   # skip this line if no findings file
git commit -m "Paper watch $TODAY: N new"   # title <= 10 words, NO AI attribution
git push -u origin meawoppl/paper-watch-ledger
```

Do NOT create a dated `meawoppl/paper-watch-$TODAY` branch; earlier versions of
this runbook did, and those branches are obsolete.

---

# Part B — implement the oldest unimplemented paper

One paper per run. A paper usually takes several runs; that is expected. What
matters is that each run leaves pushed, compiling work and an accurate Status.

## Step B1 — Build the queue

```
cd $ROOT
gh issue list --state open --search "Planet Nine paper watch in:title" \
  --limit 200 --json number,title --jq 'sort_by(.number)[] | "\(.number) \(.title)"'
```

Walk the issues **lowest number first**. In each, take the arXiv IDs under
`## New` in the order listed (`gh issue view <n> --json body,comments`). Give
each ID one status:

| Status | How to tell |
|---|---|
| DONE | `git grep -l "<arXivID>" origin/main -- crates/` finds a crate, or `gh pr list --state merged --search "<arXivID> in:body"` finds a merged PR |
| SKIPPED | the issue has a comment containing `paper-watch: skip <arXivID>` |
| CLAIMED | the issue has a comment containing `paper-watch: claim <arXivID>` (another agent or a person is implementing it; leave it and any PR for it alone) |
| READY | `gh pr list --state open --search "<arXivID> in:body" --json number,isDraft` finds a PR with `isDraft: false` (waiting for a human; not your job) |
| IN PROGRESS | the same search finds a PR with `isDraft: true` |
| TODO | none of the above |

Check in that order; the first row that matches is the status. A claim is
released by deleting the comment.

- When every ID in an issue is DONE or SKIPPED, close the issue:
  `gh issue close <n> --comment "<one line per paper: crate/PR, or skip reason>"`.
- **Your target is the first IN PROGRESS paper; if there is none, the first
  TODO paper.** Ignore CLAIMED and READY papers. If there is no target, Part B is finished.

## Step B2 — Decide whether the target can be reproduced (TODO papers only)

`WebFetch` `https://arxiv.org/abs/<arXivID>` and, for the numbers,
`https://arxiv.org/pdf/<arXivID>`. Spend at most 5 minutes. The paper is
reproducible if it states at least one headline number (a probability, a
significance, a distance, a mass, a fraction, a timescale) that can be computed
from a model you can write with `p9-core` and the existing crates, even at
reduced scale.

It is NOT reproducible if it is only a catalogue or data release, needs data
that is not public, or is a review with no number of its own. In that case:

```
gh issue comment <n> --body "paper-watch: skip <arXivID> — <reason, one line>"
```

and go back to Step B1 for the next target. A human who disagrees deletes the
comment and the paper is queued again. When unsure, implement a reduced model
and say so; skipping is for papers with nothing to compute.

## Step B3 — Open (or reopen) the work

Name the crate `p9-<year>-<slug>`: the year the paper was posted and two or
three words, like the existing ones (`p9-2026-flyby-evolution`).

```
cd $ROOT && git fetch origin
W=$ROOT/.worktrees/pw-<slug>
# TODO paper:
git worktree add "$W" -b meawoppl/<crate> origin/main
# IN PROGRESS paper (branch name is on its PR: gh pr view <pr> --json headRefName):
[ -d "$W" ] || git worktree add "$W" -B meawoppl/<crate> origin/meawoppl/<crate>
cd "$W" && git pull --ff-only origin meawoppl/<crate> 2>/dev/null
export CARGO_TARGET_DIR=$HOME/.cache/p9-target-paper-watch
```

For an IN PROGRESS paper, read the PR's **Status** section first
(`gh pr view <pr> --json body`) and continue from "Next"; do not start over.

For a TODO paper, get a draft PR up within the first few minutes, before the
physics, so the work is findable if the run dies:

1. Read `AGENTS.md` (the code-reuse rules are binding) and skim the newest
   crate as a template: its `Cargo.toml`, `src/lib.rs` header and
   `tests/headline.rs`.
2. Create `crates/<crate>/` with a `Cargo.toml`, a `src/lib.rs` whose module
   doc gives the citation, the arXiv ID and the headline numbers you are going
   to reproduce (quoted from the paper, with the section or table they come
   from), and add the crate to the workspace `members` in the root `Cargo.toml`.
3. `cargo check -p <crate>`, commit, push, then:

```
gh pr create --draft --base main \
  --title "Add <crate>: <Surname> <year> (arXiv:<arXivID>)" \
  --body "Reproduces arXiv:<arXivID>. Refs #<issue>.

## Status
Done: crate scaffold.
Next: <the first model piece to write>.
Published numbers: <number — where in the paper>."
```

## Step B4 — Implement

Work in small pieces that each compile, in this order:

1. The model: the smallest computation that yields the paper's headline number.
   Use `p9-core` for constants, orbits, integrators, samples and statistics;
   import its symbols and call them directly (no wrappers, no re-exports).
2. `tests/headline.rs`: one test per headline number, asserting the reproduced
   value against the published one with a tolerance you state and justify in a
   comment. Paper-scale runs that take more than about a minute go behind
   `#[ignore]`, with a reduced-scale version in the default suite.
3. A `main.rs` or example that prints the reproduced numbers next to the
   published ones, so `cargo run --release -p <crate>` reproduces the paper.

Rules that are not negotiable:

- **Published numbers come from the paper, never from memory or from your own
  output.** If you cannot find a number in the text, say so in the Status; do
  not fill it in.
- **A number that does not reproduce is reported, not tuned.** Record the
  ratio in the test comment and the PR, assert what the model actually gives
  with an honest tolerance, and say why it differs if you know. Do not adjust
  parameters until the test passes.
- Stay inside `crates/<crate>/`, the root `Cargo.toml` and `Cargo.lock`. Do not
  edit other crates, `p9-core`, or anything under `animations/` or `figures/`;
  if shared code would help, note it under "Follow-ups" in the PR instead.

## Step B5 — Finish (only when the paper is actually reproduced)

The paper is finished when every headline number has a test, and all of these
pass in `$W`:

```
cargo fmt --all -- --check
cargo clippy -p <crate> --all-targets --no-deps -- -D warnings
cargo test -p <crate> --release
```

`--no-deps` matters: without it clippy also lints `p9-core` and the other
crates this one depends on, which you may not edit, so a lint there would
block every paper. Lints outside your crate are not your gate; if you see
some, list them under "Follow-ups".

Then push, rewrite the PR body as a description of what was reproduced (each
number: published, ours, within tolerance or not; what runs behind `#[ignore]`;
follow-ups, including that the film ledger entry under `animations/ledger/` is
still to be added), and mark it ready:

```
gh pr ready <pr>
gh issue comment <issue> --body "arXiv:<arXivID> implemented in #<pr>, ready for review."
```

Never merge a PR. If time remains and it is before the hard stop with at least
10 minutes left, go back to Step B1 for the next target; otherwise stop.

## Step B6 — Checkpoint (every ~10 minutes, and always at the hard stop)

```
cd $W
cargo fmt --all
cargo check -p <crate> --all-targets     # if this fails, fix or comment out the broken piece
git add <each file you changed, by name>
git commit -m "<what this piece does>"    # <= 10 words, NO AI attribution
git push -u origin meawoppl/<crate>
```

Then update the PR's Status so a run with no memory can continue:

```
gh pr edit <pr> --body "Reproduces arXiv:<arXivID>. Refs #<issue>.

## Status
Done: <what exists and passes>.
Next: <the single next step, specific enough to start on cold>.
Published numbers: <number — where in the paper>.
Open problems: <anything that did not reproduce or is unclear, or 'none'>."
```

Never leave the branch in a state that does not compile, and never stop
without pushing.

---

## Final step — summary and outcome

Print:

`paper-watch $TODAY: N new, M evaluated; implement: <crate or none> — <scaffolded | in progress: next is ... | ready for review #PR | skipped: reason | queue empty>`

If the prompt that started you gave a run id, also record the outcome with
`agent-portal schedule report --run <id> --status success --summary-stdin`
(pipe the summary line in), or `--status failure` if Part A could not complete.

---

## Do-NOT list (guardrails)

- Do NOT use `curl`/`wget` for arXiv — use `WebFetch`. Raw network is sandboxed.
- Do NOT commit to `main`, merge a PR, or change the branch checked out in
  `$ROOT`. Do NOT `git add -A`. Do NOT add AI attribution to commits, issues or
  PRs. Branch names are prefixed `meawoppl/`.
- Do NOT work on more than one paper at a time, or start a second paper with
  less than 10 minutes left.
- Do NOT pick a newer paper because it looks easier or more interesting. Oldest
  first; skip only with a `paper-watch: skip` comment and a reason.
- Do NOT touch `animations/`, `figures/`, other crates or `p9-core` in Part B.
- Do NOT report a paper whose ID is already in the ledger.
- Do NOT invent arXiv IDs, dates, titles or published numbers. If a feed is
  empty, or a number is not in the paper, say so.
- Do NOT open more than one issue per run.

## Appendix — quick reference

- Ledger (source of truth for "known"): `paper_watch/ledger.txt` on branch
  `meawoppl/paper-watch-ledger`, worktree `$ROOT/.worktrees/paper-watch`
- Findings per run: `paper_watch/findings-<date>.md` on the same branch
- Implementation work: branch `meawoppl/<crate>`, worktree
  `$ROOT/.worktrees/pw-<slug>`, one draft PR per paper
- Queue: open issues titled "Planet Nine paper watch", lowest number first
- arXiv ID regex: `[0-9]{4}\.[0-9]{4,5}`
- The six feed URLs are in Step A2. arXiv groups months as `YYMM` in the ID:
  `2506.xxxxx` = June 2025, `2606.xxxxx` = June 2026.
