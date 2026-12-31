# Unresolved hybrid encounters

`HybridStepReport` separates failed Bulirsch–Stoer encounters from physical
inner/outer boundary removals. Indices refer to the particle slice supplied to
the call. Unresolved particles retain their last accepted full-step state and
are deactivated before the second kick. Caller-specific collision tests remain
physical removals in the caller; a numerical failure is not a collision.

For flyby evolution, the regional-loss lower bound counts only known losses;
the upper bound adds the initial statistical weight of unresolved particles in
that region. The denominator is the initial region's weight, unchanged between
bounds. Physical removals exclude unresolved particles. Retirement records
carry the last accepted state and epoch. These are bounds on the reduced
model's numerical result, not uncertainty intervals for the paper's physics.

## Encounter resolution

The film run starts with 1,500 flyby tracers, follows up to 96 near-Neptune
tracers for 5 Myr at 2,500-day steps, and uses BS tolerance 1e-11. With the old
8-level subdivision budget, two particles were retired: 3.301853% of initial
region weight. Including them made the apparent loss 12.286837%; excluding
them gives 8.984984%. Increasing the budget to 12 resolves those encounters,
but a subsequent encounter still fails (1.675519% unresolved weight).

A 20-level budget resolves all three captured encounters. Repeating each at
24 levels gives bit-identical accepted positions and velocities; the error
tolerance is unchanged. All film trajectories now resolve: the loss bracket
is 8.984984%–8.984984%, with zero physical removals and zero unresolved
retirements. The two former null endpoints are now actual integrated orbits.
The scene also supports a future unresolved endpoint: a labelled cross at its
last accepted orbit, never an invented destination.

Measured whole-run wall times on the shared host were 11.32 s at depth 8,
11.35 s at depth 12, and 6.62 s at depth 20 with early termination after a
failed first half. Individual captured encounters converged in roughly
1–3 ms. These timings establish modest cost for resolving this case, not a
controlled speedup benchmark. Early termination avoids integrating a second
half from an unconverged midpoint. Accepted trajectories that already
converged follow the same arithmetic; newly resolved encounters can change
later trajectories and statistics.

The published targets remain 13% loss at 10 Myr and 63% at 4.5 Gyr. The film's
5 Myr calculation is context-only, even when its numerical bracket collapses.

The separate default reduced-scale headline run (4,096 flyby tracers, 512
post-flyby tracers, 20 Myr) also finishes with zero unresolved retirements.
Its 20 Myr bracket is 13.8512%–13.8512%. At the paper's early 10 Myr epoch it
loses about 8.7%, below the published 13%: resolving numerical failures does
not make the reduced model a quantitative match. The focused headline test
completed in 161.43 s on the shared host.

Reproduce the numerical checks with `RAYON_NUM_THREADS=6` and a worktree-local
`CARGO_TARGET_DIR`:

```sh
cargo test --release -p p9-core captured_neptune_encounters
cargo test --release -p p9-core failed_encounter_is_deactivated
cargo test --release -p p9-2026-flyby-evolution film_encounters_resolve
cargo test --release -p p9-2026-flyby-evolution neptune_clears -- --nocapture
```

The captured-state regression compares the old 8-level budget, the production
20-level budget, and a 24-level check. A separate forced-rejection test verifies
that an unresolved particle is retired once, restores its accepted state,
and is not counted as a boundary removal. A synthetic weighted population
tests the loss bracket independently of the production run having zero
unresolved particles.

The original slowness report was also replayed: `initial_system(144, 4.0,
30.0, 1)`, Galaxy environment, default migration and 182.625-day steps,
40,000 steps, six Rayon threads. It completes in 1.75 s with 128 active
particles and zero in the caller's combined BS-failure/collision counter
(therefore zero unresolved retirements). The earlier 8-level run had one
failed encounter. Boundary removals remain physical and are not included in
that historical counter.

## Other-consumer audit

A temporary diagnostic at the core report's return logged every unresolved
retirement with its caller. It was enabled while running all non-ignored
consumer tests and regenerating the complete film data, then removed. Both
runs completed with **zero diagnostic events**. Thus the counts below come
from executed integrations, rather than from unchanged exports alone.

| Executed workload | Unresolved retirements |
| --- | ---: |
| Inclined TNOs: default tests and film integration | 0 |
| Dynamics 2017: default tests (its film export is secular, not hybrid) | 0 |
| Kuiper belt: default tests and 60 Myr film tracks | 0 |
| Radial distribution: default tests and film encounter-window replay | 0 |
| Commensurabilities: film integration | 0 |
| Flyby evolution: 96-tracer film integration | 0 |

All **113 other paper exports are identical** to the pre-change film data;
only flyby evolution changes. The audit does not include ignored multi-Gyr
paper-scale integrations, and the radial-distribution replay does not audit
the earlier generation of its stored checkpoint. Those unexecuted histories
must not be assigned a zero count by inference.

Validation: strict Clippy, workspace formatting, all affected consumer tests,
core tests (222 unit tests plus five oracle tests), and the film's Python
suite pass. The 4.56 Gyr flyby run remains explicitly ignored.

The main scene (49.9 s) and revised Adds card (18.7 s) were each rendered
sequentially into 12-frame contact sheets and every frame inspected. The
bracket, zero-unresolved count, lower-bound result label, and different paper
epochs remain legible without overlaps. Both narration word budgets pass.
The ledger tally remains 42 match / 40 differ / 32 uncompared.
