# Commensurabilities: identify the third object and test sensitivity

**Published / before / after baseline: 3 / 2 / 2.** The missed identity is
**2004 VN112**. Its sampled maximum semimajor-axis excursion is
4.911992983%, just below our arbitrary 5% diagnostic. No threshold, orbit or
step was selected to force the count to three; the film's original baseline
is retained. All nine runs have **zero unresolved numerical retirements**.

## Fixed experiments

Only the named control changes in each row; the same six Table 1 objects,
zero ETNO mean anomalies, J2000 Neptune, inner-giant J2, hybrid integrator,
0.2 Myr output cadence and boundary cuts remain. The original integration
now lives in the reproduction crate and is called directly by anim-data.
The default reproduces the previous per-object excursions and crossing times.

| Change | Duration (Myr) | Step (days) | Count above 5% or lost | VN112 first crossing (Myr) | Runtime (s) |
|---|---:|---:|---:|---:|---:|
| baseline | 30 | 3000 | 2 | none | 6.30 |
| long | 60 | 3000 | 3 | 45.2 | 10.31 |
| paper-duration | 200 | 3000 | 3 | 45.2 | 28.09 |
| half-step | 30 | 1500 | 3 | 19.8 | 9.16 |
| quarter-step | 30 | 750 | 4 | 17.0 | 19.05 |
| eighth-step | 30 | 375 | 4 | 14.8 | 34.11 |
| paper-phase | 30 | 3000 | 2 | 18.2 | 5.08 |
| orbit-a | 30 | 3000 | 2 | none | 5.15 |
| orbit-b | 30 | 3000 | 2 | none | 4.96 |

The 60 Myr and 1500-day variants both give three, but the 750- and 375-day
variants also flag GB174, giving four. These are not evidence that a chosen
step reproduces the paper. The nominal paper phase changes identities:
VN112 crosses, while RF98 does not, leaving two. The paper's alternatives A
and B retain two crossings in this reduced 30 Myr test. Those outcomes must
not be translated into the paper's long-term stability conclusions.

At 200 Myr in the original coarse-step diagnostic, RF98 and TG422 are lost
at sampled times 81.0 and 173.4 Myr. VN112 crosses the drift threshold at
45.2 Myr. Times are output samples, not precisely localized encounters.
The step series is not converged; chaotic divergence alone cannot establish
numerical accuracy. The count of three at longer duration is not a MATCH.

## Why it is still reduced

[Paper §§2–4 and Table 1](https://arxiv.org/html/1604.06241v2) uses all four
giants, epoch JD 2457400.5 DE405 states, nominal/control ETNO orbits and
forward/backward 200 Myr integrations. Section 3's nominal P9 has
f=117.8°, whereas our baseline uses aphelion. Section 4 supplies alternatives
A and B, used without tuning here. The paper's severe instability includes
retrograde/ejection histories; it does not define our 5% excursion threshold.
Table 1 does not print the six mean anomalies needed to reconstruct its
initial Cartesian states. Contemporary catalogue phases are not guaranteed
to be the historical orbit solutions.

A like-for-like reproduction needs those historical states and four resolved
giants, timestep/integrator convergence, and matched event definitions.
Changing only duration, step or P9 phase does not remove the other differences.
The ledger remains DIFFERS/OURS-REDUCED. Its label and the scene explicitly
identify our drift criterion, rather than equating it with the paper's events.

Reproduce each row with:
`cargo run --release -p p9-2016-commensurabilities --example stability_audit -- MODE`
where MODE is the first table column. Six independent object threads are
used. `runs.json` stores every object's excursion, first crossing, loss,
minimum perihelion, maximum inclination and unresolved count. The one-Myr
prefix took 0.176 s; all completed variants fit the run budget. Regression
pins are on our own baseline only, not a claimed paper agreement.
