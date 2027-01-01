# Inner Oort cloud injection: physical time footprints

[Batygin & Brown 2021, Section IV and Fig. 5](https://arxiv.org/html/2104.05799v1)
measure the fraction of **time footprints**, not final surviving particles,
within 90 degrees of apsidal anti-alignment. They select t>2 Gyr, a>250 AU,
40<q<100 AU and i<40 degrees from 4.5 Gyr integrations. The reported IOC and
scattered-disk fractions are 67% and 88%.

The legacy `injection_simulation` instead counts selected surviving end states
in a mass-boosted static ring. Its 32%/62% film values are not that observable.
Reducing its mass boost to one does not restore the omitted dynamics.

`footprints` now integrates Neptune and Planet Nine directly, uses core's
orbit-averaged JSU J2/J4 field and the vertical Galactic tide (density
0.1 solar masses per cubic parsec), and samples physical time without a mass
boost. The instantaneous Planet Nine longitude defines anti-alignment.
It records each body's number of observable/anti-aligned samples, the total
histogram, counts of distinct admitted bodies, and unresolved versus physical
boundary retirements. Correlated snapshots are not independent particles.

This remains a reduced experiment: the paper's cluster-generated IOC snapshots
are not available. Our initial cloud is explicitly synthetic (uniform a from
2000 to 20000 AU and q from 40 to 500 AU, half-Gaussian inclination with scale
40 degrees). The comparison disk uses the paper's uniform a = 100–800 AU,
q = 30–100 AU and half-Gaussian inclination scale 15 degrees. Both use fixed
seed 42 and 96 particles, chosen from cost measurements rather than outcomes.
Field stellar passages are omitted, and the radial Galactic tide is omitted
by core's vertical-tide approximation. Neptune starts at J2000, and Planet
Nine uses core's revised-2019 reference elements. These are not claimed to
reconstruct the paper's initial ensemble or angular phases.

Numerical settings: the paper's 3000-day step, BS epsilon 1e-11, three-Hill-radius switch,
physical removal radii 2/200000 AU. Output every approximately 5 Myr (rounded
to whole steps) is our choice, not an archived paper cadence. Orbital cuts
are evaluated at these output times; no claim of continuous discovery or
continuous perihelion-crossing detection is made.

## Cost and reproduction

On six threads, 100000-step prefixes of 2440 synthetic cloud particles took
9.274 s without the Galactic tide, projecting 14.11 h for 4.5 Gyr. Prefixes of
96 cloud/disk particles including the tide projected 0.669/0.708 h. The actual
new driver was also checked through 10 Myr: 5.3/5.5 s. These measurements
exclude the paper's cluster-generation stage and field encounters; they do
not establish the cost of the complete paper model. No full 2440-particle run
was started under the three-hour budget.

Run a cohort with a per-worktree Cargo target:

```sh
cargo run --release -p p9-2021-oort-cloud --example direct_footprints -- ioc output-ioc.json
cargo run --release -p p9-2021-oort-cloud --example direct_footprints -- disk output-disk.json
```

Optional arguments after the output path set duration in Gyr and particle
count. Progress reports the first chunk only; successful output is written
atomically after every chunk has completed. Both completed outputs, their
checksums, source commit, compiler version and recipes are archived in `data/`.
The film exporter reads those derived archives; it does not rerun the expensive
integrations during each build.

## Completed cloud result

The 96-body synthetic cloud completed 4.5 Gyr in 2451.0 seconds (40.9 minutes)
on six threads. It contributes 212 qualifying late-time footprints from only
14 distinct bodies; 145 are anti-aligned, giving **68.3962%** versus the paper's
67%. There are 79 final survivors, 17 physical-boundary removals and **zero
unresolved numerical retirements**.

This proximity is **context-only, not a graded MATCH**. One body contributes
78 of 212 samples (36.8%); removing each body in turn gives fractions ranging
from **50.0% to 77.1%**. That sensitivity range is not a confidence interval.
The small, synthetic population and omitted stellar passages do not establish
a reconstruction of the paper's ensemble. The old 31.9149% end-state result is
superseded as a comparison to the paper's time-footprint observable.

Eleven of the fourteen late-time contributors started with q > 100 AU; only
three of the full initial cloud satisfied all orbital cuts at t = 0. This
records transport under the combined forces. No matching no-P9 control was
run for this new direct experiment, so these counts do not isolate Planet
Nine's contribution from the Galactic tide and Neptune.

## Completed scattered-disk result

The disk completed 4.5 Gyr in 2747.5 seconds (45.8 minutes), also on six threads.
It yields **2963/4264 = 69.4887%** anti-aligned footprints from 42 bodies, versus
the paper's **88%**. This is an **18.5 percentage-point shortfall**, retained
explicitly. There are 63 survivors, 33 physical-boundary removals and **zero
unresolved numerical retirements**. Leave-one-body-out fractions span
65.4%–73.0%, again a sensitivity range rather than a confidence interval.

The two computed fractions differ by only 1.1 percentage points, versus the
paper's 21-point separation. We have not reproduced that population contrast.
The source inputs and missing physics listed above are limitations, not an
established quantitative explanation of the discrepancy. No model parameter
was adjusted after seeing either result.

| Cohort | Initial bodies | Contributing bodies | Late footprints | Anti-aligned | Paper | Runtime |
|---|---:|---:|---:|---:|---:|---:|
| Synthetic cloud | 96 | 14 | 212 | 68.3962% | 67% | 40.9 min |
| Disk | 96 | 42 | 4264 | 69.4887% | 88% | 45.8 min |

The ledger changes from the invalid end-state DIFFERS comparison to
**UNCOMPARED**, rather than counting the cloud's weak proximity as MATCH.
The disk discrepancy remains shown alongside it in the film and data.
