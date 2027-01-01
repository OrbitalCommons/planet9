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
40 degrees). The comparison disk uses the paper's uniform a100–800 AU,
q30–100 AU and half-Gaussian inclination scale15 degrees. Both use fixed
seed42 and 96 particles, chosen from cost measurements rather than outcomes.
Field stellar passages are omitted, and the radial Galactic tide is omitted
by core's vertical-tide approximation. Neptune starts at J2000, and Planet
Nine uses core's revised-2019 reference elements. These are not claimed to
reconstruct the paper's initial ensemble or angular phases.

Numerical settings: 3000-day step, BS epsilon1e-11, three-Hill-radius switch,
physical removal radii2/200000 AU. Output every approximately5 Myr (rounded
to whole steps) is our choice, not an archived paper cadence. Orbital cuts
are evaluated at these output times; no claim of continuous discovery or
continuous perihelion-crossing detection is made.

## Cost and reproduction

On six threads, 100000-step prefixes of 2440 synthetic cloud particles took
9.274 s without the Galactic tide, projecting14.11 h for4.5 Gyr. Prefixes of
96 cloud/disk particles including the tide projected0.669/0.708 h. The actual
new driver was also checked through10 Myr:5.3/5.5 s. These measurements
exclude the paper's cluster-generation stage and field encounters; they do
not establish the cost of the complete paper model. No full2440-particle run
was started under the three-hour budget.

Run a cohort with a per-worktree Cargo target:

```sh
cargo run --release -p p9-2021-oort-cloud --example direct_footprints -- ioc output-ioc.json
cargo run --release -p p9-2021-oort-cloud --example direct_footprints -- disk output-disk.json
```

Optional arguments after the output path set duration in Gyr and particle
count. Progress reports the first chunk only; successful output is written
atomically after every chunk has completed. The archived full-run results
and film comparison will be recorded when these bounded runs finish.
