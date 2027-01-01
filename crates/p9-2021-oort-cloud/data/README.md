# Derived physical-time footprint runs

These are outputs of this repository's reduced experiment, **not data supplied
by Batygin & Brown**. `direct-provenance.json` records the source commit, exact
recipes, SHA-256 checksums, completed run times and result counts.

The paper is [Batygin & Brown 2021, Section IV and Figures 4–5](https://arxiv.org/html/2104.05799v1).
The calculation uses its 3000-day step and 4.5 Gyr integration span, and selects
late time footprints with t > 2 Gyr, a > 250 AU, 40 < q < 100 AU, i < 40°.
The paper's two aggregate anti-aligned fractions are 67% (combined IOC runs)
and 88% (scattered-disk control). Its cluster-generated input snapshots are
unavailable. Here the IOC is synthetic and field stellar encounters are
omitted; equal integration lengths do not make these identical experiments.

## Files and schema

`direct-ioc.json` and `direct-disk.json` are the complete outputs of
`examples/direct_footprints.rs`. They use 96 bodies each and seed 42, fixed
before the integrations. Both include:

- `config`: physical parameters, requested duration, timestep, sample cadence,
  thread count and seed. Planet angles are radians; distances are AU.
- `initial`, `final_elements`: orbital elements in consistent body-index order
  (a in AU; e dimensionless; i, omega, omega_big and mean_anomaly in radians).
  A null final state is retired, not an orbit at the origin.
- `particles`: observable and anti-aligned late-time sample counts by the same
  body index. Anti-alignment means within 90° of the instantaneous opposite
  direction from Planet Nine's longitude of perihelion.
- `times_gyr`, `n_observable`: physical output times and instantaneous numbers
  meeting the orbital cuts, including times before 2 Gyr. The cadence is
  approximately 5 Myr, rounded to an integer number of integration steps;
  this is our output choice, not an archived cadence from the paper.
- `varpi_histogram`: 36 bins of late observable samples across [-180°, 180°).
  The histogram sum equals the sum of per-body observable counts.
- `unresolved`, `boundary_removed`: separate numerical and physical-boundary
  retirement counts. They are never silently combined as physical depletion.
- `elapsed_seconds`: wall time on this shared machine, not a portable speed
  guarantee. `integrated_gyr` is the completed physical time domain.

The film exporter derives the fraction as the sum of anti-aligned samples
divided by the sum of observable samples. It separately displays the number
of contributing bodies. Its leave-one-body-out range removes each body's
complete contribution in turn; this is a sensitivity range, **not a confidence
interval**. Repeated snapshots from one body are correlated. An empty selected
sample has a null fraction, never a fabricated zero.

The full cluster-formation stage, field stellar passages, a larger population,
additional seeds and timestep/cadence convergence are not established by these
archives. See the crate README for the measured cost and remaining limits.
