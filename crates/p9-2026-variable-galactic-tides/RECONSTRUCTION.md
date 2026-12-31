# Full Galactic field reconstruction

Source: [Bougakov et al., arXiv:2609.02693v1](https://arxiv.org/pdf/2609.02693),
Sections 2–5, Eq.13 and Eq.20–22. The paper links
[AGAMA's Khalil example](https://github.com/GalacticDynamics-Oxford/Agama/blob/f302756b8af2b763db58e278e30478517dc8eea3/py/example_mw_potential_khalil25.py).
Its potential constructors and coefficients are retained in
`tools/khalil_potential.py`, with attribution and upstream license. No published
time series or headline result is used to generate the calculation.

## Physics added

- Global axisymmetric field: two exponential disks solved with CylSpline,
  bulge and oblate cored dark halo solved with Multipole. The linked model's
  density normalizations, cutoffs and shape parameters replace the local slabs
  and logarithmic rotation curve entirely.
- Three bar harmonics (m=2,4,6), the Thomas/Khalil height dependence, angle
  28 degrees and pattern speed 37 km/s/kpc.
- Both rotating spiral modes, with the published .260 kpc scale height,
  12.75/11.6 kpc outer cutoffs and .130 kpc vertical **density** truncation.
  Their Laplacian-derived densities are globally solved with CylSpline,
  as in the paper-linked example; the potential itself is not chopped off.
- Strengths remain constant over the integration. The example's artificial
  turn-on function is appropriate to its distribution-function calculation,
  not this paper's 1 Gyr Galactic evolution, and is not used.
- Eq.22 gives *cylindrical* velocity. At the positive-x Sun used by the
  linked code, v_x=v_R=−11.1, not +11.1 as our earlier Cartesian reflection
  assumed. Eq.21 gives z=.0208 kpc. The axes remain internally consistent
  with the linked potential's counter-clockwise convention.

`full_model.py` integrates the full Newtonian field with AGAMA DOP853 at
relative accuracy 1e-12, recording 1001 points across 1 Gyr. This differs from
the paper's SABA2/isochrone algorithm but solves the same equations; doubling
all field grids and tightening orbit accuracy from 1e-10 to 1e-12 changes
all reported nominal statistics by <3%. The raw Cartesian Hessians and
positions are archived. Rust rotates each tensor into Eq.13's basis, computes
G1–G6 and unit conversions, and checks trace invariance and Poisson density.

## Published / reduced / full

| Quantity | Paper | Reduced | Full nominal |
|---|---:|---:|---:|
| Solar density Msun/pc³ | .108 | .119624 (wrong height) | .108481041 |
| G3 max/min | order ~10 | 2.77347 | 4.0631491 |
| max abs(G1/G3) | ~.5 | .378580 | .46125326 |
| max abs(G2/G3) | ~.25 | .248711 | .33113383 |
| max abs(G4/G3) | collective ~.1 | .0172371 | .02834687 |
| max abs(G5/G3) | collective ~.1 | .0476442 | .08923227 |
| max abs(G6/G3) | collective ~.1 | .00661229 | .01140735 |

The 5% density comparison now passes. Figure1 specifies the Sun's position
including its height; our old comparison used z=0. The full model's z=0
value is .119308775, a different quantity, retained as a diagnostic.
G1 and G5 meet the pre-existing 20% approximate-scale band. G3, G2, G4 and
G6 do not; their ratios to those scales are .406315, 1.324535, .283469 and
.114074. The full nominal G3 range is 2.22805e-15–9.05290e-15 yr^-2.

## What the remaining differences do and do not establish

The abstract combines qualitative nominal-orbit findings with the Section5
million-orbit ensemble. It does not publish six exact extrema for one specified
nominal trajectory. In particular its three cross terms share a collective
scale, not three independent .1 predictions; the nominal Figure8 displays a
several-fold G3 range. We preserve the earlier numerical comparison band to
make changes reviewable, but do not call every lower cross term a failed exact
prediction. A fixed-seed 32-orbit sample of Eq.20–22's independent Gaussian
uncertainties is supplied as a sensitivity diagnostic, **not** a reproduction
of the million-trajectory histograms or their extreme tails.

For an exact time-series comparison the paper publishes a
[Zenodo supplement](https://doi.org/10.5281/zenodo.20933813), but both the
record page and API returned HTTP 429 on repeated access on 2026-12-31.
Consequently none of its values were reconstructed or invented. That archive
is needed to distinguish differences in the nominal input/field configuration
from differences in what the abstract is summarizing.

The text does not specify field interpolation grids or a complete machine-
readable potential configuration. It calls the non-axisymmetric potential
analytic while also specifying a truncated spiral density; the linked code
resolves that density globally. We follow the executable linked prescription,
with the paper's stated changes, and record that choice. The radial cutoff
width is described only as roughly 500 pc; we retain the linked code's .3 and
1.1612 kpc values instead of fitting new widths. These are explicit method
uncertainties until the authors' exact configuration and archived nominal
curve can be checked. Parameters are not tuned to 10× or to any ratio.

## Reproduce

Build AGAMA commit `f302756b8af2b763db58e278e30478517dc8eea3` with Python/numpy
and GSL support (upstream `setup.py` or Makefile instructions). Put its build
directory on `PYTHONPATH`. Only generated JSON, not a compiled binary, is
checked in. With that environment:

```sh
OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=1 python3 tools/full_model.py \
  --refine 2 --accuracy 1e-12 --samples 32 --out data/full-model-fine.json
cargo run --release -p p9-2026-variable-galactic-tides
cargo test --release -p p9-2026-variable-galactic-tides -- --ignored --nocapture
```

The ignored test actually regenerates the field and complete nominal and
control 1 Gyr orbits plus 32 uncertainty draws; it was run. Default tests use
these independently calculated artifacts, check the published comparisons,
and compare coarse/fine field resolutions. `--baseline` retains the old toy
calculation for the before/after audit. No comet flux, barrier, or million-orbit
histogram is claimed reproduced.
