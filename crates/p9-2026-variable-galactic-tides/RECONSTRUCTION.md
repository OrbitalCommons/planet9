# Full Galactic field reconstruction

Source: [Bougakov et al. 2026, arXiv:2609.02693](https://arxiv.org/abs/2609.02693)
(A&A 712, A162), Sections 2–5, Eq. 1, 3–5, 13 and 20–23.

## What was taken from where

| Source | Licence | Taken |
|---|---|---|
| Paper text | — | Model description, Eq. 1 (arm potential), Eq. 3–5 (tide frame), Eq. 13 (G1–G6), Eq. 20–23 (initial conditions), Sect. 2's scale height 260 pc, outer cut-offs 12.75 and 11.6 kpc, taper width 0.5 kpc |
| [AGAMA `example_mw_potential_khalil25.py`](https://github.com/GalacticDynamics-Oxford/Agama/blob/f302756b8af2b763db58e278e30478517dc8eea3/py/example_mw_potential_khalil25.py), linked from the paper | AGAMA licence, kept in `tools/AGAMA-LICENSE` | Coefficients and potential constructors, retained with attribution in `tools/khalil_potential.py` |
| [Zenodo 10.5281/zenodo.20933813](https://zenodo.org/records/20933813), "Supplementary material aa60056-26", Bougakov, Khalil, Fouchard, Saillenfest, Famaey, Di Matteo & Haywood (2026) | CC-BY-4.0 | The two tabulated nominal series, reduced to `data/bougakov-2026-nominal.csv` and `data/bougakov-2026-alternative.csv`. Comparison targets only |

The Zenodo record holds one file, `aa60056-26_SupplementaryMaterial.zip`
(1,442,959 bytes, md5 `9be8072ab9f6ef8b4e139dd86b90aee1`, sha256
`a86b5978857c419252f2677ceeeda06f7d9b1666b0813db660304b4a0e8e92a4`), fetched
2026-12-31. Inside it:

| File | sha256 | Use |
|---|---|---|
| `nominal-axi+bar+arms_+dens+Galactide.dat` | `659a48dc…a462789` | reduced and archived |
| `alternative_Sun_IC/nominal-alternative_Sun_IC.dat` | `e1dc54c8…7d3448dd` | reduced and archived |
| `README.txt` | `41572cdd…37e2a138` | read for column meanings |
| `alternative_Sun_IC/alternative_Sun_IC-NominalOrbit.pdf`, `…-histograms.pdf` | — | not used |

Each `.dat` has 1000 rows at 1 Myr spacing from t = 0 to −0.999 Gyr and 16
columns. Units are from the file's own header: t in Gyr; x, y, z in kpc
(Cartesian galactocentric); vx, vy, vz in kpc/Gyr; the extended Hamiltonian in
kpc²/Gyr²; density in M☉/kpc³; G1–G6 in Gyr⁻². `tools/reduce_published_series.py`
is the fetch and reduction recipe: it keeps t, x, y, z, density and G1–G6 at
10 significant digits, and writes the original checksum, DOI, licence and the
list of changes into each CSV header. The record has no axisymmetric-only or
bar-only series.

## What the authors' series settled

Before the series could be read, four choices in this crate were recorded as
ambiguous. Evaluating our field at the authors' own tabulated positions and
times removes the orbit from the comparison and tests the field alone
(`at_published` in the artifact, `tests/published_series.rs`). Differences are
rms over the 1000 rows, as a fraction of the rms of the authors' column:

| Our field at their rows | density | G1 | G2 | G3 | G4 | G5 | G6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| axisymmetric only | 19.6% | 44.5% | 3.6% | 13.0% | 100% | 68.4% | 100% |
| + bar | 19.6% | 43.8% | 2.8% | 12.9% | 90.2% | 68.4% | 100% |
| + arms, solved from truncated density, example widths (before) | 2.0% | 22.1% | 1.3% | 3.9% | 45.1% | 15.8% | 24.3% |
| + arms, Eq. 1 in closed form, 0.5 kpc taper (now) | 0.26% | 0.44% | 0.04% | 0.27% | 1.1% | 0.48% | 0.12% |

The whole of the earlier difference sat in the spiral arms.

| Earlier ambiguity | Settled? | Outcome |
|---|---|---|
| Arm prescription | Yes; our choice was wrong | Sect. 2 says the non-axisymmetric components "have analytical expressions [and] are directly computed in our code". We had instead followed the linked example and solved the arms' Laplacian density, cut at \|z\| = 130 pc, on a grid. The series matches the closed form and not the solved field. **Changed**: the arms are now Eq. 1 evaluated directly, force and Hessian. |
| Taper width | Yes; our choice was wrong | Sect. 2 gives Δ ∼ 500 pc; we had kept the example's 0.3 and 1.1612 kpc. With 0.5 kpc at both cut-offs of both modes the G1 residual is 0.44%; with the example's widths 6.4%; with 0.45 or 0.55 kpc 1.3%; with 0.5 kpc at the outer cut-off only, 6.5%. **Changed** to the paper's 0.5 kpc. |
| Initial conditions | Yes; ours were right | The file's header and first row give (8.275, 0, 0.0208) kpc and (−11.352, 255.883, 7.415) kpc/Gyr, which is Eq. 22's (−11.1, 250.2, 7.25) km/s read as cylindrical at the +x Sun. Unchanged. |
| Pattern speeds and phases | Yes; ours were right | The field residual does not grow with lookback time (G1: 0.38% over the first 250 Myr, 0.31% over the last). Unchanged. |
| Tide frame | Yes; ours was wrong in sign | Eq. 3–5 point x′ at the Galactic centre. Our rotation used the outward radial direction, which flips the sign of G5 and G6 and of nothing else; against the series those two columns anticorrelated. **Changed** `full_model::rotate`. No ratio or range depended on it. |
| Axisymmetric field grid | No | Unpublished. What is left after the arm fix is isolated rows up to 3% in G3 and density near plane crossings at R ≈ 9.5 kpc, and our own two grid resolutions differ by as much there. Left as it was (the finer grid remains the reported one). |
| Outer cut-off radii, 130 pc density cut | No | The nominal Sun stays inside 9.7 kpc and within 112 pc of the plane, so neither is exercised. The outer cut-offs stay at the paper's 12.75 and 11.6 kpc. A density cut cannot alter a potential that is evaluated in closed form, so it is no longer applied anywhere; our density is the trace of the tensor (Eq. 15), as in the file. |

Choosing among prescriptions that the paper itself states, by the field
residual at the authors' positions, is correcting an input. No parameter was
fitted to a headline, and the alternative series took no part in it.

## Physics

- Axisymmetric field: two exponential disks solved with AGAMA CylSpline, bulge
  and oblate cored halo with Multipole, from the linked example's densities.
- Bar: three harmonics (m = 2, 4, 6) with the Thomas/Khalil height dependence,
  angle 28°, pattern speed 37 km/s/kpc, held by AGAMA as in the example.
- Spiral arms: Eq. 1 for m = 2 and m = 3 in closed form, scale height 260 pc,
  inner cut-offs 6.6461 and 7.9695 kpc (example), outer 12.75 and 11.6 kpc and
  taper width 0.5 kpc (paper), constant strength.
- Orbits: fixed-step fourth-order Runge–Kutta, 0.1 Myr steps, 1 Gyr back. The
  paper uses SABA2 with isochrone splitting at 1 Myr; both solve Eq. 9.
  Doubling the step count moves no position by more than 1e-9 kpc. Halving
  every AGAMA grid and the step count moves positions by at most 0.04 pc and
  the six nominal headlines by at most 0.3%.
- Rust rotates each Hessian into Eq. 3–5's frame, forms G1–G6, converts units
  and does every comparison. Python never sees the authors' tide columns.

## Results

Nominal orbit (Eq. 20–22). "Authors' file" is computed from their table;
they do not print these six numbers.

| Quantity | Paper text | Authors' file | Before | After |
|---|---:|---:|---:|---:|
| Solar density, M☉/pc³ | 0.108 (Fig. 1) | 0.108402 | 0.108481 | 0.108263 |
| G3 max/min | "an order of magnitude" (abstract; an ensemble statement, see below) | 3.2079 | 4.0631 | 3.2255 |
| G3 range, 10⁻¹⁵ yr⁻² | — | 2.816–9.034 | 2.228–9.053 | 2.800–9.031 |
| max \|G1/G3\| | "about one half" | 0.4892 | 0.4613 | 0.4862 |
| max \|G2/G3\| | "one quarter"; "about 0.26" (Sect. 5.3) | 0.2615 | 0.3311 | 0.2629 |
| max \|G4/G3\| | "up to one tenth" for G4–G6 | 0.0351 | 0.0283 | 0.0354 |
| max \|G5/G3\| | (same) | 0.0713 | 0.0892 | 0.0715 |
| max \|G6/G3\| | (same) | 0.0077 | 0.0114 | 0.0076 |

After the correction all six are within 1.6% of the authors' file (G3 max/min
+0.55%). Before, G3 max/min and G2 were 27% high and the cross terms 19–48%
off.

Row by row against the authors' nominal series, our own integration:

| Quantity | Difference |
|---|---|
| Galactocentric radius (7.64–9.66 kpc) | rms 6.7 pc, max 15.0 pc |
| Height (±0.11 kpc) | rms 1.2 pc, max 3.8 pc |
| Azimuth (4.5 turns) | max 0.32°, 0.10° at 1 Gyr |
| Vertical phase after 1 Gyr | 24 plane crossings each; ours 0.48 Myr earlier in lookback at the last |
| Radial phase after 1 Gyr | last radial maximum 0.62 Myr apart |
| Density | rms 0.67%, max 2.9% of the column rms |
| G1, G2, G3 | rms 0.71%, 0.18%, 0.65%; max 2.7%, 0.6%, 2.8% |
| G4, G5, G6 | rms 1.4%, 2.3%, 2.6%; max 5.4%, 8.6%, 8.4% |

The alternative orbit (Eq. 23), which informed nothing: G3 max/min 3.5451
against the file's 3.5433, all six headlines within 0.7%, radius rms 6.9 pc.

### What "an order of magnitude" refers to

The abstract's sentence summarises Sect. 5's million-orbit ensemble. Sect. 6:
"the variation range of the Galactic tides in the full model is considerable:
up to nearly one order of magnitude variation in G1, G2, and G3", directly
after quoting the ensemble's density range, "from roughly 0.03 to 0.20
M☉/pc³" (a factor 6.7). In Fig. 12 the G3 minimum and maximum histograms of
the full model run from about 0.2 to about 1.0 × 10⁻¹⁴ yr⁻², a factor of
about five. It is not a nominal-orbit number, a different component or a
different time span: the nominal G3 curve of Fig. 8 spans a factor 3.2.

A 1000-draw ensemble of Eq. 20–22 with our own seed (the paper's sample is not
published; pooled extremes grow slowly with sample size):

| Pooled over the ensemble | Paper, 10⁶ draws | Ours, 10³ draws |
|---|---:|---:|
| Density, full model, M☉/pc³ | roughly 0.03–0.20 | 0.0271–0.1831 |
| Density, axisymmetric, M☉/pc³ | roughly 0.05–0.15 | 0.0474–0.1460 |
| G3, full model, 10⁻¹⁵ yr⁻² | about 2–10 (read from Fig. 12) | 2.06–10.01 (factor 4.86) |
| G2/G3, median per-orbit maximum | "about 0.26" | 0.263 |
| \|G1/G3\|, median per-orbit maximum | "about 0.5" | 0.477 |
| Largest \|G4–6/G3\| | "up to one tenth" | 0.110 (G5) |

These are context. The ensemble sizes differ by a factor of a thousand and the
paper's figures are "roughly" values or read from a histogram axis.

## What is still not established

- The 6.7 pc rms radial and 0.5 Myr phase differences are not traced to a
  cause. Candidates are the unpublished axisymmetric grid and the authors'
  integrator at 1 Myr steps; neither was tested.
- The paper's million-orbit histograms, the comet flux and the Jupiter–Saturn
  barrier range are not reproduced.
- The identification of the arm prescription rests on the nominal series. The
  alternative series confirms it out of sample, but both come from the same
  authors' code; there is no third check.

## Reproduce

Build AGAMA commit `f302756b8af2b763db58e278e30478517dc8eea3` with Python,
numpy and GSL, and put its build directory on `PYTHONPATH`. From `data/`:

```sh
OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=1 python3 ../tools/full_model.py \
  --refine 2 --substeps 10 --samples 1000 \
  --published bougakov-2026-nominal.csv \
  --published-alternative bougakov-2026-alternative.csv \
  --out full-model-fine.json
OMP_NUM_THREADS=6 python3 ../tools/full_model.py \
  --refine 1 --substeps 5 --nominal-only --out full-model.json
cargo run --release -p p9-2026-variable-galactic-tides
cargo test --release -p p9-2026-variable-galactic-tides -- --ignored --nocapture
```

The ignored test rebuilds the fields, integrates the nominal, alternative,
axisymmetric and barred orbits and both 1000-draw ensembles, and then reruns
the previous arm prescription (`--arms solved`) to confirm it still gives 4.063.
It took 277 s on six threads. Default tests work from the archived artifacts.
`--baseline` on the binary keeps the old toy calculation in `lib.rs`.
