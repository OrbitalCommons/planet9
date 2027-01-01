# Published Planet Y subset, newer MPC orbits

The conditional mean-plane fit is now computed from observed orbit data,
separately from the existing unfit Laplace-plane illustration. It remains
**ungraded**: we cannot reconstruct the original solutions or position epoch.

## Inputs and source boundary

[Siraj, Chyba & Tremaine, §§2–4 and Table 1](https://arxiv.org/html/2508.14156v1)
specifies the likelihood and names all 46 objects at 80–400 AU. Its initial
740-object SBDB selection was made on 2025-05-14, with condition code <=6.
Any object with a resonant clone among 90 SBDynT realizations was excluded,
leaving 154 non-resonant objects. Only the outer 46 are listed. The original
solutions, complete 154-object list, clone draws/classifications and exact
position epoch are not supplied. Reconstructing today's 740-object analogue
would not recover that historical selection.

`refresh.py` fetches the public MPC distant-object file with an eight-megabyte
compressed cap, matches the **published identities**, and retains 46 rows.
The 2026-12-30 file is 1.21 MB compressed, with 10,438 entries. All 46 names
are present, remain between 80 and 400 AU, and currently have U<=6. This is
not an independent resonance classification. Bins use Table 1's barycentric
semimajor axes, not a newly selected set. Source URLs and hashes are archived.
The unlisted 108 objects at 50–80 AU cannot be reconstructed from Table 1.

## Method and fixed choices

`estimator.rs` implements Eq. 16 using beta = gamma*m. Maximization then has
three unconstrained components; the likelihood is concave. A damped Newton
iteration uses central finite differences and rejects downhill steps. The
concentration is profiled again at the invariable-plane null (i=1.6 deg,
node=107 deg), rather than retaining its best-plane value. The reported
sqrt(2 Delta log L) is the paper's statistic, **not a one-dimensional Gaussian
significance**. Its false alarm estimate uses two orientation parameters.

The supplied MPC elements are heliocentric, J2000 ecliptic, at JD2461200.5.
Kepler propagation to 2025-05-14 followed by adding the archived ERFA Sun
barycentric position/velocity gives the observed directions and poles. The
selection date is an explicit evaluation-epoch convention, not a claim that
the paper evaluated positions then. The native MPC epoch, 2026-06-09, is a
second fixed sensitivity case. Neither was selected by closeness to the paper.
Original SBDB orbital solutions and the original position epoch are required
before grading a like-for-like comparison. No multi-day clone integration
was started; the published outer sample already supplies the identities.

## Results

| Bin (AU) | N | Paper statistic | Replay at selection date | Native-epoch sensitivity |
|---|---:|---:|---:|---:|
| 80–200 | 33 | 2.52 | 2.38904 | 2.45059 |
| 200–400 | 13 | about 1 | 1.02971 | 1.11374 |
| 80–400 | 46 | 2.74 | 2.61910 | 2.71301 |

The wide-bin fit at the selection date has i=12.9584 deg, node=116.4570 deg,
gamma=14.8537 and false alarm probability 0.032392 (paper: about 0.02).
The 80–200 AU false alarm probability is 0.057628 (paper: about 0.04).
The epoch sensitivity alone moves that smaller bin across 0.05, illustrating
why a newer-orbit check is not the original measurement. Before this change,
no observational mean-plane likelihood was computed; 9.9 deg described an
assumed planet's forced-plane illustration, a different quantity.

Section 4 **does** state the approximate warp i~15 deg and node~120 deg;
the earlier shared report's claim that 15 deg could not be located was stale.
Those are broad descriptions, not exact per-bin point fits. The old 50–80 AU
illustration constants are now named the quiet band, not the measured warp.

An independent SciPy BFGS implementation with scaled Bessel functions and
three starts agrees with the Rust likelihood statistic within 3.4e-7 for all
six fits. Tests also check rotational invariance, geometric orthogonality,
and recovery of a known plane in a symmetric synthetic sample. The fetch
recipe was repeated. `reports/numerics/planet-y/results.json` records both
implementations; `check_estimator.py` reproduces the independent calculation.

Run: `cargo run --release -p p9-2025-planet-y --example mean_plane`.
