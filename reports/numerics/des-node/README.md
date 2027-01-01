# DES node convention and null-calibration audit

This follows the full sixteen-object replay. Its node p-value differs from
[Bernardinelli et al., §5.2](https://arxiv.org/html/2109.03758v1): 0.144589
versus 0.9514. No production formula or graded verdict changes in this audit.
The tests below check explicit candidate errors rather than selecting a
convention that moves the result toward the published value.

## Frames, angles and footprint

- The journal's Cartesian state columns are equatorial. Rotating their angular
  momenta to J2000 ecliptic reproduces the published node of every extreme TNO;
  the observed node column is therefore ecliptic, as the replay assumes.
  Scoring the deliberately wrong equatorial observed nodes against the ecliptic
  null drives p lower, not toward the paper's 0.9514.
- Clone nodes are the newly drawn barycentric ecliptic nodes, not copied object
  nodes or nodes inferred after heliocentric conversion. A Rust regression
  checks plane normals and an elements round trip at seven angles including
  0/360. Exposure positions alone rotate to equatorial coordinates for matching
  the real DES footprint.
- Jointly shifting the observed angles and conditional histograms by 1, 90,
  180 or 359 degrees leaves Kuiper V unchanged to floating-point precision.
- Each object's detected-clone distribution is normalized before mixing; the
  footprint's strong node preference is present in the null. Ignoring that
  preference is an explicit negative control, not an alternative fit.
- A near-TNO regression compares the exposure spatial index with a full scan
  at three node geometries and requires real detections; both return exactly
  the same observations. No index omission was found in these controls.

The independent Python Kuiper implementation reproduces all three original
statistics and their Monte Carlo p-values. An asymptotic library estimate also
puts the node p near 0.14, so the large discrepancy is not an obvious p-value
conversion error.

## Independent replay control

The original seed 2021 histograms define the null. A second run uses seed
22021 with the same fixed million clones per object (16 million total), real
exposures and selection. No observed target probability enters either run.
From the held-out detected distribution, 20,000 synthetic 16-object catalogues
are sampled and transformed through the original null. Input angular draws
are isotropic (uniform omega, node and mean anomaly at the fixed object a,e,i);
the detected angles need not be uniform. The **resulting p-values** should be.

The primary control samples the equal-weight mixture independently, matching
the iid-mixture null used by the published-style Kuiper calculation. A
one-per-object control is also reported separately: fixing one draw from each
component is a stratified, non-identical null and need not have exactly the
same calibration. The same-distribution smoke check is not presented as an
independent replay.

| Angle | Held-out p mean | Fraction p<0.05 | KS D from uniform | KS p |
|---|---:|---:|---:|---:|
| omega | 0.49563 | 0.04975 | 0.01122 | 0.01294 |
| Omega | 0.49569 | 0.04990 | 0.00942 | 0.05697 |
| varpi | 0.49151 | 0.05260 | 0.01509 | 0.000219 |

The node control is approximately flat (998 of 20,000 below 0.05; binomial
standard error 0.00154), but this is not a claim of perfect calibration.
Its ten decile counts are 2005, 2046, 2013, 2044, 1987, 2009, 2071, 1967,
1973, 1885. At 20,000 trials, omega and varpi reject exact uniformity. The
training and held-out CDFs differ by up to 0.0166, 0.0163 and 0.0265,
respectively; finite conditional samples therefore remain a measurable
limitation. This audit does not establish that every residual calibration
error comes from finite counts. The node one-per-object control is also
slightly conservative (4.525% below 0.05), and does reject exact uniformity
(KS p=3.74e-5). Neither should be hidden behind the successful smoke check.

For comparison, **ignoring the footprint** makes 77.69% of the node control
catalogues appear significant at 0.05 (mean p=0.04369). Thus a missing node
preference in the null is not what this replay does. The largest reconstructed
frame error is 9.71e-5 degrees; wrong-frame observed nodes give p=0.000570.
Wrap-invariance errors are at most 1.03e-15 in V.

## What remains unexplained

| Angle | Paper p | Original Rust replay | Held-out Rust replay |
|---|---:|---:|---:|
| omega | 0.9224 | 0.925331 | 0.903681 |
| Omega | 0.9514 | 0.144589 | 0.133339 |
| varpi | 0.8788 | 0.937801 | 0.888081 |

The independent Python 200,000-draw reference gives node p=0.14520 / 0.13125
for the same original/held-out V values (Rust uses 100,000 draws). These
small Monte Carlo differences do not explain the paper's 0.9514. The second
fixed seed changes the node CDF, but preserves the large disagreement.
No frame, object/clone angle swap, 0/360 wrap or omitted-footprint bug was
isolated. This is a **negative trace**, not proof the full pipeline is correct.
Original colour inputs, the author's exact selection realization and null
construction are still needed for a definitive like-for-like diagnosis.
The ledger remains context-only and retains the original archived replay.

## Reproduction and validation

The held-out run used six Rayon threads and took 20m17s including a 36s build
on a busy host; 114–2603 clones per object survived. Only derived histograms
are retained (~56 kB), not the 16 million trial orbits. `source.json` records
input/executable/raw and compact-result checksums. Its science code is
unchanged from the original replay. New Rust code consists only of two
regressions. Both DES crates pass tests and strict Clippy.

Run the fixed holdout with:

```sh
RAYON_NUM_THREADS=6 cargo run --release -p p9-2021-des-catalog --example replay -- 1000000 22021
```

Run `audit.py --holdout holdout.json --fits y6_paper_table.fits` using numpy,
scipy and astropy; the journal table URL is in `source.json`. The output
hash describes the exact serialization supplied; compacting integer arrays
changes bytes but not JSON values. `results.json` contains every control,
including failures and all 16 frame checks. The DES gauge label is shortened
to “DES replay”; the result row continues to identify its exploratory status.
