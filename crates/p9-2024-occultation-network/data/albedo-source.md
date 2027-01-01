# Murray (2023) albedo input and occultation-rate audit

Source: Zachary Murray, *Using neural networks to model Main Belt Asteroid
albedos as a function of their proper orbital elements*, PSJ 4, 90,
[paper](https://arxiv.org/html/2305.16392v1),
[catalogue DOI 10.5281/zenodo.7796841](https://zenodo.org/records/7796841),
CC-BY-4.0. Downloaded 2027-01-01 UTC. Gomes & Bernstein's
[Section 4.1](https://arxiv.org/html/2410.16348v2) explicitly cites this
albedo distribution. No network weights or implementation are copied.

The source `albedos_murray_2023.csv` has 585,174 rows and 90,498,134 bytes.
Archive MD5: `b9c1707fc81fb6dedc98809ce9e51b2f`.
SHA256: `df71e540280e23cc2594c930bfec903438a3c405205820b517d4268e6ac54f9b`.
Only the derived 118 KB table is committed, not the raw catalogue.

```sh
curl -L --fail 'https://zenodo.org/records/7796841/files/albedos_murray_2023.csv?download=1' -o /tmp/albedos_murray_2023.csv
python3 crates/p9-2024-occultation-network/tools/albedo_table.py /tmp/albedos_murray_2023.csv
```

The recipe requires NumPy and SciPy and checks the source MD5 and row count.
It bins proper semimajor axis at [2.1, 2.5, 2.82, 3.3] AU, eccentricity at
[0, 0.1, 0.2, 0.35], and inclination at [0, 5, 15, 30] degrees. These
boundaries cover the pre-existing synthetic orbit generator; they were fixed
before running the new forecast. 567,526 rows survive the support cuts and
positive intrinsic-scatter requirement. Eleven source rows have negative
`sigma_belt_vis`; one lies in this support and is excluded, not repaired.

Within each of the 27 cells, each catalogue row contributes equal weight to
a Gaussian in log10(pV), with mean `pred_vis` and standard deviation
`sigma_belt_vis`. The latter describes intrinsic diversity; `sigma_pred_vis`
is uncertainty in the mean and is not added as physical dispersion.
Each Gaussian is normalized below log10(pV)=0 (pV <= 1) before mixing.
The CDF uses 257 grid points from -6 to 0; midpoint checks against the
full Gaussian mixture bound its absolute CDF interpolation error below
0.000748. The largest omitted lower tail is
2.6e-20. Draws invert a linear interpolation of the CDF. Derived SHA256:
`3c12d11004cced25c046dbb0c95793bde58dc3548f7fb17d5161e344836001da`.

This is a declared sampling model for the published means/scatter, not a
claim to reconstruct Gomes's unprovided draws. Gaussian log scatter,
coarse cells, and using synthetic osculating elements to select a proper-
element cell remain approximations. The catalogue's observed population
weights need not equal an LSST-selected population. The source's orbit/albedo
correlation is retained only at cell resolution; no angular orbit phases are
supplied by this table.

## Paired configuration audit

`cargo run --release -p p9-2024-occultation-network --example albedo_audit`
runs 1000 orbits/population over ten years, drawing the full LSST population.
The array, stellar map, photon cut, shape noise, nuisance parameters and KBO
floor are unchanged. The old fixed-albedo case consumes the identical random
stream as before: 0.206223687 and 9.0% sky coverage are recovered. Changing
albedo adds a random draw, so these are paired configurations, not identical
individual event realizations. Additional seeds redraw the MBA orbits/events;
the Trojan control stays fixed to isolate the MBA change.

| Model / seed | Sum of population median events/clear hour | Mass sigma at 90% of sky (Earth masses) | Sky with 5-sigma detection |
|---|---:|---:|---:|
| Paper | 2000–3000 | <=0.125 | >90% |
| Fixed 0.10 / 241016348 (before) | 905.93 | 0.206224 | 9.00% |
| Catalogue / 241016348 (default after) | 882.68 | 0.205166 | 9.93% |
| Catalogue / 241016349 | 890.23 | 0.203993 | 11.23% |
| Catalogue / 241016350 | 937.70 | 0.197519 | 15.63% |

The rate column is the sum of separate MBA and Trojan medians, not a claimed
median of their summed hourly series. The raw per-population values and
counts are in `albedo-audit.csv`. For the default MBA run, 74.61 million
geometrically observable candidate events become 20.87 million photon-detected
events, involving 22.24 million telescope chords. Confusing events with chords
therefore cannot supply the missing factor of 2–3 in this configuration.

The four-case audit took about 30 seconds after compilation on six threads.
Albedo changes the baseline event rate by -2.6% and mass uncertainty by -0.5%:
it is not the dominant explanation for the rate miss in this model.
The ledger remains DIFFERS, with its unchanged default tolerance.

The old model's doubling-telescope experiment is a sensitivity test, not a
causal identification: changing event density can compensate for other
information losses. The unpublished MPC subset, colour-resolved Gaia map,
operational event code and full nuisance/ranging Fisher matrix still prevent
an exact comparison. No weather, detection threshold, star-density multiplier
or albedo weight was fitted to the paper's event rate or forecast.
