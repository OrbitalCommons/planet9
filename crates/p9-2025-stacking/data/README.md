# Real-exposure depth diagnostic

The old film forecast drew 3,000 independently resampled planets, combined three approximate survey models as independent probabilities, and assigned every accessible orbit 2,000 equally deep exposures. Its newly reachable share was 21.06248%. Those population and observing-history assumptions are replaced here, rather than tuning a depth to the paper's 18%.

## Population and selection

The physical inputs are the original correlated 100,000 BB21 orbits/radii/albedos in `p9-core/data/bb21`. `refresh.py` fetches the CC0 v3 [reference population](https://data.caltech.edu/records/8fjad-x7y61), verifies its SHA-256 and checks every physical row against the core archive. Its three earlier-survey flags define 21,740 remaining orbits; that published prior is an input, **not** a new reproduction of those searches. The archive's 78.260% union differs from the paper's rounded 78%, as documented in the PS1 source audit.

A fixed seed of 20250929 selects 64 survivors uniformly without replacement. The selection occurs before any exposure query or depth calculation. No seed, orbit, depth or threshold is selected to improve the result. The small sample is explicit: a Wilson 95% interval describes sampling uncertainty alone, conditional on the archived prior. It does not cover calibration errors, previous-survey uncertainty or the science/difference-image discrepancy.

## Public observing history

The [IRSA image API](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html) supplies epoch, filter, quality flag, limiting magnitude and TAN WCS. Each orbit's full six-year path is enclosed by a bounding query, then evaluated at the actual exposure times. We retain only chip intersections in filters g/r, with INFOBITS below 33554432 and finite plausible limiting magnitudes; duplicate product IDs are removed. A successful empty query gives zero visits. A failed query stops the recipe and never becomes a nondetection.

`source.json` records all query URLs, response hashes, compact-record hashes, the source population hash, software versions and assumptions. `exposures.bin` stores only selected intersections, in the documented 65-byte record format; no raw images or catalogues are committed. `sample.json` maps source row indices to byte offsets/counts. Query timestamps are UTC; stored integration timestamps are converted to TDB. Observer positions are Earth minus Sun from Astropy's built-in ERFA ephemeris, in equatorial AU.

The recipe solves Kepler's equation independently in NumPy, projects to the TAN plane and selects chip membership using double-precision metadata. Rust redoes propagation with canonical core functions and checks every archived intersection. Float32 WCS storage permits a 0.1-pixel boundary tolerance in this cross-check. We omit TPV distortion as the paper does. Light-time/aberration and topocentric observer corrections are also omitted here; this is a geometric footprint/photometry diagnostic, not astrometric recovery.

## Independent weighted depth

For each intersection the core computes reflected V magnitude including the H-G phase law (G=0.15 is an explicit unmeasured-body assumption). The paper's Makemake colours are V-r=0.24 and V-g=-0.37. [ZTF's documented MAGLIM](https://iopscience.iop.org/article/10.1088/1538-3873/aae8ac) is a five-sigma science-image estimate. With that limiting magnitude `m_lim`, a source of magnitude `m` contributes `SNR_i = 5 * 10^(0.4*(m_lim-m))`. The existing core matched-filter function combines independent exposures as `sqrt(sum(SNR_i^2))`.

[The paper](https://arxiv.org/html/2509.25428v1), Section VII, uses difference-image pixel variances estimated by a clipped MAD, seeing and colour-corrected zero points. Those quantities are not all in the public metadata table. **A science-image limiting magnitude cannot be called a reproduction of that noise calculation.** Correlated subtraction noise, masks and an actual recovery experiment are absent. Public-release coverage and our quality cut have not been shown to reproduce the authors' on-disk exposure set; a successful query is not proof that the two observing histories are identical. The ten-sigma local threshold is an expected-SNR forecast, not measured completeness.

Equivalent V limits in the figure refer to the stored catalogue epoch: a constant flux scaling that would make the same moving orbit reach SNR 10. An object with zero visits has a null limit and is not plotted at magnitude zero. The reported newly reachable share is `(21740/100000) * (reached/64)`, not the fraction of the surviving sample alone. The forecast targets the same newly reachable share, with an explicitly reduced noise model. The ledger remains DIFFERS; this sampling interval is not a full uncertainty interval for that model.

The old crate also assigned a 27th-magnitude forecast to ZTF. The paper attributes that to a single night of dense Rubin observations. The renamed published constant and film label correct this. Its stated 18% is a prospective reach, not an accomplished exclusion; the old ledger's “22% of previous survivors” was also incorrect (22% was the remaining total population).

## Regeneration and checks

Run `python3 refresh.py --cache /tmp/p9-stacking-cache` with NumPy and Astropy. Raw query responses stay in the external cache, and each is checksummed. Refreshing public metadata later may produce a different archive version; inspect and document that difference. Then run `cargo run --release -p p9-2025-stacking --example metadata` with a per-worktree CARGO_TARGET_DIR. The fixture is capped below 9 MB; the recipe fails rather than silently thinning observations.

All 64 selected queries completed: 47,112 image intersections, 41 sampled survivors above SNR 10 and 9 with no usable images. The conditional share is 64.0625%, giving **13.9271875% of the original population**, versus the paper's **18%**. The sampling-only 95% interval is **11.265853–16.242301%**, below the published point. This is a miss, not an improved agreement claim; model uncertainty is larger than this interval represents.

`check.py` independently solves Kepler's equation in NumPy and recomputes the phase law, colours and weighted SNR against the Rust example. All 55 nonempty orbits agree to a maximum relative SNR difference of **2.26e-12**. An initial check used rounded phase coefficients and differed by 1.8e-4; using the documented three-decimal H-G coefficients resolved that numerical-convention mismatch without changing the Rust prediction. Rust uses the existing universal-variable Kepler drift, independently checking the recipe's orbital-element solver.

The compact archive is **3,062,280 bytes**. Seven crate tests pass, including the independent chip-membership check and finite-sample interval behavior; no test is weakened to accept the paper's target.
