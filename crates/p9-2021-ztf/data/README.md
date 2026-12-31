# ZTF spatial-depth audit

`refresh.py` derives a 49,152-byte float32 little-endian map from the ZTF-only
[CaltechDATA v1 archive](https://data.caltech.edu/records/w8rjd-z2291),
with source and derived checksums in `source.json`. Run it with Python,
requests, numpy and astropy. No raw catalogue is stored. The original correlated
100,000 orbital/physical inputs and separate held-out flags are shared through
`p9-core/data/bb21`; that directory documents its independent fetch recipe.
All 100,000 compact orbital/physical/ZTF-prior records were verified identical
between the original v1 and the shared v2 source.

The archive README specifies RING ordering; array length implies NSIDE=32.
Coordinates are equatorial J2000: the paper's Figure 1 uses RA/declination,
and `overview_map.pro` indexes `(90-dec, ra)`. The misleading IDL `coord='G'`
display option in `draw_mag_limits.pro` does not make the input Galactic:
its Galactic/ecliptic overlays are first converted to equatorial coordinates.
There are 2,281 positive depths, 144 zeros and 9,863 NaNs. Zero means no
positive threshold was supplied; NaN is missing calibration. Neither is
converted to a physical nondetection. The later v2/v3 maps combine surveys
and must not be substituted for this ZTF-only input.

We independently project the original input orbits at JD 2458270, subtract an
ERFA geocentric observer, compute reflected V magnitude from radius/albedo and
both distances, and compare to the local published threshold. This is a static
map diagnostic, **not** an independent reconstruction of the map, a simulation
of seven detections, or a full survey exclusion. No phase/light-time correction
is applied at this scale; the diagnostic does not follow motion across pixels.

The resulting 50,916 objects brighter than a mapped threshold (50.916%) are
not comparable to the paper's 56,173 linked objects. Objects below a 95%
threshold can still be detected. The archive supplies neither the nightly
asteroid detection/non-detection probability cube nor the synthetic detection
stream needed to repeat the paper's injection/linking calculation. The current
52.1243% calibrated forecast is retained as a reduced-model miss, not replaced
by a false map-based match. Reconstructing the nightly cube from the underlying
asteroid/transient records remains the next substantive step.

`cargo run --release -p p9-2021-ztf --example validate_map` writes
`validation.json`. Only this diagnostic executable reads held-out recovery
flags, after predictions exist. The confusion matrix is restricted to positive
map thresholds; the other rows remain unclassified. False negatives here mean
fainter-than-threshold objects nevertheless recovered by the authors; they do
not establish a failure of the published map or an independent recovery model.

The journal version (Brown & Batygin, AJ 163:102, sections 3, 5–6,
[DOI](https://doi.org/10.3847/1538-3881/ac32dd)) distinguishes 56,373 objects
with sufficient injected detections from 56,173 successfully linked objects.
The old 56.4% comparison rounded the former, not the latter. The ledger now
compares to 56.173%; its verdict remains DIFFERS. Legacy shared forecast tables
are unchanged here to avoid silently moving later-survey projections.
