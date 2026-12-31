# Published WISE tile selection, independently integrated

Source: Meisner et al., arXiv:1712.04950, sections 3.1 and 4.1–4.3.
The authors' original table is unavailable from its current host. This small
derived table comes from its public 2023-05-23 Internet Archive capture:

https://web.archive.org/web/20230523130658id_/https://faun.rc.fas.harvard.edu/ameisner/p9w1_3pi/p9w1_3pi-tiles.csv

refresh_tiles.py downloads that table in memory and writes only the compact
derived fields. Each tiles.json row is [coadd_id, RA_deg, Dec_deg, flags].
Coordinates are equatorial J2000, rounded to six decimals. Flag bits are:
1 = HIGH_BETA, 2 = HIGH_BG_DENS, 4 = DUST_ILLUM. A tile is retained only when
all three flags are zero. The flags are published selection inputs; we do
not regenerate the 2MASS source-density cut or transient/dust analysis.

The core constructs actual north/east-aligned TAN squares, 2048 pixels at
2.75 arcsec/pixel, at these positions and integrates their union. Overlaps
count once. Fibonacci equal-area quadrature gives 0.767690 at 100,000
directions, 0.7676475 at 400,000 and 0.767651 at one million. An independent
NumPy tangent-plane / KD-tree implementation agrees at one million.

This is not merely retained_tiles/total_tiles: 13,919/18,240 gives 0.763103.
That equal-tile-area approximation is close to the paper's 31,480 square
degrees / 76.3%, while the overlapping-square union is about 31,668 square
degrees / 76.765%. We retain that residual. The exact sub-tile ownership and
four external-galaxy ellipse parameters are not provided in the table;
the paper quotes 6.6 square degrees for the latter. Those omitted masks
alone do not explain the approximately 188-square-degree difference.
No tile width or boundary is adjusted to fit the published area.

A second public archived product, the authors' 700-AU completeness map,
has a nonzero area fraction of 0.767217 at nside=128, close to the geometric
union. It is a validation reference, not an independently reproduced depth:

https://web.archive.org/web/20241130082928id_/https://faun.rc.fas.harvard.edu/ameisner/p9w1_3pi/completeness_map_fullsky-0128.fits.gz

Its header omits coordinates and ordering. Testing all 18,240 tile centres
identifies ecliptic J2000 / RING: 99.9616% agreement with tile flags, versus
at most 82.35% for ICRS/Galactic or NESTED alternatives. We do not import
this inferred-frame map into the default model.

Uniform limiting depth, logistic recovery and the thermal/reflected models
remain reduced forecasts. Cadence, source filtering, orbit linkage,
distance-dependent parallactic smearing, detailed atmospheric spectra and
real injection/recovery completeness have not been reproduced.
