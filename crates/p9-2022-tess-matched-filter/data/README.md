# Sector 5 detector geometry

`sector5_geometry.json` contains only derived metadata, not images or a raw
catalogue. Retrieved 2026-12-31 from public MAST TESSCut and JPL Horizons.
`refresh_geometry.py` documents/repeats each request (requires requests,
astropy, numpy); downloaded cutouts live only in memory. The committed
fixture is used offline by Rust. Refreshing may move the last decimals as
JPL orbit solutions or MAST processing versions change.

For each Table 1 object, request a 20×20-pixel cutout at its Rice & Laughlin
(2020) Table 1 sky position for TESS Sector 5. Keep the first and last finite
QUALITY=0 times, subtract TIMECORR from barycentric TIME and add BJDREFI;
convert TDB to TT before querying Horizons. Horizons observer centre is
`500@-95` (TESS); quantity 1 is astrometric RA/Dec in ICRF. Quantity 20 supplies
range for inspection, but is not used to tune the pixel shift. Store the
TESSCut TAN reference direction and the two-by-two matrix in degrees/pixel.
Rust projects the two sky directions onto that tangent plane and inverts the
matrix. Reference-pixel offsets cancel in the difference. Independent
Astropy WCS pixel differences are included solely as a validation comparator.

The cutout TAN WCS is a local approximation; it does not retain the full FFI
distortion or epoch-dependent pointing jitter. A 10×10 versus 20×20 TG422
cutout changes the horizontal displacement by less than 0.001 pixel. Do not
use a 2×2 cutout: the WCS fit at that size is ill-conditioned. The paper does
not state its exact time mask or astrometric catalogue solution. We select
quality-zero endpoints before comparison, without adjusting them to Table 1.
The reconstructed shifts agree with its integer nominal tracks to within one
pixel, but this is not a reproduction of its measured flux significances or
completeness curve.

Sources:
- Ganapathi (2022), Table 1: https://arxiv.org/abs/2209.09848
- Rice & Laughlin (2020), Table 1 coordinate inputs: https://arxiv.org/abs/2010.13791
- MAST TESSCut: https://mast.stsci.edu/tesscut/api/v0.1/astrocut
- JPL Horizons API: https://ssd.jpl.nasa.gov/api/horizons.api

The published shifts are comparison fields only. Neither they nor the
Astropy validation differences enter the Rust displacement calculation.
