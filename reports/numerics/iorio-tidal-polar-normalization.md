# Iorio 2009: the polar normalization does not follow the printed inputs

[arXiv:0904.1562v4](https://arxiv.org/abs/0904.1562v4), Table 2 attributes its
polar distances to Eqs. (20), (37), and Table 1. Table 1 gives Mars +0.1 ±
0.5 mas/cy. The polar response is retrograde, so its signed allowance is 0.4.
Literal printed Eqs. (20)+(37), with J2000 Mars elements, give a coefficient
−163.392092 days, versus −162.590175 from the independently force-averaged
physical model. For an Earth mass:

| allowance, mas/cy | literal printed distance, AU |
|---|---:|
| 0.4, signed negative endpoint | 139.848703 |
| 0.5, uncertainty alone | 129.824036 |
| 0.6, maximum absolute endpoint | 122.169095 |

None rounds to Table 2's 147 AU. Correcting the Eq. (37) sign and including
the node term gives 139.619538 AU, only 0.164% below the literal result.
The paper's rounded arcsecond/century conversion changes a distance by less
than 1%, also insufficient. The paper does not print its orbital elements;
we use the documented JPL J2000 values, not tune them to the table.

Inverting every Table 2 row using the physical model gives allowed rate
magnitudes 0.341034 (Mars), 0.342726 (Earth), 0.339928 (Jupiter), 0.339628
(80 Jupiters), 0.339389 (half Sun), and 0.339363 (Sun) mas/cy. The roughly
0.34 normalization is a diagnostic of the table, not an independently
published input. Its historical cause is unavailable.

Classification after trace: **PAPER-INTERNAL** for the mismatch with the
printed equations and precession allowance; the provenance of the smaller
implicit allowance remains unknown. The 139.62-versus-147 ledger miss stays.
No force law, normalization, tolerance, or exported value changed.

The example `polar_normalization` prints all six rows for all three allowance
conventions. The new regression confirms that literal printed equations do
not close the gap, while the existing direct-integration/Gauss-average tests
continue to check the physical implementation.

## Version history (source follow-up)

All four arXiv versions were read. v1 (9 Apr 2009) is a different
calculation, a constant uniform acceleration, with bounds of 250 AU (Mars
mass) and 750 AU (Earth mass). Table 1 is identical in v1 to v4.

| | v2, 14 Apr 2009 | v3, 17 May 2009, and v4 |
|---|---|---|
| force | Hooke term only | Hooke term plus the term directed at X |
| equation for the table | eq. (12), (3/2) K sqrt(1-e²)/n | eq. (20) (the same) and eq. (37), z axis |
| allowance, as worded | "the value of Table 1 for Mars" | "the maximum value of the extra-precession of the perihelion of Mars, according to Table 1" |
| Mars, Earth, Jupiter | 62, 130, 886 | 70, 147, 1,006 |
| 80 M_J, 0.5 M_sun, Sun | 3,817, 7,139, 8,995 | 4,336, 8,113, 10,222 |

v2 follows from its inputs. With the Hooke coefficient (163.290558 days for
the J2000 Mars elements) and the Mars uncertainty alone, 0.5 mas/cy, we get
61.71, 129.80, 885.85, 3817.00, 7140.24 and 8996.14 AU, and 3735.77 and
3793.82 AU for the 75 M_J and 0.075 M_sun values v2 also quotes (3,736 and
3,793). The largest difference is 1.3 AU.

v3 is v2 rescaled. The cube of v3/v2, which is the factor by which each
bound on K tightened, is 1.4392 (Mars), 1.4458 (Earth), 1.4638 (Jupiter),
1.4659 (80 M_J), 1.4677 (0.5 M_sun) and 1.4676 (Sun); the first two are
limited by two- and three-figure rounding. A factor of 1.4677 on an
allowance of 0.5 is 0.3407 mas/cy under the Hooke coefficient, 0.3392 under
the force-averaged one: the 0.34 found above.

Neither change v3 states produces it:

| reading of v3 | Earth, AU | relative to v2 |
|---|---:|---:|
| eq. (20)+(37), "maximum value" = 0.1 + 0.5 = 0.6 | 122.17 | 0.941 |
| eq. (20)+(37), uncertainty alone, 0.5 | 129.82 | 1.000 |
| eq. (20)+(37), signed negative end, 0.4 | 139.85 | 1.077 |
| Table 2 | 147 | 1.131 (1.1364 on the Sun row) |

Eq. (37) is proportional to sin²I = 0.00104 and changes the coefficient by
0.06%. Also tried, outside the crate and without a match within 1%: eq. (37)
with Mars' equatorial elements (I = 24.68°), either sign of its cos 2ω term,
either relative sign of eqs. (20) and (37), the argument-of-perihelion rate
in place of the longitude-of-perihelion rate, and the caption's rounded
conversion 1 arcsec/cy = 1.5e-15 s⁻¹ (2.4% in rate). The nearest, equatorial
elements with the two terms added in magnitude at 0.5 mas/cy, gives 149.2 AU
for the Earth and 1.1% too much on the Sun row, whose printed figures agree
with each other to 0.01%.

Classification unchanged, **PAPER-INTERNAL**, with a sharper statement: the
z-axis table of v3/v4 is the Hooke-only table of v2 (which Table 1 does
produce) multiplied by 1.136, and that factor does not follow from the
equations and allowance v3 prints. Its origin is still unknown. The ledger
miss, 139.62 against 147 AU, stays. Regressions:
`v2_table_follows_from_hooke_and_the_mars_uncertainty` and
`v3_table_is_the_v2_table_rescaled_and_no_stated_change_explains_it`.
