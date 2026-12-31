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
