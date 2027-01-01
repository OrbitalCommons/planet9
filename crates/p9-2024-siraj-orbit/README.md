# Siraj, Chyba & Tremaine: orbit inference and final-fit check

The graded estimate remains the reduced, one-point-calibrated confinement model:
**5.53093 Earth masses versus the paper's 4.4**, a miss. It uses Brown (2017)'s
ten objects rather than the paper's twenty objects beyond 170 AU. Feeding the
calibration sample itself returns 4.4 by construction; that is not a reproduction.

## Verified final fitting step (not a graded result)

`fit_step::check_published_fit` uses the 58 plausible Table 2 simulations in the
[archived source tables](data/), excluding the explicitly implausible simulation
217. The input likelihoods were computed by the authors, not by this crate.
The source is [arXiv v2, Section IV](https://arxiv.org/html/2410.18170v2).

For each printed base-ten log likelihood l, the weight is proportional to
10^(l - max(l)). Weighted first and second central moments give the Gaussian
mean and covariance. This is Gaussian maximum likelihood for these weighted
points, not a least-squares quadratic fit to the log likelihoods and not a
uniform-grid posterior integral.

| Coordinate | Computed mean | Computed distribution width | Paper |
|---|---:|---:|---:|
| Mass (Earth masses) | 4.384634 | 1.144850 | 4.4 ± 1.1 |
| Semimajor axis (AU) | 287.217048 | 29.846868 | 290 ± 30 |
| Eccentricity | 0.294976 | 0.133040 | 0.29 ± 0.13 |
| Inclination (degrees) | 6.836446 | 4.982668 | 6.8 ± 5.0 |

All means and covariance entries agree at the printed precision. Distribution
widths are not standard errors of these weighted means. The export includes the
full covariance, input points, simulation IDs and normalized weights.

One discrepancy remains explicit: after fitting an additive log-likelihood
normalization, the mean squared residual is **0.380720 versus the paper's 0.39**.
It does not round to 0.39. Excluding the largest residual (simulation 237), without
refitting, gives **0.280535 versus 0.28**. The tests preserve this difference.
The printed likelihood precision and unspecified fitting details limit an exact
residual comparison; neither is established as the cause.

This checks the final fit of published likelihoods, not their independent
dynamical calculation. It does not replace `map_mass` in the ledger and does not
promote this entry to MATCH. The film labels the check separately from the
unchanged calibrated estimate. Reproduce with:

```sh
cargo test --release -p p9-2024-siraj-orbit
```
