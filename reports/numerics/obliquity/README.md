# Bailey et al. inclination convention and Figure 2 equation check

The main low-inclination offset is a coordinate error in our interface. The
old constructor takes Planet Nine's inclination to the **total orbital angular
momentum including Planet Nine**, whereas the surveyed/output angle was treated
as the mutual inclination to the giant planets. These are different angles.
The constructor now has an explicitly named mutual-inclination entry point,
and the survey, Bailey histories, Lai numerical comparison and preface call it.
No torque, integration timestep or solar-spin parameter has been fitted.

For opposite nodes and angular-momentum magnitudes Lg and L9, the old input beta
and the required mutual angle theta obey

    beta = atan2(Lg sin(theta), L9 + Lg cos(theta)).

Tests check the actual vector separation and cancellation of transverse angular
momentum, including a perturber with greater angular momentum than the giants.
The old constructor remains available for callers deliberately specifying the
inertial total-plane angle.

## Source and independent calculation

Source: [Bailey, Batygin & Brown 2016, v2](https://arxiv.org/abs/1607.03963v2),
Section III, Figure 2, Eqs. 1, 4–6 and Appendix. The Section III footnote explicitly
calls the inner wire's *instantaneous* plane the invariable plane. The paper's
“characteristic inclinations ... 15–30 degrees” is a summary, not a strict
minimum/maximum: its Figure 2 contours extend below 15 degrees.

The source bundle at `https://arxiv.org/src/1607.03963v2` contains:

- `ms_v7_arxiv.tex`: SHA256 `fa8eb098ad377a8341ff57525e1c1f9ea26293e315323ee6af8b1818dafc0e68`.
- `inc.pdf` (Figure 2): SHA256 `75bd15a728cd96ac35870850e511534b04eb587aa5f33a1f4bfc0d9655b2c48e`.

`equations.py` independently differentiates and integrates the paper's printed
truncated Hamiltonian, using the Appendix's explicit orbital minus sign and its
solar-spin equations. It uses the same canonical giant-planet masses and axes as
the crate, combines them by Eq. 1, and begins with the inner wire and solar spin
aligned. The outer angle is then the mutual angle. The 6-degree endpoint is
solved by bisection/Brent root finding; no contour value enters the calculation.
The finite-difference derivative check and a 100-fold tighter integration check
pass. The solar normalization is our capped 10-day to 25.4-day Skumanich law;
the paper specifies 10 days and the power law but does not fully specify its
onset normalization. This remains a model-input caveat.

Reproduce with NumPy/SciPy and the Rust crate:

```sh
cargo run --release -p p9-2016-obliquity --example contour_inputs > inputs.json
python3 reports/numerics/obliquity/equations.py inputs.json > cells.jsonl
```

The adjacent checked-in files record that calculation. The legacy and corrected
vector roots use 24 bisections, finer than the film's 0.02-degree obliquity target
tolerance. `fixed_required_deg` suppresses solar-spin evolution in the *paper*
model; it is a sensitivity check, not the production model.

Selected required inclinations, in degrees:

| Mass / a / e | Old total-plane output | Correct mutual output | Printed Hamiltonian |
|---|---:|---:|---:|
| 10 / 400 / 0.4 | 19.5450 | 22.5313 | 22.7851 |
| 15 / 400 / 0.4 | 12.7153 | 15.6624 | 15.9494 |
| 20 / 400 / 0.3 | 9.1801 | 12.1446 | 12.3571 |
| 20 / 400 / 0.4 | 9.5802 | 12.5513 | 12.8463 |
| 20 / 500 / 0.5 | 10.8649 | 14.4206 | 14.5390 |

Across all 14 bracketed audit cells, the corrected vector result differs from
the printed-Hamiltonian calculation by at most 0.57 degrees. This residual is
not removed or called an exact reproduction: our vector model retains full
inclination dependence, while the paper expands in the inner inclination and
uses a different solar-spin Hamiltonian. Both are explicit model differences.
A missing endpoint bracket is not proof that no interior root exists.

## Check against Figure 2's labelled contours

For an independent positional check, the native embedded raster plots in
`inc.pdf` have green plot interiors at pixels x=119..2438, y=40..2359 in their
2500x2463 images. These span a=400..900 AU and e=0.9..0.2. The PDF's vector
triangular arrowheads supply approximate label anchor positions. Evaluating the
printed equations at those positions gives:

| Mass | a (AU) | e | Printed contour label | Equation result (deg) |
|---|---:|---:|---:|---:|
| 10 | 610.9 | 0.7273 | 29 | 29.93 |
| 10 | 573.0 | 0.7077 | 27 | 27.47 |
| 15 | 644.9 | 0.7273 | 21 | 21.10 |
| 15 | 684.8 | 0.7440 | 23 | 23.00 |
| 15 | 724.7 | 0.7636 | 25 | 24.61 |
| 20 | 744.7 | 0.7776 | 18 | 17.91 |
| 20 | 776.6 | 0.7804 | 20 | 19.67 |
| 20 | 832.5 | 0.7804 | 25 | 24.32 |

Arrowheads are approximate annotations, **not exact sampled contour points**;
the sub-degree residuals are not a new graded MATCH. This check replaces the
previous unauditable statement that our cells were “2–4 degrees below by eye”.
The equation calculation at precisely specified cells is the stronger evidence
for the coordinate correction. The paper's own equations at (20,400,0.3) give
12.36 degrees, so interpreting its characteristic 15 as a strict minimum would
make the paper disagree with itself.

## Export and verdict impact

| Consumer | Before | After |
|---|---|---|
| Bailey film grid minimum / maximum | 9.1748 / 27.8516 deg | 12.1191 / 38.0469 deg |
| Bailey bracketed cells | 33 | 37 |
| Bailey nominal 30-degree orbit tilt | 3.13156 deg | 2.87456 deg |
| Lai numerical comparison tilt | 7.40772 deg | 6.17822 deg |
| Lai analytic comparison tilt | 6.42954 deg | unchanged |
| Preface solved illustrative inclination | 27.5 deg | 33.125 deg |

The search still brackets endpoints at input inclinations 5 and 50 degrees,
but those endpoints now have their documented *mutual* meaning. Some physical
roots are consequently newly bracketed; the maximum is not just a conversion
of the old maximum. The preface has a deliberately looser root tolerance than
the paper grid. The Lai graded precession-period coefficient is unchanged;
its plotted comparison now uses the same physical inclination on both sides.
No other consumer of the constructor exists outside the crate's own tests.

The ledger retains its existing characteristic-lower-end benchmark and remains
**DIFFERS**, with its limitations now explicit. On the original audit base `c2fe38b`, film totals were unchanged at
**38 match / 29 differ / 52 uncompared**. After merging the independent
Round-15 additions through `5e1455f`, the combined export/Python gate gives
**40 match / 32 differ / 47 uncompared**; this coordinate fix changes no verdict. This is an interface correction,
not a claim that characteristic prose is a strict physical bound or that our
vector model exactly reproduces the paper's Hamiltonian.

Validation: 20 crate tests, the anim-data explicit-miss test, strict Clippy for
both affected crates and all targets, the independent gradient/tighter-solver
checks, full anim-data regeneration, and 25 film Python tests. The changed
Bailey scene and its Adds beat, the Lai comparison and the preface obliquity
beat are checked at 12 frames each.
