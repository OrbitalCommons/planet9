# SD106: frame, planet set and orbit epoch

Chen et al. [Section II](https://arxiv.org/html/2209.13089v1#S2) explicitly calls its best-fit elements heliocentric. Our clone sampler and initializer instead treated them as barycentric and subtracted the Sun's barycentric state. The correction uses GM_SUN and the direct heliocentric Cartesian conversion; output elements remain barycentric for diagnostic continuity. A regression checks the actual starting Cartesian state and its transformed diagnostic elements.

Section III's no-extra-planet run uses all four giants, a 180-day step, 1000 covariance clones for 1 Gyr and 10000 AU ejection. Our giant set/step/cut agree; the independent-Gaussian clone approximation, reduced 320 Myr nominal run and WHM rather than MERCURY remain explicit differences. The later hypothetical-planet experiment uses a different 400-day step; it does not define the quoted ~100 Myr oscillation.

The text supplies a pericentre-passage time, not an osculating epoch. The source bundle adds a clue, not a complete initial state: a commented-out distance sentence places an old 47.067 AU barycentric distance at JD 2456543.7. It does not identify that date as the best-fit elements' epoch or the integration start, and calls the distance no longer current. No covariance or initial-state data file is in the bundle. We therefore retain J2000 as an explicit assumption, not an orbfit convention or a recovered author epoch. The actual MERCURY initial state remains needed for an exact comparison.

Source: https://arxiv.org/src/2209.13089v1, SHA256 `6d2d5780749d5d70eebf217823fa1b08f92d9d641908f52ac47484f7f7bf682c`. `narda.tex` SHA256 `4d74bd6b23b1f1b40a248ec4848453996792cf7a340c3d46da1c7fa4b050b374`; relevant comment immediately after the Section II elements. Source was read as text; no bundled build scripts executed. Only v1 is listed in the version history.

## Controlled rerun

Same four giants, 180-day step, one nominal orbit, 320 Myr and 200 sample
intervals; only the heliocentric-input interpretation changed. The new run
completed in **586.2 seconds on one thread**, with clean source provenance at
`4965c06`. No parameter was fitted to the published period.

| Quantity | Superseded barycentric input | Correct heliocentric input |
|---|---:|---:|
| Fitted nodal period | 262.2921 Myr | 302.3870 Myr |
| Ecliptic inclination range | 4.3319–7.7398° | 4.1042–7.3462° |
| Maximum perihelion change | 0.17940 AU | 0.06590 AU |
| Initial barycentric semimajor axis | 354.2300 AU | 331.2446 AU |
| Final barycentric semimajor axis | 305.0761 AU | 320.9209 AU |
| Survives | yes | yes |

The correct input is **heliocentric a=354.23 AU**; 331.2446 AU is its initial
*barycentric diagnostic*, not a substituted paper input. This distinction is
verified by the starting-state regression.

![Before and after histories](low-inclination/history.svg)

The known frame error is fixed, but the period discrepancy worsens rather than
closing. Published / before / after is approximately **100 / 262.29 / 302.39
Myr**. The existing 20% benchmark remains DIFFERS, and its residual remains
UNTRACED. The paper describes inclination oscillations without a specified
estimator; our number is a least-squares slope of unwrapped node angle about
the giant planets' invariable pole. The unknown epoch/covariance, integrator
and period-estimator differences remain limitations, not established causes.

## Archive and verification

The canonical writer regenerated
`crates/p9-anim-data/data/p9-2022-low-inclination/best_fit_320myr.json`, including
clean source commit, input-frame/epoch assumptions, checksum and runtime.
The earlier archive remains available in Git; its 262 Myr figure is explicitly
superseded in the crate, ledger and audit reports. The new export test checks
survival, perihelion and inclination limits against the fresh archive, pins our
own 302.387 Myr output at 0.1%, and separately asserts the miss to the paper's
~100 Myr. That numerical regression is not a paper-agreement test.

The ignored headline integration retains those same physical checks and now
uses the new own-output pin; the expensive trajectory was run once through the
canonical archive writer, not rerun merely to repeat the same pure assertions.
The active crate tests, export test and strict Clippy are checked separately.

To recreate the comparison plot, retrieve the old archive from the parent of
`4965c06`, then pass the two archive files to
`reports/numerics/low-inclination/plot_history.py`. The plot reads Rust-computed
histories and performs only unit conversions.


The full export and 25 Python tests pass on the merged Round-15 baseline.
The film remains at **40 match / 32 differ / 47 uncompared**: this correction
changes the low-inclination number, not its verdict. Both affected beats are
checked at 12 frames, including the assumed epoch and shorter run labels.
