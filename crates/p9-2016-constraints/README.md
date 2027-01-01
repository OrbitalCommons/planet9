# Brown & Batygin (2016): brightness is not joint coverage

Source: [arXiv:1603.05712v2](https://arxiv.org/html/1603.05712v2),
Sections IV–V and Figure 10. No author code was copied.

## What is computed

`physical_prior::sample_population` draws mass, semimajor axis, inclination,
argument of perihelion, physical perihelion longitude and albedo uniformly in
Section IV's intervals. Eccentricity follows the printed mass–semimajor-axis
relation. A small unphysical corner with negative eccentricity is rejected;
the retained distribution is thus the printed box conditioned on valid orbits.
Radius uses the paper's `[2.4 + 0.1 M] R_earth` relation, including its stated
extension to 20 Earth masses. The previous Neptune-anchored mass-radius law
was a different physical prior.

The direction 241 ± 15 degrees is the physical ecliptic longitude of perihelion,
not Ω+ω. The ascending node is computed from that direction and the other
angles. Shared core Kepler conversion supplies uniform mean-anomaly snapshots,
and shared reflected-light photometry gives V magnitudes at opposition
(geocentric distance r−1 AU; negligible phase). This random-time ensemble is
an explicitly chosen display distribution, not a posterior or the paper's
whole-path coverage statistic. The film exports 4,096 fixed-seed draws,
plots a regular 512-draw subset, and reports aphelion brightness quantiles.

The one-orbit demonstration retains an **illustrative V=21.5 threshold** only
to explain brightness and residence time. It is not a Pan-STARRS depth or an
inference about which locations were actually searched. Its angular fraction
uses uniform true anomaly; its time fraction separately integrates mean anomaly.

## Why the old ledger comparison was invalid

Published: roughly two-thirds excluded in Section V.7 by **joint** survey and
Saturn constraints, including the reach of ongoing DES/final PS1 analyses.
Before: 68.9% of the nominal orbit brighter than one V threshold, compared
as if it were that joint result. This was an unlike-quantity comparison, not
an established 2.2 percentage-point survey-coverage miss. The revised diagnostic
is context-only; the joint result remains uncomputed and cannot be a MATCH.
After: the illustrative angular brightness fraction is **69.1%**, not joint
coverage. The source-prior aphelion V magnitudes have 5th/50th/95th percentiles
**21.7019 / 23.8212 / 24.8684**. These quantiles describe the assumed prior,
not confidence limits on an inferred planet.

The corrected survey table retains native passbands and selection descriptions:
CRTS V=19.1 north / 18.6 south; PS1 transient g=21; PS1 moving r=22.5 with
its then-current 600-AU distance restriction; DES planned r=23.8. IR WISE
limits are no longer represented as V magnitudes. Section V.1 explicitly says
WISE supplies no useful constraint on this planet hypothesis. The plotting
test overlays only actual V-band rows on the V brightness curve.

A faithful joint coverage calculation needs the 2016 sky masks, spatial depth
and linking selection, consistent colour transformations and the contemporary
Saturn exclusion. A later DES or PS1 footprint, a flat band conversion or a
Boolean union fitted to two-thirds cannot replace those missing inputs.
The 320-system, 4-Gyr dynamical grid is not rerun here; merely constructing its
trial coordinates is not independent reproduction of the allowed parameter
region. Full-grid integration is outside the authorized single-run budget.

## Checks

Unit tests verify orbital bounds, valid eccentricities, reconstruction of the
physical perihelion direction, aphelion as the faintest phase, radius/brightness
behaviour and explicit band separation. Reduced dynamical tests remain enabled;
the full-scale ignored grid test is not run. The full film export and numerical quantiles are regenerated from the crate;
contact sheets and Python validation are recorded with the PR.
