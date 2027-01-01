# Integrated spacecraft comparisons, without figure digitising

The force integrations already tested by the reproduction crate are now exported
by `integrated::compute()` and anim-data. The output includes both three-body
cases, four impact parameters, four speeds, and magnetic/drag/radiation/giant
ratios. No plotted point was digitized or used as a fitted target.

## The graded statement

[Koprucu & Tekin §6](https://arxiv.org/html/2309.11863v2) says the integrated
magnetic angular deflection is below the detection threshold; §2 gives that
threshold as 1e-9 rad. Our largest transverse magnetic deflection over the
paper's sampled speed range is **1.21924e-13 rad**. This is an upper-bound
comparison, not agreement with a printed point estimate. It replaces the
ungraded two-body formula evaluation (1.23e-8 rad versus about 1e-8 rad).
Only this integrated bound is graded; it does not validate the entire mission.

The integration is the existing linearised Encke/RK4 calculation along the
Sun-bound nominal path, with case B geometry, the printed spacecraft and
magnetic parameters, and the ±150 AU measurement window. Its transverse
observable is a change in velocity direction, as documented in `flyby.rs`.
No force, integrator, step, geometry or measurement definition was altered.

## Other results remain explicit

- Three-body/two-body ratios are exported for cases A/B, impact parameters
  30/50/100/150 AU and speeds 15/30/45/63.2411 AU/yr. At case B, 50 AU, two
  high-speed points remain slightly below one, contrary to the paper's
  qualitative ordering. The existing test still records that partial miss.
- The §4 text describes the outer planets as about one order weaker. The
  four tested stationary longitudes give phase-dependent ratios from 0.00788
  to 0.10252 over the speed grid. Their per-speed maxima are 0.08077–0.10252.
  All phases are exported; no maximum is silently selected as a fitted point.
  The paper does not specify their longitudes, so this approximate scale is
  not the graded quantity.
- Transverse and full-vector drag/radiation ratios are separate. Full-vector
  drag/P9 rises from 9.04 to 181.35 because the P9 signal falls; the drag
  displacement itself remains nearly constant. The paper's reported drag
  speed trend remains a miss. This ratio must not be misread as reproducing
  that trend.
- Eq. 15's two-body value and the general-relativistic order calculations
  remain formula checks; none is promoted to an independent MATCH.

`results.json` is the direct reproduction-crate output. Repeat with
`cargo run --release -p p9-2023-small-spacecraft --example integrated`.
The original headline tests (including the two recorded misses) remain
unchanged. The scene now draws integrated magnetic and planetary curves,
plus geometry-dependent three-body ratios, and states the remaining misses.
