# Cowley encounter reconstruction

Source: [arXiv:1701.07711v1](https://arxiv.org/pdf/1701.07711), pp. 6–10,
Tables 1–3 and Figures 2–4. Run `cargo run --release -p
p9-2017-planet-x-audit` for corrected runs, `-- --baseline` for the old setup.

## What was wrong and what is now computed

The old implementation missed the explicit August 28, 1992 start on p. 7
and used December 21. It also stopped 20 Julian years later, before its
encounter. This was our reading error. It is now corrected using archived
DE441 states at the stated epoch and the unmodified Table 2 Planet X vector.

The corrected calculation evolves all eight planets and Planet X, including
solar recoil, through 2012-12-21 and another year to find closest approach.
It computes osculating periods relative to the Sun, with a matched run without
Planet X. A direct pairwise Newtonian velocity-Verlet implementation supplies
an independent check on p9-core Wisdom–Holman. At 0.03125 d their four period
differences agree within 0.005 d. This is numerical convergence, not paper
agreement. No collision targeting, phase fitting or choice of a stopping time
to match a period has been performed.

| Table 3 delta period (d) | Published | Old | Corrected WH, 0.03125 d | Ratio |
|---|---:|---:|---:|---:|
| Mercury | 0.11 | -0.00015008 | 0.00229601 | 0.020873 |
| Venus | 0.30 | -0.00473889 | 0.26733325 | 0.891111 |
| Earth | 31.7 | -0.04014263 | 19.49309672 | 0.614924 |
| Mars | -3.10 | 0.76737222 | -2.97767566 | 0.960541 |

Only Mars matches the pre-existing 5% tolerance. Venus's published
225.2−224.7 is 0.50, inconsistent with its listed 0.30. Against 0.50 the
corrected result is 0.53467 times the table arithmetic, also a miss.

## Why exact Table 3 is still underdetermined

1. The nearest Earth encounter from the literal rounded state is 0.0186052 AU
   on day 7402.75, **17.25 days before** the named endpoint, not a collision.
   Perihelion occurs on day 7408.53125 at 0.962152 AU. At the calendar endpoint
   Earth is 0.133354 AU away. Its period change at closest approach is
   −87.3234 d, whereas the later endpoint gives +19.4931 d. Thus the missing
   exact stopping event is material, not just a date-label discrepancy.
2. A precision audit varies each printed x,y,vx,vy by half its last digit,
   independently, without selecting any successful case. The 16 corners give
   two-body perihelion times 7400.60–7434.40 d and q=0.94440–0.96935 AU.
   Table 2 is insufficiently precise to prescribe an Earth collision. Table 1
   itself rounds e to .996; a=234.9 with that e implies q=.9396 AU, not 1 AU.
3. Figure 2 labels a generic equatorial plane, and Figure 3 shows projected
   axes but no sky direction/axis epoch or identifiable planetary positions.
   The Sun-parent rectangular coordinates are most naturally tested as
   ecliptic; using Earth J2000 equatorial axes instead gives Earth delta
   −3.42538 d and closest distance .343869 AU. This is a sensitivity case,
   not a second claimed reconstruction or a fitted frame.
4. The paper starts from an existing AstroGrav Solar System and first evolves
   it from AD 212; it does not publish that file, its initial planet vectors,
   a named software version or final full-precision perturber state.
   Modern DE441 data are explicit replacements, not recovered original data.
5. Section 4.1 says AstroGrav interpolates a Keplerian solution in its period
   reporting. Plain Verlet at the printed 10 d is not converged (our Mercury
   becomes unbound), while the paper retains a bound Mercury. Its internal
   stepping/interpolation cannot be inferred from the stated output step.
   We do not copy that numerical instability into the accepted result.
6. Current [AstroGrav orbit settings](http://www.astrograv.co.uk/Documents/AstroGrav-Help/Menus/Tools/CalculateOrbits.html)
   distinguish parent-only and interior-barycentre element calculations.
   [Rectangular elements](http://www.astrograv.co.uk/Documents/AstroGrav-Help/Data-Elements/Rectangular-Elements.html)
   are parent-relative. These 5.4.3 docs (accessed 2026-12-31) do not establish
   the historical version/settings. The paper does not specify that choice.

Needed for exact comparison: the authors' original `.ast` file, unrounded
Planet X state, exact output/stopping timestamp and the AstroGrav version and
orbital-element settings. Lunar dynamics and software-specific relativistic
corrections are also absent in this Newtonian barycentre reconstruction;
it is not a bit-for-bit reproduction of AstroGrav. The identified date and
collision-state problems already prevent a matched Table 3 comparison.

The optional full-resolution test is actually run with
`cargo test --release -p p9-2017-planet-x-audit -- --ignored --nocapture`.
