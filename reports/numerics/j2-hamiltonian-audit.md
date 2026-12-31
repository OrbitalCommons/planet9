# J2 Hamiltonian audit — 2026-12-31

Recommendation: **land with changes**, using the successor PR based on #282.
The coefficient and inclination dependence in #282 are correct; main is wrong.
The successor strengthens the tests and clarifies the two different inclination
angles. Neither #282 nor issue #206 was merged or closed by this audit. The
issue's old comment saying it was merged is inconsistent with the open PR and
main's actual `-1.5` implementation.

## Independent derivation

Reference: Alfriend & Schaub (2000), *Dynamics and Control of Spacecraft
Formations: Challenges and Some Solutions*, Journal of the Astronautical
Sciences 48, 249–267, [Eq. (22)](https://hanspeterschaub.info/PapersPrivate/Battin.pdf#page=9).
Their normalized averaged energy uses epsilon = -J2; restoring dimensions gives
the coefficient below. Their Eqs. (4)–(5) also distinguish apsidal and nodal
rates.

For a circular interior ring of radius b, averaging the exterior multipole
expansion over its azimuth gives the quadrupole perturbation
`δΦ = G m b² P2(z/r)/(2r³)`. Summing the rings defines the code's
`J = J2_eff = (1/2) Σ (m_j/M_sun) a_j²`, with units AU². Thus
`δΦ = μ J P2(z/r)/r³`, not a dimensionless J2 unless divided by a reference
radius squared.

On a Kepler ellipse, `z/r = sin(i) sin(ω+f)`, `r = a η²/(1+e cos f)`,
`η = sqrt(1-e²)`, and `dM/df = η³/(1+e cos f)²`. Integrating over true anomaly
therefore leaves the average of `P2(sin(i) sin(ω+f)) (1+e cos f)`.
The terms odd in f vanish and the squared sine averages to one half. Hence

```
<H_J2> = -μ J (3 cos²i - 1) / (4 a³ η³).
```

At i = 0 this is `-μJ/(2a³η³)`, one third of main's magnitude. Along the
coplanar family, differentiation with respect to `G = sqrt(μa) η` yields
`(3/2) n J/[a²(1-e²)²]`, the existing `precession_rate_j2`. This is the
coplanar longitude-of-perihelion rate: it must not be confused with a general
Delaunay derivative at fixed vertical action. In general
`dotω = (3/4)nJ(5cos²i-1)/(a²η⁴)` and
`dotΩ = -(3/2)nJcos(i)/(a²η⁴)`.

The Hamiltonian perturbation crosses zero at `acos(1/sqrt(3)) = 54.7356°`.
That is **not** the critical inclination `acos(1/sqrt(5)) = 63.4349°` where
`dotω` vanishes. These statements assume the giant rings share the reference
plane; this change does not introduce distinct giant-planet and P9 planes.

For the actual constants, `J = 0.057253173514951385 AU²`. At a = 300 AU,
e = 0.5, the isolated term in AU²/day² is:

| inclination | main | corrected |
| --- | ---: | ---: |
| 0° | -1.4490989681034016e-12 | -4.830329893678005e-13 |
| 90° | -1.4490989681034016e-12 | +2.4151649468390025e-13 |

## Impact inventory

Only **p9-2017-dynamics** has numerical outputs that move from this patch:
`secular_hamiltonian`, the Hamiltonian values in `compute_phase_portrait` and
`compute_theta_portrait`, and plots rendered from them. The angular stationary
points tested by `find_equilibria` stay at symmetry angles because the J2 term
is independent of Δϖ; this does not establish unchanged eccentricity equilibria
or island sizes. Direct N-body trajectories and resonance-width calculations
use different functions and do not change.

Cargo manifests and all `p9_2017_dynamics::` imports were inspected. The only
external Rust consumer is **p9-anim-data**, but none of its call paths reaches
the changed function:

- Its dynamics and Kuiper-belt portraits already use the exact numerical P9
  ring average and the correct coplanar `-0.5 μJ/(a³η³)` term locally.
- The secular-resonance export imports only parameters and `octupole_term`.
- Preface mechanism/dynamics exports use the unchanged J2 coefficient and
  precession-rate functions.

Thus no film number, ledger verdict, or other paper crate's output moves.
The similarly named functions in other crates are not callers of this one.
This is a static call-path result, not a claimed rerun of every export.

## Validation and changes to #282

The original commit `10a3318` was cherry-picked onto current main `c6f445b`
in an isolated local branch; it applied cleanly. Ordinary release tests for
p9-2017-dynamics and its only external consumer p9-anim-data passed. Ignored
multi-hour integrations were not rerun: their force law is unchanged.

The old derivative test constructed the expected formula in a closure and never
called `secular_hamiltonian`, so it could pass while production remained wrong.
The replacement differentiates the actual production function with P9 and
frame terms disabled, and checks the signed rate. A second independent test
numerically time-averages the **unaveraged** J2 potential over eccentric orbits
at five inclinations. The angle test now uses the exact energy-zero angle and
names it correctly. Reintroducing main's old term makes the derivative,
energy-zero, and orbit-average checks fail. The corrected code passes the
release suites and Clippy with warnings denied. No original branch was pushed.
