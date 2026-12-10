# Scene equation reference (manim MathTex, raw-string form)

Authoritative LaTeX for each scene's governing relation(s). Use with the house
style: `layout.equation(r"...")` (inline, accent colour) or
`layout.equation_card(r"...")` (the "hero" feature equation on a faint card).
Show feature equations reading-paced via `layout.show_equation(self, mob)`.
A "—" means the scene is visual; no new equation required (keep any it has).

## Preface
- **P00Hook** — —
- **P01Ellipse** — `F = \dfrac{G M_\odot\, m}{r^2}` ; `v^2 = G M_\odot\left(\dfrac{2}{r}-\dfrac{1}{a}\right)` (one card each, beside the launch paths)
- **P02KeplerLaws** — `P^2 = a^3` (equal areas are shown as wedges, not written)
- **P03Elements** — `\varpi = \Omega + \omega` (with 2012 VP113's own angles substituted)
- **P04Geography** — —
- **P05Clustering** — `\bar R = \dfrac{\text{length}}{N}` (the head-to-tail sum of the perihelion arrows)
- **P06Precession** — `\dot\varpi \propto \dfrac{1}{a^{7/2}\,(1-e^2)^2}` (beside the period plot)
- **P07Resonance** — `P_{\rm body} / P_{\rm planet}` (a live ratio readout; no resonant-angle formula)
- **P08Rings** — `\dfrac{dG}{dt} = -\dfrac{\partial H}{\partial\,\Delta\varpi}` (one term, beside the torque plot)
- **P08Island**, **P08Herding** — —
- **P09ReflectedLight** — `F \propto p\,R^2 \times \dfrac{1}{r^2} \times \dfrac{1}{\Delta^2} \approx \dfrac{p\,R^2}{r^4}` (built in three captioned steps)
- **P10Thermal** — — (Planck spectra and the flux comparison are drawn, not written)
- **P11Movers**, **P11SelectionBias** — —
- **P12Ranging** — `a_{\rm tide} \approx \dfrac{G M_9\, r_{\rm Sat}}{d^3}`
- **P12Obliquity** — —
- **P13Map** — —

## Paper scenes (Acts I–V)
Paper scenes show their results as plots, sky maps and labelled numbers, not
written equations. The one exception:
- **ObliquityLai2016** (Act III) — `\theta = \dfrac{2\,\Omega_y}{\Omega_z}\sin\!\left(\dfrac{\Omega_z\,t}{2}\right)` (the analytic tilt, its two right-hand terms framed in turn beside the obliquity curve)

## Frame, synthesis and finale
- Roadmap, HowWeReproduce, the trend scenes, Scorecard, the synthesis scenes,
  the finale (CarvingTheSky, WhereItHides, WhatRubinTakes, WhereToImage,
  WhatItBuys) and Credits — —
