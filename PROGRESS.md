# Planet 9 — Implementation Progress

## Overview

Re-implementation of all numerical models from Batygin, Brown et al. Planet Nine papers in Rust, using the `starfield` crate for astronomical primitives and a custom N-body integration core.

## Workspace Structure

| Crate | Paper | Status |
|-------|-------|--------|
| `p9-core` | Shared integrator, orbital mechanics, I/O | MERGED |
| `p9-2016-evidence` | Evidence for a Distant Giant Planet (Batygin & Brown 2016) | MERGED |
| `p9-2016-constraints` | Observational Constraints on Planet Nine (Brown & Batygin 2016) | MERGED |
| `p9-2016-obliquity` | Solar Obliquity Induced by Planet Nine (Bailey+ 2016) | MERGED |
| `p9-2016-inclined-tnos` | Highly Inclined TNOs by Planet Nine (Batygin & Brown 2016) | MERGED |
| `p9-2017-bias` | Observational Bias and Clustering (Brown 2017) | MERGED |
| `p9-2018-kuiper-belt` | Generation of Distant Kuiper Belt (Khain+ 2018) | MERGED |
| `p9-2018-resonance` | Resonance-based Planet Nine Search (Bailey+ 2018) | MERGED |
| `p9-2019-clustering` | Orbital Clustering in the Distant Solar System (Brown & Batygin 2019) | MERGED |
| `p9-2019-review` | The Planet Nine Hypothesis Review (Batygin+ 2019) | MERGED |
| `p9-2021-oort-cloud` | Injection of Inner Oort Cloud (Batygin & Brown 2021) | MERGED |
| `p9-2021-orbit` | The Orbit of Planet Nine (Brown & Batygin 2021) | MERGED |
| `p9-2021-ztf` | ZTF Search for Planet Nine (Brown & Batygin 2021) | MERGED |
| `p9-2022-des` | DES Limits on Planet Nine (Belyakov+ 2022) | MERGED |
| `p9-2024-panstarrs` | Pan-STARRS1 Search (Brown+ 2024) | MERGED |
| `p9-2024-neptune-crossing` | Neptune-Crossing TNOs (Batygin+ 2024) | MERGED |

This table and the log below cover the first sixteen crates (March 2026).
The workspace has since grown to 84 crates under `crates/`, including the
film exporter `p9-anim-data` and `p9-rubin-watch`; see `REPRODUCTION_NOTES.md`
for the later papers.

## Progress Log

### Iteration 0 — Project Setup
- [x] Downloaded 15 Planet Nine papers (PDF + TeX source) from arXiv
- [x] Created detailed summaries of all papers (SUMMARIES_2016.md, SUMMARIES_2017_2019.md, SUMMARIES_2021_2024.md)
- [x] Identified all numerical models requiring re-implementation
- [x] Designed workspace structure and implementation plan
- [x] Initialize Cargo workspace with all subcrates
- [x] Set up `p9-core` with integrator scaffolding

### Iteration 1 — p9-core Implementation (2026-03-09)
- [x] Constants: GM values (DE440), J2/J4, unit conversions, galactic tidal density
- [x] Types: StateVector, OrbitalElements, MassiveBody, Particle, P9Params, SimConfig
- [x] Coordinate conversions: elements↔Cartesian (Murray & Dermott), Kepler equation solver
- [x] Democratic heliocentric coordinates (WHM requirement)
- [x] Kepler drift: universal variable formulation with Stumpff functions
- [x] Perturbation kicks: direct+indirect, J2/J4 oblateness, parallel (rayon)
- [x] Wisdom-Holman symplectic integrator (kick-drift-kick leapfrog)
- [x] Bulirsch-Stoer adaptive integrator (modified midpoint + Richardson extrapolation)
- [x] Hybrid integrator (WHM/BS switching on Hill sphere proximity)
- [x] J2 secular: orbit-averaged giant planet quadrupole
- [x] Galactic tide: vertical Milky Way disk acceleration
- [x] Initial conditions: giant planet state vectors (J2000), scattered disk generators
- [x] Analysis: orbital element snapshots, longitude of perihelion, Δϖ computation
- [x] Secular Hamiltonian: quadrupole (coplanar + 3D), phase-space portrait generation
- [x] Visualization: SVG heatmap + scatter plot generation, viridis colormap
- [x] All 14 unit tests passing
- [x] PR #17 merged — 2026-03-09

### Iteration 2 — p9-2016-evidence: Batygin & Brown (2016) (2026-03-09)
- [x] KBO elements: hardcoded orbital elements for 6 stable KBOs, clone generation
- [x] Octupole Hamiltonian: coplanar + 3D extensions to p9-core's quadrupole
- [x] Phase-space portraits: N-body trajectory tracing, alignment classification
- [x] Scattered disk simulation: planar + 3D configs, snapshot recording, clustering statistics
- [x] Resonance detection: MMR identification (11 known resonances), libration analysis
- [x] SVG plots: Figure 1 (KBO clustering), phase portraits, scattered disk clustering
- [x] All 30 unit tests passing (16 evidence + 14 core)
- [x] PR #18 merged — 2026-03-09

### Iteration 3 — p9-2016-constraints: Brown & Batygin (2016) (2026-03-09)
- [x] Parameter grid: 19×9×5 (a, e, mass) survey with perihelion filtering
- [x] Acceptance criteria: n_survivors ≥ 7, clustering > 0.5, high-q > 0.05
- [x] Clustering metrics: Rayleigh test, anti-aligned fraction, confinement probability
- [x] Inclination survey: 8×12 (i₉, ω₉) grid, pole direction, angular separation
- [x] Detection limits: V magnitude from mass/albedo/distance, mass-radius relation
- [x] Sky position: ecliptic coordinate computation along orbit
- [x] Brightness curves: V mag vs true anomaly with survey depth overlays
- [x] SVG plots: acceptance heatmap (Fig 2), brightness curve (Fig 5)
- [x] All 47 unit tests passing (17 constraints + 16 evidence + 14 core)
- [x] PR #19 merged — 2026-03-09

### Iteration 4 — p9-2016-obliquity: Bailey, Batygin & Brown (2016) (2026-03-09)
- [x] Solar model: n=3 polytrope, I_hat=0.08, k₂=0.01, Skumanich spin-down
- [x] Vector secular Hamiltonian: 3-body quadrupole (gp + P9 + solar spin)
- [x] Angular momentum coupling: time-dependent solar ring, effective masses
- [x] RK4 integration with spin-down-driven coupling evolution
- [x] Parameter survey: bisection search for required i₉ to produce 6° obliquity
- [x] SVG plots: required inclination contours (Fig 2), obliquity evolution
- [x] All 60 unit tests passing (13 obliquity + 17 constraints + 16 evidence + 14 core)
- [x] PR #20 merged — 2026-03-09

### Iteration 5 — p9-2016-inclined-tnos: Batygin & Brown (2016) (2026-03-09)
- [x] Known objects: Drac, Niku, 2016 NM56 orbital elements
- [x] Full N-body simulation: all 4 giants + P9, 3200 particles, hybrid integrator
- [x] Kozai-Lidov detection: Kozai integral conservation, pathway classification
- [x] Analysis: inclination histograms, 2D density maps in (a,i) and (q,i) space
- [x] SVG plots: density histograms with known TNO overlays, scatter plots
- [x] All 74 unit tests passing (14 inclined + 13 obliquity + 17 constraints + 16 evidence + 14 core)
- [x] PR #21 merged — 2026-03-09

### Iteration 6 — p9-2017-bias: Brown (2017) (2026-03-09)
- [x] KBO sample: 10 distant KBOs with a > 230 AU (Sedna, 2012 VP113, etc.)
- [x] Bias function: perihelion-distance model with r⁻⁴ brightness scaling
- [x] Galactic plane avoidance: latitude-dependent detection penalty
- [x] Bias grid: 2D (ϖ, Ω) with inclination marginalization over sin(i) prior
- [x] Rayleigh z-statistic for angular concentration testing
- [x] Monte Carlo clustering test: bias-weighted rejection sampling, 10000 iterations
- [x] Combined p-value: Fisher's method for ϖ and ω clustering
- [x] SVG plots: ϖ polar distribution with mean direction vector
- [x] All 88 unit tests passing (14 bias + 14 inclined + 13 obliquity + 17 constraints + 16 evidence + 14 core)
- [x] PR #22 merged — 2026-03-09

### Iteration 7 — p9-2018-kuiper-belt: Khain, Batygin & Brown (2018) (2026-03-09)
- [x] Simulation: narrow (q 30–36 AU) vs broad (q 30–300 AU) initial distributions
- [x] Coplanar Planet Nine: a=700 AU, e=0.6, i=0°, m=10 M_Earth
- [x] Population classification: aligned vs anti-aligned via Δϖ threshold
- [x] Population statistics: count, median/mean/min/max perihelion distance
- [x] Bimodality detection: checks for both aligned and anti-aligned survivors
- [x] Perihelion histograms: stacked bars colored by alignment
- [x] (a, q) scatter plots colored by alignment population
- [x] All 102 unit tests passing (14 kb + 14 bias + 14 inclined + 13 obliquity + 17 constraints + 16 evidence + 14 core)
- [x] PR #23 merged — 2026-03-09

### Iteration 8 — p9-2018-resonance: Bailey, Brown & Batygin (2018) (2026-03-09)
- [x] Extended resonance catalog: Farey sequence generation (F5 and F20)
- [x] MMR identification: period ratio classification (N/1, N/2, high-order)
- [x] Resonant angle computation and libration detection via circular statistics
- [x] Planar simulation with J2 approximation, e₉ sweep from 0 to 0.7
- [x] Resonance occupation probability: P(N/1 or N/2) per e₉ value
- [x] a₉ distribution: Gaussian kernel density, Farey F5 vs extended comparison
- [x] SVG plots: resonance occupation histogram, a₉ distribution comparison
- [x] All 120 unit tests passing (18 resonance + 14 kb + 14 bias + 14 inclined + 13 obliquity + 17 constraints + 16 evidence + 14 core)
- [x] PR #24 merged — 2026-03-09

### Iteration 9 — p9-2019-clustering: Brown & Batygin (2019) (2026-03-09)
- [x] KBO sample: 14 distant KBOs with a > 230 AU (extended from 2017's 10)
- [x] Poincaré action-angle variables: (x,y) for perihelion, (p,q) for pole position
- [x] Monte Carlo clustering: 4D significance test (perihelion + pole combined)
- [x] OSSOS sensitivity analysis: detection power comparison (n=4 vs n=14)
- [x] SVG plots: Poincaré (x,y) and (p,q) clustering with mean direction
- [x] All 137 unit tests passing (17 clustering + 18 resonance + 14 kb + 14 bias + 14 inclined + 13 obliquity + 17 constraints + 16 evidence + 14 core)
- [x] PR #25 merged — 2026-03-09

### Iteration 10 — p9-2019-review: Batygin+ (2019) (2026-03-09)
- [x] Revised parameters: 2016 (m=10, a=700, e=0.6) vs 2019 (m=5-10, a=400-800, e=0.2-0.5)
- [x] Best-fit parameter sets for 5 ME and 10 ME configurations
- [x] Parameter grid: a₉ × e₉ × i₉ × m₉ with viability filtering (q₉ ∈ 100-500 AU)
- [x] Statistical success criteria: a_c, f_ϖ, η, μ, σ
- [x] Detection prospects: V-band magnitude from radius/albedo, survey depth comparison
- [x] SVG plots: parameter space comparison, brightness curves with survey limits
- [x] All 150 unit tests passing (13 review + 17 clustering + 18 resonance + 14 kb + 14 bias + 14 inclined + 13 obliquity + 17 constraints + 16 evidence + 14 core)

### Iteration 11 — p9-2021-oort-cloud: Batygin & Brown (2021) (2026-03-09)
- [x] Inner Oort Cloud model: Plummer sphere (M=1200 Msun, r=0.35 pc, a=2000-20000 AU)
- [x] IOC population generation with uniform random angles
- [x] Injection simulation: secular/Kozai-Lidov perihelion modulation by P9
- [x] Population comparison: IOC f_ϖ ~67% vs scattered disk f_ϖ ~88%
- [x] Semi-major axis distribution histogram with IOC enhancement at a > 2000 AU
- [x] SVG plots: confinement comparison bar chart, SMA distribution
- [x] 15 tests passing

### Iteration 12 — p9-2021-orbit: Brown & Batygin (2021) (2026-03-09)
- [x] MCMC posterior: asymmetric Gaussian per parameter (m=6.2, a=380, i=16°, q=300 AU)
- [x] Reference population: 100K draws from posterior with V-band magnitude computation
- [x] Statistical measures: Rayleigh clustering significance on 11 ETNO ϖ values
- [x] SVG plots: posterior corner plot with 1/2-σ ellipses, a vs V scatter with LSST limit
- [x] 14 tests passing

### Iteration 13 — p9-2021-ztf: Brown & Batygin (2021) (2026-03-09)
- [x] ZTF survey model: depth 20.5, sky coverage 75%, linking threshold 7, efficiency 99.66%
- [x] Detection pipeline: depth/footprint/linking cuts, self-calibration correction
- [x] Exclusion analysis: 56.4% excluded, combined multi-survey formula
- [x] SVG plots: exclusion heatmap in (a,V) space, efficiency vs magnitude curve
- [x] 15 tests passing

### Iteration 14 — p9-2022-des: Belyakov+ (2022) (2026-03-09)
- [x] DES survey model: 5000 deg² footprint, 575 nights, depth g=24.1, logistic completeness
- [x] Color models: 5 configurations (fiducial, Neptune-like, methane 40K, super-Ganymede, super-KBO)
- [x] Recovery analysis: 87% of DES-crossing objects recovered, 5% unique exclusion
- [x] Combined ZTF+DES exclusion: 61.2%
- [x] SVG plots: color model bar chart, recovery vs magnitude curve
- [x] 21 tests passing

### Iteration 15 — p9-2024-panstarrs: Brown+ (2024) (2026-03-09)
- [x] PS1 survey model: depth 21.5, coverage 75%, linking threshold 9, efficiency 99.2%
- [x] Detection pipeline: 69802 of 100K detected, 17054 unique to PS1
- [x] Combined exclusion: ZTF 56.4% + DES 5.0% + PS1 17.1% = 78% total
- [x] Updated parameters: a=500±170 AU, m=6.6±2.2 ME, V=22.0±1.3
- [x] SVG plots: combined exclusion stacked bar, remaining parameter space
- [x] 21 tests passing

### Iteration 16 — p9-2024-neptune-crossing: Batygin+ (2024) (2026-03-09)
- [x] Observed sample: 17 Neptune-crossing TNOs with selection criteria (a>100, i<40, q<30)
- [x] Hypothesis testing: KS test (P9: p=0.41 vs null: p=0.0034), ~5σ rejection of P9-free
- [x] CDF comparison: ζ statistic computation, Anderson-Darling test
- [x] N-body simulation configs: P9-inclusive (m=5 ME, a=500, e=0.25, i=20°) vs P9-free
- [x] SVG plots: CDF comparison, perihelion distribution
- [x] 25 tests passing
- [x] All 261 workspace tests passing (16 crates)
