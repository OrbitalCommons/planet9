# Search for authors' code and data, for every paper we do not reproduce

Searched 2026-12-31 to 2027-01-01, for the 44 papers whose reproduction here
disagrees with the published numbers: the entries in
[`ledger-differs.md`](ledger-differs.md) plus the deepened crates that still
miss. For each paper the search covered the arXiv record (all versions,
ancillary files), the paper's own data and code statements and footnotes,
journal supplementary material where reachable, Zenodo, GitHub, the
Astrophysics Source Code Library, the authors' pages, and later papers, errata
or replies. Nobody was contacted and no request form was filled in.

"Confirmed" means the page or file was fetched and read. "Lead" means a search
or API reported it but it was not opened. Verdicts:

- CODE PUBLIC: the authors' own analysis code for this paper.
- UNDERLYING TOOL PUBLIC: the integrator or library is public, not the paper's scripts or inputs.
- DATA PUBLIC: tables, chains, catalogues or figure data.
- AVAILABLE ON REQUEST: the paper says so.
- NOTHING FOUND.

Several publisher sites refused automated access (A&A, ScienceDirect, OUP,
Springer, some IOP pages, the Jülich Dataverse, the INPOP pages at IMCCE), so
supplementary material hosted only there is unchecked; each paper's section
says which.

## Most useful finds

| Paper | What exists | What it closes |
|---|---|---|
| Dahlen+ 2026 (flyby survival) | First author's simulation code, <https://github.com/NickDahlen/Astro_Research> (no licence file; earlier than the paper) | The unstated stellar population: Salpeter 0.1–3 M☉, speeds truncated to 10–140 km/s, the aiming cone |
| Lu & Laughlin 2022 (Uranus tilt) | Authors' scripts, <https://github.com/tigerchenlu98/tilting-uranus> (no licence file) | The migrating run's initial elements and migration law |
| Brown & Batygin 2021/2022, Belyakov 2022, Brown 2024 | Planet Nine reference population, CC0, <https://data.caltech.edu/records/8fjad-x7y61> (100,000 orbits with per-object ZTF, DES, PS1 flags; a ZTF depth map in v1) | Object-by-object validation of the ZTF, DES and Pan-STARRS models |
| Bougakov+ 2026 (Galactic tides) | Nominal time series, CC-BY-4.0, <https://zenodo.org/records/20933813> | The nominal run: G3 max/min is 3.21 there, not the abstract's "order 10" |
| de León+ 2017 (VN112 pair) | Common-epoch elements in the follow-up, arXiv:1709.06813 Table 1 | The pole separation: 4.0557° from those elements against the published 4.056° |
| Iorio 2009 (Saturn) | arXiv version history | The sign: v1–v5 print the Galactic Centre at λ = 183.15°, v6 corrects the direction but not the coefficients |
| Fienga+ 2016 (Cassini ranging) | Cassini range points at JPL, <https://ssd.jpl.nasa.gov/dat/planets/cassini_range_avg.txt> | Raw corrected light times, not residuals; later INPOP19a residuals are now in p9-core/data/cassini/ |
| Gomes+ 2023 (tracking) | INPOP Cassini normal points, <http://www.geoazur.fr/astrogeo/observations/base/saturn_div2b.html> | Real Cassini sampling over 2006–2017; no per-point sigma column |
| Siraj+ 2026 (cold classicals) | Free-element catalogue (ApJL 994, L36, machine-readable Table 1) and <https://github.com/katvolk/TNO-classifications> | The observed sample; not the mass arithmetic |

## All papers

| Crate | Paper | Verdict | Best link | Closes our miss? |
|---|---|---|---|---|
| p9-2009-iorio-saturn | Iorio 2009, arXiv:0907.4514 | NOTHING FOUND (code); version history explains the miss | https://arxiv.org/abs/0907.4514v5 and https://benthamopenarchives.com/contents/pdf/TOAAJ/TOAAJ-3-1.pdf | yes (explained, not by code) |
| p9-2009-iorio-tidal | Iorio 2009, arXiv:0904.1562 | NOTHING FOUND | https://arxiv.org/abs/0904.1562v2 | no (one new data point) |
| p9-2013-iorio-new-horizons | Iorio 2013, arXiv:1301.3831 | NOTHING FOUND | https://arxiv.org/abs/1301.3831 | no |
| p9-2014-iorio-vp113 | Iorio 2014, arXiv:1404.0258 | NOTHING FOUND | https://arxiv.org/abs/1404.0258 | no |
| p9-2015-super-earths | Kenyon & Bromley 2015, arXiv:1501.05659 | NOTHING FOUND (Orchestra not released) | https://lweb.cfa.harvard.edu/~kenyon/orch/Coagulation.html | no |
| p9-2016-cassini-ranging | Fienga et al. 2016, arXiv:1602.06116 | DATA PUBLIC + UNDERLYING TOOL PUBLIC | https://ssd.jpl.nasa.gov/dat/planets/cassini_range_avg.txt | partly |
| p9-2016-constraints | Brown & Batygin 2016, arXiv:1603.05712 | UNDERLYING TOOL PUBLIC (+ later DATA PUBLIC) | https://data.caltech.edu/records/8fjad-x7y61 | partly |
| p9-2016-iorio-precession | Iorio 2017, arXiv:1512.05288 | NOTHING FOUND | https://arxiv.org/abs/1512.05288 | no |
| p9-2017-bias | Brown 2017, arXiv:1706.04175 | NOTHING FOUND (upstream MPC data public) | https://arxiv.org/abs/1706.04175 | no / partly |
| p9-2017-bimodal-nodes | de la Fuente Marcos x2 2017, arXiv:1706.06981 | DATA PUBLIC (archived JPL comet file) | http://web.archive.org/web/20170202084656/http://ssd.jpl.nasa.gov/dat/ELEMENTS.COMET | partly (Fig. 1 yes; 40-vs-41 no) |
| p9-2017-binary-stripping | de la Fuente Marcos x2 & Aarseth 2017, arXiv:1709.06813 | UNDERLYING TOOL PUBLIC | https://people.ast.cam.ac.uk/~sverre/web/pages/nbody.htm | partly |
| p9-2017-planet-x-audit | Cowley & Hughes 2017, arXiv:1701.07711 | UNDERLYING TOOL PUBLIC (free binary, closed source) | http://www.astrograv.co.uk/ | partly |
| p9-2017-vn112-pair | de León, 2017, arXiv:1701.02534 | DATA PUBLIC (in a follow-up paper) | https://arxiv.org/abs/1709.06813 (Table 1) | yes |
| p9-2018-cmb-optical | Baxter, 2018, arXiv:1812.08701 | NOTHING FOUND | https://arxiv.org/abs/1812.08701 | no |
| p9-2018-secular-dynamics | Li, 2018, arXiv:1806.06867 | UNDERLYING TOOL PUBLIC | https://arxiv.org/abs/1806.06867 (Sect. 2.2.1) | partly (re-reading, not code) |
| p9-2018-similar-orbits | Khain, 2018, arXiv:1810.10084 | DATA PUBLIC (partial) | https://arxiv.org/src/1909.01478v2/anc/destno_main.fits | partly |
| p9-2020-engineering-orbit | Finch, 2020, arXiv:2001.09150 | NOTHING FOUND (authors' 2026 follow-up bears on it) | https://arxiv.org/abs/2606.00612 | partly (confirms the phase-angle error) |
| p9-2020-ism-forces | Hoang, 2020, arXiv:2005.01120 | NOTHING FOUND | https://arxiv.org/abs/2005.01120 | no |
| p9-2020-secular-octupole | Köhne, 2020, arXiv:2008.11242 | UNDERLYING TOOL PUBLIC | https://github.com/hannorein/rebound | no |
| p9-2021-close-encounters | de la Fuente Marcos, 2021, arXiv:2102.02220 | DATA PUBLIC (underlying JPL data, current solutions only) | https://ssd.jpl.nasa.gov/api/horizons.api | partly |
| p9-2021-oort-cloud | Batygin, 2021, arXiv:2104.05799 | UNDERLYING TOOL PUBLIC | https://arxiv.org/abs/2104.05799 | no |
| p9-2021-orbit | Brown, 2021, arXiv:2108.09868 | DATA PUBLIC | https://data.caltech.edu/records/8fjad-x7y61 | partly |
| p9-2021-ztf | Brown, 2021, arXiv:2110.13117 | DATA PUBLIC | https://data.caltech.edu/records/w8rjd-z2291 | yes |
| p9-2022-des | Belyakov 2022, 2203.07642 | DATA PUBLIC (+ underlying tool public) | https://data.caltech.edu/records/8fjad-x7y61 | yes |
| p9-2022-gomes-tracking | Gomes 2023, 2212.09594 | UNDERLYING TOOL PUBLIC; input data public | http://www.geoazur.fr/astrogeo/observations/base/saturn_div2b.html | partly |
| p9-2022-iras-candidate | Rowan-Robinson 2022, 2111.03831 | UNDERLYING TOOL PUBLIC (method fully in paper) | https://arxiv.org/abs/2111.03831 | yes (by changing estimator) |
| p9-2022-uranus-tilt | Lu 2022, 2207.11823 | CODE PUBLIC | https://github.com/tigerchenlu98/tilting-uranus | yes |
| p9-2023-radial-distribution | Nesvorný 2023, 2308.11059 | AVAILABLE ON REQUEST (tools public) | https://github.com/bernardinelli/DESTNOSIM | partly |
| p9-2023-uranus-ranging | Bucko 2023, 2303.16830 | NOTHING FOUND (emcee public) | https://arxiv.org/abs/2204.07242 | no |
| p9-2024-occultation-network | Gomes 2025, 2410.16348 | NOTHING FOUND (REBOUND public) | https://arxiv.org/abs/2410.16348 | no |
| p9-2024-panstarrs | Brown 2024, 2401.17977 | DATA PUBLIC | https://data.caltech.edu/records/8fjad-x7y61 | yes |
| p9-2024-siraj-orbit | Siraj 2025, 2410.18170 | DATA PUBLIC (tables only) | https://iopscience.iop.org/article/10.3847/1538-4357/ad98f6 | partly |
| p9-2025-akari-refutation | Chen 2025, 2506.12854 | NOTHING FOUND (miss traced to source formula) | https://arxiv.org/abs/1602.05963 | yes (explains it) |
| p9-2025-oort-structures | Torres 2026, 2510.23653 | UNDERLYING TOOL PUBLIC | https://github.com/spzwart/LonelyPlanets | partly |
| p9-2025-ps1-holman | Holman+ 2025, arXiv:2506.02144 (PSJ 6, 152) | NOTHING FOUND (input population public) | https://doi.org/10.22002/8fjad-x7y61 | no |
| p9-2025-stacking | Geringer-Sameth+ 2025, arXiv:2509.25428 | UNDERLYING TOOL PUBLIC (SSAPy; search code promised, not released) | https://github.com/LLNL/SSAPy | partly |
| p9-2026-cold-classical | Siraj+ 2026, arXiv:2612.08196 | DATA PUBLIC (free-element catalogue) | https://content.cld.iop.org/journals/2041-8205/994/2/L36/revision1/apjlae1ca4t1_mrt.txt | partly (not the M_CC arithmetic) |
| p9-2026-earth-class | Lykawka+ 2026, arXiv:2611.39197 (MNRAS 553) | AVAILABLE ON REQUEST | https://doi.org/10.1093/mnras/stag2033 | no (without a request) |
| p9-2026-flyby-evolution | Pfalzner+ 2026, arXiv:2609.03575 | DATA PUBLIC (post-flyby disc and 1 Gyr run; DOIs resolve, files and licence unverified: Jülich DATA 503/403 on 2026-12-31) | https://destiny.fz-juelich.de/datasets/ | partly |
| p9-2026-flyby-survival | Dahlen+ 2026, arXiv:2611.41595 | CODE PUBLIC (earlier snapshot than the paper) | https://github.com/NickDahlen/Astro_Research | yes, mostly |
| p9-2026-orbit-disruption | Zeebe 2026, arXiv:2612.02363 | UNDERLYING TOOL PUBLIC (orbitN) | https://github.com/rezeebe/orbitN | no |
| p9-2026-pulsar-accelerometer | Wang+ 2026, arXiv:2609.29162 | DATA PUBLIC (full McMillan chain; Donlon table) | https://zenodo.org/records/6219842 | partly |
| p9-2026-stellar-companions | Benakli 2026, arXiv:2606.25190 | NOTHING FOUND (none needed; analytic) | https://arxiv.org/abs/2606.25190 | n/a (our error) |
| p9-2026-variable-galactic-tides | Bougakov+ 2026, arXiv:2609.02693 (A&A 712, A162) | DATA PUBLIC (nominal time series) | https://zenodo.org/records/20933813 | yes |

## p9-2009-iorio-saturn (Iorio, 0907.4514)

**Missing:** the Galactic Centre row; at the printed direction (266.744, -5.407) K must be negative, yet the paper prints +2.1e-26 s^-2.

**Checked**
- https://arxiv.org/abs/0907.4514 : 6 versions; v6 (12 Jan 2011, after publication) comment says "Typos in eq. (17) and eq. (18) corrected". No ancillary files.
- v1, v3, v5, v6 PDFs fetched and compared. v1-v5 print `lambda_GC = 183.15 deg, beta_GC = -5.61 deg`; v6 prints 266.744, -5.407. K_Pit = (2.1 +/- 0.6)e-26 and K_Fie = (3.5 +/- 2.8)e-26 are identical in every version.
- Journal PDF (open access) https://benthamopenarchives.com/contents/pdf/TOAAJ/TOAAJ-3-1.pdf : prints 183.15 deg in eq. (17).
- Paper says only "The software MATHEMATICA has been used"; no notebook released. Crossref: no erratum.

**Found:** no code. But the K values were computed at (183.15, -5.61), the direction printed in v1-v5 and in the journal; v6 corrected the coordinates and did not recompute K. My hand check with the planar averaged tide, `rate = (3K sqrt(1-e^2)/2n)[cos^2(beta)(5cos^2(phi)-1)-1]`, phi = lambda - 92.6 deg: (183.15, -5.61) gives K = 2.09e-26 for -6 mas/cy and 3.48e-26 for -10; (266.744, -5.407) gives -1.43e-26, matching our -1.435e-26.

**Use:** add a test evaluating the crate's F at (183.15, -5.61) and reclassify the row as "published K belongs to the pre-correction direction". Under an hour.

**Outcome:** confirmed from v1, v5, v6 and the journal PDF (v2-v4 not re-opened). The crate's orbit-averaged F gives K = 2.098e-26 and 3.496e-26 at (183.15, -5.61) and -1.435e-26 at (266.744, -5.407); the solar-mass distances at the first direction are 12,363 and 10,428 AU against the printed 12,366 and 10,430. The ledger now compares K at the direction the paper computed it for (match, 2.5% tolerance), and the film says that this direction is not the Galactic Centre and that the sign is opposite there. `n_X = -x` (2.09e-26) is not excluded as the direction actually used.

## p9-2009-iorio-tidal (Iorio, 0904.1562)

**Missing:** why Table 2 (Earth 147 AU) implies a 0.34 mas/cy Mars allowance when the text states 0.4/0.5/0.6.

**Checked**
- https://arxiv.org/abs/0904.1562 : 4 versions, all fetched. No ancillary files, no code statement (EPM is Pitjeva's ephemeris software, not the author's).
- MNRAS page (academic.oup.com): HTTP 403, not reachable. Crossref: no erratum.

**Found:** no code or data. Version history only:
- v1: different method (coefficient table from JPL mean elements), bounds 250 AU (Mars mass), 750 AU (Earth mass).
- v2: Hooke-only eq. (12), Table 2 = Mars 62, Earth 130, Jupiter 886, Sun 8,995 AU. 130 AU is what our crate gets with 0.5 mas/cy (129.8), so v2 used the Mars uncertainty alone.
- v3/v4: adds eq. (37), same Table 1 (Mars 0.1 +/- 0.5 mas/cy), Table 2 becomes 70 / 147 / 1,006 / 4,336 / 8,113 / 10,222 AU. All rows are v2 x 1.130-1.136, i.e. a rate smaller by about 1.45.

**Use:** the v2 table is a second fixed point for the normalization trace (v2 = 0.5 mas/cy exactly; v3 = v2 rescaled by ~1.45 with no change to Table 1). It narrows the question to "what changed between v2 and v3" but does not answer it. An hour to add as a documented check.

**Outcome:** all four versions re-read. v2's eight distances reproduce from its eq. (12) and 0.5 mas/cy within 1.3 AU (Earth 129.8 against 130, Sun 8,996 against 8,995). v3/v4 are v2 times 1.1364 on the Sun and half-Sun rows, i.e. K tighter by 1.4677, an allowance of 0.341 mas/cy under the Hooke term. What v3 changed in the text: the directed term and its z-axis form eq. (37), which moves the coefficient by 0.06%, and the caption's allowance, from "the value of Table 1 for Mars" to "the maximum value of the extra-precession", which read as 0.6 gives 122 AU and as the signed 0.4 gives 140 AU for the Earth, not 147. No stated change gives the factor, so the row stays a miss classified PAPER-INTERNAL with the cause unknown. Tests and the version table are in the crate; details in `reports/numerics/iorio-tidal-polar-normalization.md`.

## p9-2013-iorio-new-horizons (Iorio, 1301.3831)

**Missing:** the equations of motion actually integrated (pinned vs free Sun), the geometry behind "1.5-7 km", the 150 km Fig. D panels, "60,000 au".

**Checked**
- https://arxiv.org/abs/1301.3831 : 4 versions; v1, v2, v4 compared. Same numbers (4,500 au, 60,000 au, 1.5-7 km) in all; no equations of motion in any. No ancillary files.
- Paper: initial conditions "retrieved from the HORIZONS WEB interface"; no integrator, step or code named.
- Springer page https://link.springer.com/article/10.1007/s10569-013-9491-x : JavaScript challenge, not readable. Crossref: no erratum.
- Zenodo/GitHub: nothing.

**Found:** nothing from the author. Inputs are public (JPL Horizons states for Earth and New Horizons at 2015-01-01), which we already use.

**Use:** none new. The inference "Sun held fixed" stays unconfirmed.

## p9-2014-iorio-vp113 (Iorio, 1404.0258)

**Missing:** how the "350-400 AU" updated bound was summarized from the directional map.

**Checked**
- https://arxiv.org/abs/1404.0258 : v1 and v2 compared; same 350-400, 496-570, 970-1111 AU. Two-page letter, no derivation, no code, no ancillary files.
- MNRAS Letters page: HTTP 403. Crossref: no erratum.
- Cited sources: Iorio 2012 (arXiv:1101.2634, the 250-450 AU figure) and Pitjeva & Pitjev 2013 (arXiv:1306.3043); both already used by the crate.

**Found:** nothing.

**Use:** none.

## p9-2015-super-earths (Kenyon & Bromley, 1501.05659)

**Missing:** Orchestra's stirring implementation and its collision-outcome rule for large targets.

**Checked**
- https://arxiv.org/abs/1501.05659 : 2 versions, no ancillary files. Paper has no code/data statement; acknowledges NASA "discover" cluster.
- ApJ page https://iopscience.iop.org/article/10.1088/0004-637X/806/1/42 (fetched in full): no supplementary data section.
- Author pages (fetched): https://lweb.cfa.harvard.edu/~kenyon/ ("Orchestra, a C++ code"), https://lweb.cfa.harvard.edu/~kenyon/orch/index.html , https://lweb.cfa.harvard.edu/~kenyon/orch/Coagulation.html : descriptions only, no download link.
- ASCL https://ascl.net/code/search/Orchestra : no entry. GitHub, Zenodo: nothing.
- Follow-up arXiv:1603.08008 (Making Planet Nine): no data statement.
- University of Utah Hive (https://hive.utah.edu), where these authors deposited outputs for later papers: catalog search returned 404, not searched.

**Found:** Orchestra is not public. Algorithm lineage the paper cites for stirring: Ohtsuki (1999), Ohtsuki et al. (2002), Kenyon & Bromley (2001 = arXiv:astro-ph/0009185; 2004b; 2008 ApJS 179, 451), Kenyon & Luu (1998 = arXiv:astro-ph/9804185).

**Use:** only the indirect route: re-derive stirring from Ohtsuki et al. 2002 plus the Kenyon & Bromley 2008 appendix. Days of work, no guarantee of matching.

## p9-2016-cassini-ranging (Fienga et al., 1602.06116)

**Missing:** the original INPOP15b residual series and global adjustment. Later INPOP19a normal points are public and now archived in `crates/p9-core/data/cassini/`, with units, provenance and checksums.

**Checked**
- https://arxiv.org/abs/1602.06116 : 3 versions, no ancillary files; no data statement. Paper says the Cassini data are "as described in (Folkner et al. 2014), (Hees et al. 2014)" and uses data to 2014.4.
- A&A page: HTTP 403. Crossref: no erratum.
- https://ssd.jpl.nasa.gov/planets/obs_data.html (fetched): JPL planetary observational data index.
- https://www.imcce.fr/inpop : HTTP 502 on every attempt. FTP mirror reachable: https://ftp.imcce.fr/pub/ephem/planets/ .
- ASCL: CALCEPH ascl:1505.001 (ephemeris reader by the same team).

**Found (confirmed)**
- https://ssd.jpl.nasa.gov/dat/planets/cassini_range_avg.txt : 36 kB, 196 Cassini range points 2004-05-29 to 2014-05-18, header credits Hees, Folkner, Jacobson & Park 2014; columns: UTC, DSN station, round-trip light time, spacecraft position/velocity relative to Saturn barycentre (ICRF). This is the dataset and span the paper cites. US government page, no licence text.
- INPOP ephemeris files (inpop10a ... inpop21a; binary, ASCII, SPICE) at https://ftp.imcce.fr/pub/ephem/planets/ ; README says use "is subjected to conditions". No INPOP fitting code and no INPOP residual files there.

**Round 11 correction:** the JPL light times are not residuals and are not used as such. The 623 later INPOP19a normal points from Di Ruscio et al. (2020) are two-way residuals in metres; no per-point uncertainties are supplied. A conditional Earth/Saturn state fit now uses these actual epochs and residuals with DE421 response geometry. It is not a DSN reduction or the original INPOP15b global fit, so the result is context-only. See `crates/p9-2016-cassini-ranging/data/README.md`.

## p9-2016-constraints (Brown & Batygin, 1603.05712)

**Round 11 outcome:** implemented the Section IV physical/orbital prior and corrected radius, physical perihelion direction and native survey bands. The paper's joint survey/Saturn coverage is uncomputed, not comparable to a single V brightness cut; ledger now context-only. Historical masks/linking and consistent band transformations remain missing. [Details](../crates/p9-2016-constraints/README.md).

**Missing:** real survey sky coverage behind "approximately two-thirds of the orbit ruled out".

**Checked**
- https://arxiv.org/abs/1603.05712 : 2 versions, no ancillary files, no data statement. Simulations use mercury6.
- ApJL page https://iopscience.iop.org/article/10.3847/2041-8205/824/2/L23 (fetched in full): no supplementary data.
- https://mikebrown.caltech.edu/ and https://web.gps.caltech.edu/~mbrown/ : no data downloads. GitHub search: nothing by the authors.
- ASCL Mercury ascl:1201.008, code site https://github.com/smirik/mercury .

**Found (confirmed)**
- Nothing for the 2016 paper itself.
- Later release by the same authors: "Planet Nine reference population, v3.0", https://data.caltech.edu/records/8fjad-x7y61 (DOI 10.22002/8fjad-x7y61, CC0). `reference_population.csv` (13 MB): 100,000 synthetic P9s with mass, a, e, i, varpi, Omega, M, RA, Dec, distance, radius, albedo, V, and 0/1 flags for ZTF, DES, PS1 detectability; `mag_limit.fits` HEALPix depth map; IDL plot scripts.
- DES footprint polygons: https://raw.githubusercontent.com/kadrlica/skymap/master/skymap/data/des-round13-poly.txt (14 kB).

**Use:** the 2016 survey masks (WISE, CRTS, PS1 transients, PS1 moving-object, DES) are not released, so 0.667 cannot be reproduced exactly. The DES polygon plus declination cuts would give a real-footprint version (1-2 days); the reference population gives an author-supplied modern "fraction excluded" as a cross-check (hours).

## p9-2016-iorio-precession (Iorio, 1512.05288)

**Missing:** Saturn's elements used for Fig. 1; allowed true-anomaly range (ours 117, abstract ~130).

**Checked**
- https://arxiv.org/abs/1512.05288 : 6 versions; v1, v3, v5, v6 fetched. The paper changed heavily (v1: 4 pages on a different object; v3: f_X ~ 150-200 deg; v5/v6: 130-240 deg). No ancillary files, no code statement, no Saturn elements in any version.
- Springer page https://link.springer.com/article/10.1007/s10509-016-2993-8 : JavaScript challenge, not readable. Crossref: no erratum.
- INPOP10a supplementary precessions (Table 4) come from Fienga et al. 2011; no machine-readable release found.

**Found:** nothing.

**Use:** none. Note for the ledger: the abstract range moved between versions, so "about 130" is a v5/v6 figure.

## p9-2017-bias (Brown, 1706.04175)

**Missing:** the catalogue of discovery circumstances (ecliptic longitude, latitude, distance, magnitude at discovery) of the 1,248 KBOs used as the survey proxy.

**Checked**
- https://arxiv.org/abs/1706.04175 : 1 version, no ancillary files. Only URL in paper: http://www.minorplanetcenter.net/iau/Unusual.html .
- AJ page https://iopscience.iop.org/article/10.3847/1538-3881/aa79f4 (fetched in full): no supplementary data or machine-readable table.
- Caltech repository record https://authors.library.caltech.edu/79268 (found by search; API returned no file list). Successor paper record https://authors.library.caltech.edu/records/h6xay-tcs23 : PDFs only.
- Successor papers arXiv:1901.07115 and arXiv:2108.09868 (fetched): no code or data URLs beyond HEALPix. Their IOP pages: blocked.
- GitHub, Zenodo: nothing.

**Found:** no author code and no frozen catalogue. The method section fully specifies the procedure (1-degree match radius, 90 AU cut, symmetric in omega). The upstream data are public but not frozen: MPC distant-object orbits (https://www.minorplanetcenter.net/iau/MPCORB/Distant.txt ; Wayback has a 2016-08-10 snapshot, lead only) and MPC observation records for the discovery positions.

**Use:** reconstruct actual MPC discovery circumstances, not merely the first observation used in an orbit fit (which can be precovery). Section III cuts the survey-proxy catalogue at a > 40 AU and discovery distance > 30 AU; synthetic detections stop at 90 AU. No frozen 1,248-row catalogue was found. The corrected gap-statistic implementation in `p9-2017-bias` still uses an explicitly approximate analytic mask, so this data work remains outstanding.

## p9-2017-bimodal-nodes (de la Fuente Marcos & de la Fuente Marcos, 1706.06981)

**Missing:** (a) the 2017 June 5 JPL comet list for Fig. 1 (1,120 comets, a < 1000 au); (b) the 40-vs-41 count (2013 FS28 fails the printed rule but is not in the removed list).

**Checked**
- https://arxiv.org/abs/1706.06981 : 3 versions; v1 and v3 diffed: wording only, same tables and counts. No ancillary files.
- MNRAS Letters page: HTTP 403. Crossref: no erratum. Web search for erratum / "2013 FS28": nothing.
- Paper's only data source: https://ssd.jpl.nasa.gov/sbdb.cgi (live database, not versioned).
- Wayback Machine availability API for JPL's bulk comet file.

**Found (confirmed, fetched)**
- http://web.archive.org/web/20170202084656/http://ssd.jpl.nasa.gov/dat/ELEMENTS.COMET : 442 kB, 3,447 comets, fixed-width q, e, i, w, node, Tp. 1,103 have e < 1 and a < 1000 au.
- http://web.archive.org/web/20171108190454/https://ssd.jpl.nasa.gov/dat/ELEMENTS.COMET : 448 kB, 3,494 comets, 1,130 with a < 1000 au.
- The two bracket the paper's 1,120 on 2017 June 5. JPL data, no licence text. The Wayback CDX listing was rate-limited (429), so intermediate snapshots were not enumerated.

**Use:** (a) reproduce Fig. 1 and the comet bins of Figs 4-5 and their sigma values from either snapshot; counts will be within about 1.5% of the paper's. One day. (b) stays PAPER-INTERNAL; nothing published addresses it.

**Outcome:** done in `crates/p9-2017-bimodal-nodes/src/comets.rs`. The CDX listing was read this time: the two captures above are the only 2017 ones with content (2017-02-02, 123 days before June 5, and 2017-11-08, 156 days after; the rest are redirects). Both are archived reduced to e < 1 (79 kB and 81 kB) with URL, commands and sha256. From the February capture, November in brackets: comets with a < 1000 au 1,103 (1,130) against 1,120; with a > 150 au 386 (398) against 389; Fig. 1 top n 1,690 (1,729) against 1,716 and IQR 2.917 au against 2.91; bottom n 986 (1,009) against 1,002 and IQR 2.336 au against 2.33; every Fig. 1 bar within 9 nodes of the published one; "> 8σ" 8.2σ (8.8σ) under our reading of which bins are meant; Fig. 5 "about 3.7σ" 3.75σ. Two misses: Fig. 5 "over 4σ" comes out 3.61σ (bars 30 and 13 against 31 and 12, the same in both captures), and the 118-object Fig. 5 sample is not recoverable from the stated selection, which gives 427 objects (330 inside 100 au against the paper's 37). The published bars were read from the gnuplot vector figures in the arXiv source; the 6 au limit of Fig. 1 was inferred from that figure, not from the text. (b) is unchanged.

## p9-2017-binary-stripping (de la Fuente Marcos, de la Fuente Marcos & Aarseth, 1709.06813)

**Missing:** generator detail behind the "< 0.0019" joint probability; the Sect. 4-5 N-body ensembles (encounter geometry, covariance matrices).

**Checked**
- https://arxiv.org/abs/1709.06813 : 2 versions (v1, v2 fetched; 0.0019 in both). No ancillary files; no data statement.
- Paper footnote 4: "The standard version of this code is publicly available from the IoA website"; the version used has "purpose-specific input/output modifications" (not released).
- Springer page: JavaScript challenge, not readable. Crossref: no erratum.

**Found (confirmed)**
- Aarseth's codes: https://people.ast.cam.ac.uk/~sverre/web/pages/nbody.htm and https://ftp.ast.cam.ac.uk/pub/sverre/ (Fortran; `hermit/hermit.tar.Z` is "a basic Hermite integrator", plus hermit2-4, nbody1-6). `CODES` file says "freely available"; no formal licence. ASCL ascl:1102.006.
- The Sect. 2.2 generator is "a model similar to" de la Fuente Marcos & de la Fuente Marcos 2014, arXiv:1406.0715 (fetched): uniform orbits, test orbit and Earth's orbit both sampled in phase until the minimum geocentric distance (perigee) is found, keep perigee < 90 au, then q > 30 au (~20% of sample) and |declination at perigee| < 24 deg.
- Initial conditions: DE405, epoch JD 2457800.5, JPL SBDB covariances (live, not frozen).

**Use:** check our Monte Carlo applies the perigee search and the declination-at-perigee cut exactly as in 1406.0715; that is the likeliest source of 0.0025 vs < 0.0019 (half a day). The N-body ensembles remain out of reach without the authors' inputs.

**Outcome:** It did not apply them: the cuts were on the heliocentric position at a uniformly drawn mean anomaly. The crate now finds each orbit's perigee (minimum distance between the test orbit and Earth's J2000 mean orbit, checked against a brute-force scan) and cuts on the geocentric distance and geocentric declination there. Only the method was taken from arXiv:1406.0715 (text; no code exists). The miss widened. Eight realizations of 200 000 survivors and 10^7 pairs, mean ± scatter of one realization: joint 0.002787 ± 0.000016 (was 0.002494 ± 0.000019; published < 0.0019), perihelia within 15° 0.04174 ± 0.00009 (was 0.02975, published 0.030), poles within 5° 0.03059 ± 0.00008 (was 0.03038, published 0.023). The earlier agreement of the perihelion fraction came from a selection the paper does not describe and is no longer counted. 32% of drawn orbits survive, against the paper's "about 20%". So the perigee search was not the source of the gap; the authors' generator differs from the printed description in some way neither paper states. Table 1 now lives only in this crate, heliocentric and barycentric, and `p9-2017-vn112-pair` imports it; the published pole separation 4.059° is compared with the barycentric 4.0589° (the heliocentric 4.0557° is the VN112-pair paper's 4.056°). The perihelion figure 14.1° is the nominal value of neither column (14.19°, 14.21°). The N-body ensembles were not attempted.

## p9-2017-planet-x-audit (Cowley & Hughes, 1701.07711)

**Missing:** AstroGrav's frame/orientation for the added planet and the exact stopping event before the staged Earth collision (Table 3: Earth period change 31.7 d).

**Checked**
- https://arxiv.org/abs/1701.07711 : 1 version, no ancillary files. Paper: AstroGrav "existing model of our Solar System", planet added with the Sun as parent "in its equatorial plane", Verlet integrator, dt = 10 days; table data exported to Excel. No simulation file offered.
- EJP page https://iopscience.iop.org/article/10.1088/1361-6404/aa5448 (fetched in full): no supplementary data.
- Macquarie record https://researchers.mq.edu.au/en/publications/modelling-the-dynamics-of-a-hypothetical-planet-x-by-way-of-gravi/ (search result: abstract only, not opened). QUT ePrints search returned nothing.
- ASCL: no AstroGrav entry. Zenodo: nothing.

**Found (confirmed)**
- http://www.astrograv.co.uk/ : AstroGrav is now "free to use" (donation-funded), closed source, Windows/macOS/Linux downloads; current 5.4.x, old version 3.7.1 (Jan 2019) also downloadable; earlier versions only by contacting the vendor. The paper (2016) would have used a 2.x/3.x release. Sample "Solar System / Planets" simulations and help pages are on the site.

**Use:** someone could run the experiment in AstroGrav 3.7.1 by hand, read which plane "equatorial" means for a Sun-parented object, and export the state table. That would settle the orientation; the stopping instant would still be a judgement. Half a day of GUI work, outside our automated pipeline.

---

## Sites not reached

- https://www.imcce.fr/inpop (INPOP home, would list any released observation/residual files): HTTP 502 on four attempts.
- academic.oup.com (MNRAS pages for 0904.1562, 1404.0258, 1706.06981): HTTP 403.
- link.springer.com (1301.3831, 1512.05288, 1709.06813): JavaScript challenge.
- aanda.org (1602.06116): HTTP 403.
- iopscience.iop.org: first fetches of the four papers in this list succeeded; later fetches (successor Brown & Batygin papers) got a challenge page.
- ui.adsabs.harvard.edu: redirects to a JavaScript app; errata checked through Crossref instead.
- hive.utah.edu catalog search: 404.
- web.archive.org CDX listing: 429 (the availability API and the two snapshot downloads worked).
- api.github.com: rate-limited after eight searches ("Aarseth hermit" and "AstroGrav" searches not run).

## p9-2017-vn112-pair (de León et al. 2017, arXiv:1701.02534)

**Missing:** common-epoch, unrounded elements for both objects (we get pole separation 4.0646° vs 4.056° ± 0.003°); the Monte Carlo model behind "< 0.0002"; the N-body runs.

**Checked**
- https://arxiv.org/abs/1701.02534: one version, no ancillary files, DOI 10.1093/mnrasl/slx003. Confirmed.
- Paper text: elements "available from Horizons (as of 2016 December 18)", epoch 2457800.5; no code/data statement.
- Follow-up by the same authors, https://arxiv.org/abs/1709.06813 (de la Fuente Marcos, de la Fuente Marcos & Aarseth 2017, Ap&SS 362, 198). Confirmed, PDF read.
- https://arxiv.org/abs/1710.07610 (same authors, correlated pairs): no element table for this pair.
- ASCL: NBODY codes ascl:1102.006 (Aarseth; public at the IoA site cited in the follow-up; the authors' modified version is not).

**Found:** Table 1 of arXiv:1709.06813 prints heliocentric and barycentric elements of both objects at the common epoch JD 2457800.5 (474640 heliocentric: i = 25.5848°, Ω = 65.9893°, ω = 327.061°; 2013 RF98: 29.572°, 67.596°, 311.8°). I recomputed from the heliocentric columns: poles 4.0557°, perihelia 14.19° (published 4.056° and 14.2°). The barycentric columns give 4.0589°, so the paper used heliocentric elements. Section 2.2 of the same paper also describes the chance-pair Monte Carlo (10^7 pairs, q > 30 AU, |δ| < 24°).

**Use:** replace the mixed-epoch elements with this table; the pole and perihelion misses close. About an hour. The "< 0.0002" probability becomes attemptable from the Section 2.2 description (half a day; input distributions only partly specified).

**Outcome:** Table 1 confirmed from the follow-up's PDF. The crate now carries its heliocentric and barycentric columns. Heliocentric, common epoch: perihelia 14.187°, poles 4.0557°, velocities 14.062° (published 14.2°, 4.056°, 14.1°); the ledger row is a match within the published 0.003°. Barycentric: poles 4.0589°, the follow-up's own "4.059° ± 0.003°". The mixed-epoch 4.0646° is kept as a recorded miss. The 2016 August separations and the "< 0.0002" probability are unchanged and still not reproduced. `p9-2017-binary-stripping` already carried the heliocentric columns (not the barycentric ones) and compared its 4.056° with the follow-up's 4.059°; it was not changed here. Since then the table has moved to `p9-2017-binary-stripping` (the reproduction of the paper that prints it), which compares barycentric with barycentric, and this crate imports it from there.

## p9-2018-cmb-optical (Baxter et al. 2018, arXiv:1812.08701)

**Missing:** the thermal flux normalisation behind Figs. 3–4 (about 10 mJy at 700 AU, 150 GHz, against our 5.58 mJy Planck value).

**Checked**
- https://arxiv.org/abs/1812.08701: one version ("comments welcome"), no journal reference, no ancillary files. Confirmed. Crossref title search finds no published version.
- Paper text: no code/data statement; only URLs are reference links. Section 2 says "For Planet 9, we follow CHK" (Cowan, Holder & Kaib 2016, https://arxiv.org/abs/1602.05963), baseline "similar to Neptune", emissivity 1.
- Zenodo and web searches for title/first author + code: nothing.
- GitHub API search: rate-limited, not completed for this paper.

**Found:** nothing by the authors. The only relevant pointer is the stated dependence on CHK, whose rounded flux scales to about 10 mJy at 50 K, which our crate already records as a possible but unstated explanation.

**Use:** nothing new. The paper appears never to have been published, so there is no journal version to compare.

## p9-2018-secular-dynamics (Li et al. 2018, arXiv:1806.06867)

**Missing:** the authors' secular code with the inclination sector and their giant-planet treatment; we get a_crit = 218.6 AU against the abstract's "a ≳ 250 AU".

**Checked**
- https://arxiv.org/abs/1806.06867: two versions, no ancillary files, DOI 10.3847/1538-3881/aae83b. Confirmed.
- Paper text: uses Mercury (hybrid) and REBOUND ias15; acknowledgements name no code release; no URLs.
- https://iopscience.iop.org/article/10.3847/1538-3881/aae83b: reachable; no supplementary data or code statement in the part read (page truncated at 100k characters).
- ASCL: Mercury ascl:1201.008, REBOUND ascl:1110.016, celmech ascl:2302.005 (co-author Hadden's package, public, but not this paper's code).
- Web/Zenodo searches for authors + code: nothing.

**Found:** no code. But Section 2.2.1 of the paper itself says: "when a increases to ∼ 210 − 300 AU, Δϖ stops circulating and starts to librate around 180°". The 250 AU in the abstract is the middle of a stated band, not a sharp threshold. The paper is also inconsistent about which giants are folded into J2 (all four in Sect. 2; three plus a point-mass Neptune in Sect. 3).

**Use:** compare 218.6 AU against the 210–300 AU band (it is inside) and say so in the ledger; adding Neptune to the J2 term is a cheap test of the remaining offset. One to two hours. An exact match still needs the unreleased code.

## p9-2018-similar-orbits (Khain et al. 2018, arXiv:1810.10084)

**Missing:** orbit-fit covariance matrices of the three objects; the 9 June 2018 MPC orbit file; Mercury6 clone runs.

**Checked**
- https://arxiv.org/abs/1810.10084: one version, no ancillary files, DOI 10.3847/1538-3881/aaeb2a. Confirmed.
- Paper text: "Software: WCSfit, mp ephem (https://github.com/OSSOS/liborbfit), pandas …"; no data statement.
- https://iopscience.iop.org/article/10.3847/1538-3881/aaeb2a: only Table 1 as ASCII; no covariances. Confirmed (page truncated).
- DES Y4 TNO catalogue, https://arxiv.org/abs/1909.01478, ancillary `destno_main.fits` (153 kB) and `destno_aux.fits`. Confirmed, downloaded, parsed.
- https://github.com/bernardinelli/DESTNOSIM: survey simulator, no object catalogue. Confirmed.
- DES Y6 catalogue (https://arxiv.org/abs/2109.03758): "table of objects will be made available post peer review"; no URL found. Lead.
- Wayback Machine: MPC lists captured 2018-06-12 and 2018-06-17. Confirmed.

**Found**
- `destno_main.fits` has, per object, a, e, i, ω, Ω, T_p with sigmas, the Cartesian state and its full 6×6 covariance (`Sigma_x_x` … `Sigma_vz_vz`). 2016 QV89 is in it (DES0141; a = 171.614 ± 0.164 AU, a later fit than Khain's 171.70 ± 0.05). 2016 QU89 and 2013 UH15 are not.
- http://web.archive.org/web/20180612142051/https://www.minorplanetcenter.net/iau/lists/TNOs.html and http://web.archive.org/web/20180617115641/https://minorplanetcenter.net/iau/lists/Centaurs.html: MPC TNO and Centaur/SDO lists at epoch 20180323 (= JD 2458200.5, the paper's epoch), heliocentric, a rounded to about 1 AU for distant objects.

**Use:** the archived lists allow the MPC Set 1/Set 2 fractions (3.2%, 0.077%) to be attempted (about a day; low-precision heliocentric elements, so expect approximate agreement). The QV89 covariance shows the real correlation structure but covers one object of three, so the 0.0109 vs 0.0091 miss does not close.

## p9-2020-engineering-orbit (Finch & Galiazzo 2020, arXiv:2001.09150)

**Missing:** nothing external; the paper's V = 18.93 does not follow from its own H, G, distances and 10° phase (we get 18.78; 10° is impossible at 84 AU).

**Checked**
- https://arxiv.org/abs/2001.09150: one version, no journal reference, no ancillary files. Confirmed. The PDF carries an "Astrophysics and Space Science (2019)" template header, but Crossref has no such article.
- Paper text: only URL is Johnston's Archive (TNO diameters).
- Authors' later work: https://arxiv.org/abs/2606.00612 (Galiazzo & Finch, 30 May 2026). Confirmed, PDF read.

**Found:** no code. The 2026 paper states its orbit "is very different from that of our earlier paper (Finch & Galiazzo 2020)" (a = 510 AU, e = 0.39 in place of 233 AU, 0.65) and computes the magnitude "using a Phase angle equal to 0.68", which is the maximum phase we derived for that distance. It does not mention 18.93 or issue a correction.

**Use:** cite the follow-up in the crate doc as the authors implicitly dropping the 10° phase and superseding the orbit. No code to run; 15 minutes of documentation.

## p9-2020-ism-forces (Hoang & Loeb 2020, arXiv:2005.01120)

**Missing:** nothing external; Eqs. (6) and (15) prefactors (5.7 g, 4.8e3 g) disagree with their own formulas by powers of 3.

**Checked**
- https://arxiv.org/abs/2005.01120: three versions, no ancillary files, DOI 10.3847/2041-8213/ab92a7. Confirmed.
- v1, v2, v3 PDFs compared: v2 and v3 both print 5.7 g (Eq. 6), 4.8 × 10^3 g (Eq. 15), 6.6 (Eq. 4), 0.085 (Eq. 14), 89.4 g (Eq. 17); v1 has a different equation set and lacks these.
- Crossref: ApJL 895, L35; no update/erratum registered.
- https://iopscience.iop.org/article/10.3847/2041-8213/ab92a7: HTTP 429 on three attempts. Not read.
- Paper text: no code or data statement (closed-form paper).

**Found:** nothing. The inconsistent prefactors persist through the final arXiv version and no erratum exists.

**Use:** none. The one open item is confirming the published ApJL equations match v3 (five minutes once IOP is reachable).

## p9-2020-secular-octupole (Köhne & Batygin 2020, arXiv:2008.11242)

**Missing:** the 119 "polar corridor" trajectories from Batygin et al. (2019) that seed S2; the one retrograde S2 particle that seeds S3 (capture 15.1% vs 4.0%); Lyapunov set-up.

**Checked**
- https://arxiv.org/abs/2008.11242: one version, no ancillary files, DOI 10.1007/s10569-020-09985-1. Confirmed.
- Paper text: Mercury6 hybrid; "REBOUND code which is freely available at https://github.com/hannorein/rebound"; no data statement.
- https://authors.library.caltech.edu/records/26a1k-mey38: only the PDF; related link is REBOUND. Confirmed.
- https://link.springer.com/article/10.1007/s10569-020-09985-1: redirects to a cookie/authorisation page; not read.
- Batygin et al. (2019), https://arxiv.org/abs/1902.10103: text searched, no data or code link.
- CaltechDATA (https://data.caltech.edu) searches for Batygin, Köhne: nothing for this paper.
- ASCL: Mercury ascl:1201.008, REBOUND ascl:1110.016.

**Found:** only the integrators. Neither the 119 source trajectories nor the S3 seed state is published anywhere I could find. The paper gives no "available on request" statement.

**Use:** none beyond what we have. S2/S3 stay on stand-in seeds.

## p9-2021-close-encounters (de la Fuente Marcos & de la Fuente Marcos 2021, arXiv:2102.02220)

**Missing:** why the text's aphelion census (9/18/23 below 300/400/500 AU) and period range (1867–50116 yr) differ from Table B.1 (7/18/22; 1840–60945 yr).

**Checked**
- https://arxiv.org/abs/2102.02220: one version, no ancillary files, DOI 10.1051/0004-6361/202140311. Confirmed.
- Paper text: data "retrieved (as of 11-January-2021) from JPL's SBDB and HORIZONS" with Astroquery, epoch 2459000.5; Table B.1 is barycentric; Appendix C repeats the search with heliocentric elements but prints no heliocentric element table. No code statement.
- https://www.aanda.org/articles/aa/full_html/2021/02/aa40311-21/aa40311-21.html: HTTP 403. Not read.
- JPL Horizons API (https://ssd.jpl.nasa.gov/api/horizons.api): queried heliocentric osculating elements at JD 2459000.5 for all 39 objects. Confirmed.
- ASCL: Astroquery ascl:1708.004.

**Found:** the heliocentric period of 445473 (2010 VZ98) at that epoch is 1867.3 yr, exactly the paper's lower bound (Table B.1 barycentric gives a minimum of 1840 yr, for a different object). So the Sect. 1–3 summary numbers were very likely computed from heliocentric elements, not from Table B.1. With today's orbit solutions the heliocentric census is 10/17/21 and the maximum period 71,686 yr, so it does not match exactly: several orbits (2013 FS28, 2016 TP120, 2014 FE72, 2015 KG163) have been refitted since January 2021 and Horizons serves only current solutions.

**Use:** record "heliocentric elements" as the likely cause, with the 1867 yr match as evidence; an exact census needs the January 2021 heliocentric solutions, which I could not find archived. Two hours to add the Horizons-based check.

## p9-2021-oort-cloud (Batygin & Brown 2021, arXiv:2104.05799)

**Missing:** the full-scale ensemble (cluster-phase IOC formation, then 4.5 Gyr with Neptune, P9, passing stars and the Galactic tide) behind f_ϖ = 67% vs 88%.

**Checked**
- https://arxiv.org/abs/2104.05799: one version, no ancillary files, DOI 10.3847/2041-8213/abee1f. Confirmed.
- Paper text: mercury6 (conservative Bulirsch–Stoer for the cluster phase); no URLs, no data or code statement.
- https://iopscience.iop.org/article/10.3847/2041-8213/abee1f: HTTP 429. Not read.
- CaltechDATA searches (Batygin, "Oort cloud"): nothing. Zenodo: nothing.
- https://web.gps.caltech.edu/~kbatygin/ redirects to https://www.konstantinbatygin.com/ (not followed further). Lead.
- ASCL: Mercury ascl:1201.008.

**Found:** only Mercury6. No initial conditions, IOC particle lists or outputs are released.

**Use:** the observable is the fraction of late-time dynamical footprints, not surviving end states. A bounded direct Neptune/P9 calculation now measures this statistic with JSU J2/J4 and the vertical Galactic tide. Synthetic initial conditions and omitted field-star passages still prevent a full reconstruction; see the crate README for the run provenance, cost and results. The completed 96-body cloud gives 68.3962% (145/212 footprints from 14 bodies), versus 67%; this small synthetic sample is context-only, with leave-one-body-out fractions of 50.0%–77.1% and no unresolved retirements. The disk gives 69.4887% (2963/4264 footprints from 42 bodies), below the paper's 88%; the 21-point population contrast is not reproduced. Both 4.5 Gyr runs completed in under 46 minutes on six threads, with zero unresolved retirements.

## p9-2021-orbit (Brown & Batygin 2021, arXiv:2108.09868)

**Missing:** the paper's 11-object sample with its per-object bias functions (clustering 99.6%; we get 98.9% on 10 objects with an analytic bias); the 121-simulation likelihood grid; the actual posterior samples (we resample medians).

**Checked**
- https://arxiv.org/abs/2108.09868: two versions, no ancillary files, DOI 10.3847/1538-3881/ac2056. Confirmed.
- https://iopscience.iop.org/article/10.3847/1538-3881/ac2056: Tables 1 and 2 offered as ASCII (`…/162/5/219/suppdata/ajac2056t1_ascii.txt`, `…t2_ascii.txt`); the files themselves returned empty to a direct fetch. Both tables are also printed in the arXiv PDF.
- CaltechDATA: https://data.caltech.edu/records/w8rjd-z2291 (v1, DOI 10.22002/D1.2098) and https://data.caltech.edu/records/8fjad-x7y61 (v3, DOI 10.22002/8fjad-x7y61). Confirmed, files downloaded.
- Brown & Batygin (2019), https://arxiv.org/abs/1901.07115 (the bias algorithm): no code or data link.
- https://mikebrown.caltech.edu/: no code or data links. ASCL: emcee ascl:1303.002, HEALPix ascl:1107.018.

**Found**
- `reference_population.csv` (12.4–13 MB, CC0): 100,000 draws from the paper's posterior with mass, a, e, i, ϖ, Ω, M at epoch JD 2458270.0, RA/Dec, distance, radius, albedo, V. My read: medians m = 6.25, a = 382 AU, i = 15.5°, q = 299 AU, matching the abstract.
- Table 2 of the paper: all 121 simulations with (m9, a9, i9, e9, ϖ9, Ω9), maximum log-likelihood ℓ, Δℓ and particle counts.
- Not found: bias functions or any analysis code.

**Use:** swap the split-normal resampling for the real samples, which carry the true correlations (half a day, and it feeds the ZTF/DES/PS1 crates). Fit our GP to the Table 2 likelihoods to reproduce the posterior without CPU-days of N-body (one to two days). The 99.6% figure stays open: the bias functions are not released.

## p9-2021-ztf (Brown & Batygin 2021, arXiv:2110.13117)

**Missing:** per-field ZTF depth/cadence and the reference population; we get 52.1% excluded against a target our code records as 56.4%.

**Checked**
- https://arxiv.org/abs/2110.13117: one version, no ancillary files, DOI 10.3847/1538-3881/ac32dd. Confirmed.
- Paper text: "The sample, permanently archived at https://data.caltech.edu/records/2098 (Brown 2021) …", which "also indicates which objects from this population would have been detected in the ZTF survey". A footnote says to contact the first author to add a survey.
- https://iopscience.iop.org/article/10.3847/1538-3881/ac32dd: no supplementary files. Confirmed.
- CaltechDATA records above. Confirmed.

**Found** (https://data.caltech.edu/records/w8rjd-z2291, CC0, 12.6 MB total)
- `reference_population.csv` with a per-object `ZTF` flag (0/1). The detected fraction is 56,173 / 100,000 = 56.17%. The paper says "56%"; I could not find "56.4%" in the paper, so our target value should be rechecked.
- `mag_limit.fits` (55 kB): ring-ordered HEALPix map of the 95% completeness limit (ZTF only in v1; "combined ZTF and PS1" in v3).
- `overview_map.pro`, `draw_mag_limits.pro` (IDL plotting examples), `README.TXT`.
- v3 (https://data.caltech.edu/records/8fjad-x7y61) adds `DES` and `PS1` flags: 10.19% and 68.75% detected; 78.26% by any survey.

**Use:** run our detection model on the authors' own population and compare object by object with their `ZTF` flag, using `mag_limit.fits` as the depth map in place of the declination cut and logistic depth. That isolates the residual exactly. One day. The v3 flags also give per-object truth for the DES and Pan-STARRS crates.

## Sites not reached

- iopscience.iop.org: HTTP 429 for 10.3847/2041-8213/ab92a7 and 10.3847/2041-8213/abee1f (other IOP pages loaded); suppdata ASCII files for ac2056 returned empty.
- www.aanda.org: HTTP 403.
- link.springer.com: redirect to an authorisation page, not followed.
- ui.adsabs.harvard.edu: redirects to scixplorer.org (JavaScript app), not read; Crossref used for errata instead.
- api.github.com repository search: rate-limited after two queries; GitHub coverage is therefore by web search and direct repo pages only.

## p9-2022-des — Belyakov, Bernardinelli & Brown 2022 (AJ 163, 216)

**Missing:** the real DES injection/recovery (ours 3.2% unique exclusion vs 5%).

**Checked**
- arXiv abs: 1 version, no anc, DOI 10.3847/1538-3881/ac5c56.
- PDF: footnote 1 `https://github.com/bernardinelli/DESTNOSIM`; Sect. 3 cites `https://data.caltech.edu/records/11545`.
- ASCL: no DESTNOSIM entry.

**Found (confirmed)**
- `https://data.caltech.edu/records/11545` redirects to `https://data.caltech.edu/records/0yypt-j3n93` (DOI 10.22002/D1.11545, "Planet Nine reference population, Version 2.0", CC0). `reference_population.csv`, 12.7 MB: 100,000 synthetic planets with per-object `ZTF` and `DES` flags. Version 3 (`8fjad-x7y61`) adds `PS1`.
- I computed from the flags: DES detected **10,187**; ZTF **56.17%**; ZTF or DES **61.206%**; DES-only **5.033%**. These are the paper's numbers exactly.
- DESTNOSIM (no licence file; Python, needs `spacerocks`): confirmed repo. Exposure table `data/y6a1c.exposures.positions.fits` is a git-lfs pointer (14.3 MB) plus CCD corners.

**Use:** read the CSV instead of `generate_reference_population` and the box footprint; the published flags give 5.03% directly. About 1 day. Re-deriving the flags (DESTNOSIM port with the LFS exposure list) is 1–2 weeks and unnecessary for the headline. Note the paper's "11709 cross the footprint" is not a column; only the detected flag is.

## p9-2022-gomes-tracking — Gomes, Murray, Gomes, Holman & Bernstein 2023 (PSJ 4, 66)

**Missing:** per-point epochs and weights; H-based masses of 323 asteroids; Cassini ranges 2014–2017 (we filled at mean cadence).

**Checked**
- arXiv abs: v1, v2, no anc, no comments. PDF: no code statement; uses REBOUND variational equations + REBOUNDx; footnotes 3 and 4 give the data sources.
- PSJ page `https://iopscience.iop.org/article/10.3847/PSJ/acc7a2`: HTTP 429 three times, not read.
- GitHub: `gbernstein` (13 repos: orbitspp, astrometry, mbanoise = a paper's TeX; none is this forecast). No account found for the first author. Zenodo: nothing.

**Found (confirmed)**
- JPL files `https://ssd.jpl.nasa.gov/planets/obs_data.html` (per-point epochs and sigmas; already used by us as bin counts).
- INPOP Astrometric Planetary Data Base, Saturn spacecraft page `http://www.geoazur.fr/astrogeo/observations/base/saturn_div2b.html`: `cassini_apdb/Cass_Nav.txt` (572 points, 2006–2016), `Cass_TGF.txt` (42), `Cass_GF.txt` (9, 2017), with `ReadMe.txt` (Di Ruscio et al. 2020, 623 normal points). Columns: station, decimal-year UTC, two-way range residual relative to INPOP19a (m); no per-point sigma. 16 kB total. This is the paper's "complete set of Cassini data points" from footnote 4.
- REBOUND (ascl:1110.016), REBOUNDx (ascl:2011.020): public, GPL-3.

**Use:** replace the filled Cassini years with the 623 real epochs from the canonical `p9-core/data/cassini/` table. The files supply no per-point sigmas; any adopted weighting must be explicit. That tests whether real sampling breaks the ring–planet degeneracy at the pole. 1–2 days. The H-based asteroid masses remain unpublished. Verdict: UNDERLYING TOOL PUBLIC.

**Outcome:** done in `crates/p9-2022-gomes-tracking/src/observations.rs` (`CassiniRanging`). The mean-cadence fill is gone; Cassini ranging is the JPL file (196 points, 2004.4–2014.4) plus the 623 INPOP19a points read through `p9_core::data::cassini`, the reading of Section 5.1 as written, with Table 3's collective 0.2 m shared uniformly (no per-point sigmas exist in either source; Di Ruscio et al. 2020, where the INPOP ReadMe says they are given, was not readable: A&A returned 403). Residual values do not enter a Fisher forecast; as a check, the group scatter (RMS 4.70 m navigation, 17.48 m Titan, 3.24 m Grand Finale) implies a collective 0.193 m against Table 3's 0.2 m. Two-day step, nominal min / median / max: 0.126 / 0.169 / 3.69 before, 0.129 / 0.175 / 3.70 after (published 0.12 / 0.22 / 1.07); Old + Juno/Cassini median 0.216 → 0.227 (0.35). The alternatives (JPL then INPOP; INPOP only; INPOP with group-RMS sigmas) give nominal medians 0.170, 0.213 and 0.235 but polar maxima 3.70–3.72 in every case: real sampling does **not** break the ring–planet degeneracy at the pole, so the maximum stays a miss. Still unpublished: the paper's per-point weights and pipeline, the H-based asteroid masses, and INPOP19a's covariance.

## p9-2022-iras-candidate — Rowan-Robinson 2022 (MNRAS 510, 3716)

**Missing:** nothing external. Our export grades a thermal inversion (176.8 AU) against an astrometric fit (225 AU).

**Checked**
- arXiv abs: v1, v2, no anc. PDF "Data availability": "All data used in this paper have been taken from public archives."
- MNRAS page `https://academic.oup.com/mnras/article/510/3/3716/6428411` (confirmed): one supplementary PDF (`stab3212_supplemental_file.pdf`, named `MRRplanetx3supp.pdf`), the "plots of individual scans (available online)". Signed URL; not downloaded.
- Zenodo: nothing by the author.

**Found**
- The 225 AU method is in Sect. 6: a parallactic ellipse of semi-major axis `alpha(arcmin) = 3438/d(AU)`, semi-minor `alpha cos(beta)`, plus a straight-line proper motion of length `d^-1.5` per year at position angle theta, fitted to the HCON positions and dates of Table 2 (20.3 arcmin in 11.9 weeks). Result: d = 225 ± 15 AU, theta = 205 ± 80 deg, centre (lambda, beta) = (13.62, 71.62).
- Tools named: IRSA Scanpi (web service), Find_Orb (ascl:2202.016; public, used only for Fig. 8).

**Use:** implement the ellipse-plus-drift fit on Table 2 positions and compare that with 225 AU; keep the thermal inversion as a separate, ungraded number (Fig. 9 treats 0.57 Jy at 210/225/240 AU as loci in T–R, not as a distance estimate). About 1 day. Verdict: UNDERLYING TOOL PUBLIC; no author scripts.

**Outcome:** done in `crates/p9-2022-iras-candidate/src/astrometry.rs` (round 15). Correction to the above: the positions are in Table 1 (B1950 RA/Dec of R20593+6413, R20592+6411, R20562+6408); Table 2 is the per-pass detection profile and Table 3 the paper's orbit positions at the four pass epochs. The fit uses exact Earth-to-body geometry (Earth from the JPL approximate Keplerian elements, `KeplerEarth` in p9-core), whose ellipse has semi-minor axis α sin β rather than the text's α cos β; that geometry with the drift at the circular orbital rate 2π d^-1.5 rad/yr reproduces Table 3 to 0.09 arcmin rms (refit 222 AU). On the Table 1 positions (pass 1, pass 1, pass 4): d = 233 AU, 68% profile interval 192.5-247 AU, with a per-coordinate error of 0.87 arcmin estimated from the fit (the paper prints none). Graded as an interval against 225 ± 15 AU: agrees. With the drift read literally as d^-1.5 rad/yr: 219.5 AU (206.5-234.5).

## p9-2022-uranus-tilt — Lu & Laughlin 2022 (PSJ 3, 221)

**Missing:** the migrating N-body forcing (our smooth Colombo-top sweep peaks at 87.2° vs 103.49°).

**Checked**
- arXiv abs: 1 version, no anc. PDF Sect. 5: "For a compiled list of all our simulation results as well as the source code used, see www.github.com/tigerchenlu98/tilting-uranus."

**Found (confirmed)** `https://github.com/tigerchenlu98/tilting-uranus` (407 kB, last push 2022-01-27, **no licence file**):
- `full_sim.py` (Sects. 5.1, 5.3): REBOUND + REBOUNDx `modify_orbits_forces`; Sun, four giants with printed elements, Planet Nine starting at 40 AU with `tau_a = tmax / ln(460/40)`, `tmax = 1e8` yr; rotates to the invariable plane; saves Uranus i, Omega, e, varpi every 100 yr.
- `spin_eom.py`: Ward (1979) spin equations driven by interpolated p, q, h, k, over alpha = 0.05…5.95 arcsec/yr.
- `stochastic_sim.py` (Sect. 5.4).
- `results_table.pdf` (105 kB): every run with m9, final a9, e9, i9, i_U, alpha_max, theta_max, stability.

The showcase is Table 1 run 43: m9 = 10, e9 = 0.5, i9 = 20°, a9,f = 445.4 AU, alpha = 5.305 arcsec/yr. The table and figure caption say **103.46°**; the body text says 103.49°.

**Use:** port the set-up (initial elements, migration law, Ward equations) to Rust, or run the scripts for a reference trajectory. The run is chaotic, so expect agreement in distribution (the table gives ~190 runs), not to 0.01°. 2–4 days.

## p9-2023-radial-distribution — Nesvorný, Bernardinelli, Vokrouhlický & Batygin 2023 (Icarus 406, 115738)

**Missing:** the encounter list (Fig. 3), star speed/orientation, the 4.6 Gyr stage, the DESTNOSIM exposure replay.

**Checked**
- arXiv abs: 1 version, no anc, no DOI listed. PDF footnote: DESTNOSIM on GitHub.
- Published PDF (co-author copy, confirmed) `https://astro.troja.mff.cuni.cz/davok/papers/distant_TNOs_Icarus2023.pdf`: "**Data availability** — Data will be made available on request." The corresponding author's address is printed on the paper.
- ScienceDirect: HTTP 403.
- First author's page `www2.boulder.swri.edu/~davidn/`: TLS chain fails; Wayback copy of 2025-12-16 read: only older programs (FMFT, Snail, HCM), nothing for this paper.
- Zenodo: nothing.

**Found**
- DESTNOSIM `https://github.com/bernardinelli/DESTNOSIM` (confirmed; exposure list is git-lfs, 14.3 MB).
- SWIFT (`swift_rmvs4`), ascl:1303.001, public; the authors' cluster-modified version is not.
- Stellar species table: Heisler, Tremaine & Alcock 1987, Icarus 70, 269 (paper table; not opened).

**Use:** only the DES bias step can be closed from public material (port the exposure replay; 1–2 weeks). The encounter history and the 10⁶-particle 4.6 Gyr end states exist only with the authors.

## p9-2023-uranus-ranging — Bucko, Soyuer & Zwick 2023 (MNRAS Lett. 524, L32)

**Missing:** spacecraft initial state; how posterior width is measured; our widths are ~3× larger.

**Checked**
- arXiv abs: v1, v2, no anc. PDF and MNRASL page (`https://academic.oup.com/mnrasl/article/524/1/L32/7192443`, confirmed): "Data availability: The JPL HORIZONS System is publicly accessible." No supplementary files, no code link. Software named: emcee (ascl:1303.002), multiprocess, astroquery.
- Companion paper Zwick, Soyuer & Bucko 2022 (`https://arxiv.org/abs/2204.07242`, read): no code statement; one GitHub link, to mission-design slides under `github.com/ice-giants/papers` (truncated in the PDF; not opened). It says the results "will be updated with updated initial conditions once an official mission plan is made available".
- GitHub: `jbucko` (5 repos, none related), `soyuerd` (2, none related); no account found for the third author. Zenodo: nothing.

**Found:** nothing beyond emcee.

**Use:** nothing new. The factor of ~3 in effective noise stays unexplained. Verdict: NOTHING FOUND.

## p9-2024-occultation-network — Gomes & Bernstein 2025 (PSJ 6, 19)

**Missing:** the survey simulation that yields 2000–3000 events per clear hour (ours ~900).

**Checked**
- arXiv abs: v1, v2, no anc. PDF: no code or data statement; REBOUND + REBOUNDx; inputs are MPC orbits, Gaia, LSST PSTN-054, `3d-asteroids.space`.
- PSJ page `https://iopscience.iop.org/article/10.3847/PSJ/ad9f5b` (confirmed, both halves): acknowledgements only (NSF AST-2205808); no software or data section, no machine-readable tables.
- GitHub `gbernstein`: no occultation repository. Zenodo: nothing. NSF public-access copy `https://par.nsf.gov/servlets/purl/10628992` (lead, not opened).

**Found:** nothing beyond REBOUND/REBOUNDx.

**Follow-up:** Murray (2023), directly cited for albedos, publishes a CC-BY-4.0 catalogue at [DOI 10.5281/zenodo.7796841](https://zenodo.org/records/7796841). The reproduction now uses a compact conditional distribution derived from its predicted log-albedos and intrinsic scatter. This changes 906 events/clear hour to 883 and does not close the 2000–3000 gap. The survey code is still unavailable; telescope doubling does not establish duty cycle as the cause. [Input recipe and audit](../crates/p9-2024-occultation-network/data/albedo-source.md).

## p9-2024-panstarrs — Brown, Holman & Batygin 2024 (AJ 167, 146)

**Missing:** the three archived injection/recovery results (ours 72.0% vs 78%).

**Checked**
- arXiv abs: 1 version, no anc. PDF Sect. 5: "All parameters and distributions of the Planet Nine reference population, including flags for whether the objects would have been found by ZTF, by DES, or by PS1, can be found permanently archived at https://data.caltech.edu/records/8fjad-x7y61".

**Found (confirmed)** `https://data.caltech.edu/records/8fjad-x7y61` (DOI 10.22002/8fjad-x7y61, "Planet Nine reference population, Version 3.0", 2023-04-05, CC0):
- `reference_population.csv`, 13.0 MB, md5 `a38fa7579b4c9938b3deebecda55a845`. Columns: index, mass, a, e, inc, varpi, Omega, M, ra, dec, R, rad, albedo, V, ZTF, DES, PS1. Epoch JD 2458270.0, J2000 heliocentric.
- `mag_limit.fits` (55 kB, ring-ordered HEALPix 95% completeness limit, ZTF+PS1), two IDL example scripts, PNG maps, README.
- Computed from the flags: PS1 68.745%; any of the three **78.26%**; PS1-only 17.05%.

**Use:** load the CSV and count flags; this gives the paper's 78% exactly and also the true BB21 sample for every other crate that uses the reference population. About 1 day. The PS1 pipeline itself (detection linking over 244 million objects) is not released.

## p9-2024-siraj-orbit — Siraj, Chyba & Tremaine 2025 (ApJ 978, 139)

**Missing:** the paper's object sample and the 300-simulation likelihood (ours 7.0 vs 4.4 Earth masses, different sample).

**Checked**
- arXiv abs: v1, v2, no anc (TeX source 5.3 MB, not downloaded). PDF: no code statement; REBOUND/MERCURIUS.
- ApJ page `https://iopscience.iop.org/article/10.3847/1538-4357/ad98f6` (confirmed): no software or data section.
- GitHub: no relevant account or repository. Zenodo: nothing by the authors.

**Found**
- Machine-readable tables linked from the ApJ page: Table 1 (51 stable/metastable TNOs) `https://iopscience.iop.org/0004-637X/978/2/139/suppdata/apjad98f6t1_ascii.txt` and Table 2 (planet parameters and log-likelihoods of the top-2σ simulations) `…/apjad98f6t2_ascii.txt`. Links seen on the page; my direct fetch returned an empty body (bot protection), so contents are unverified there. Both tables are printed in the arXiv PDF.
- The covariance matrix is in Sect. 4.

**Use:** switch to the paper's Table 1 sample and compare our ridge with Table 2's simulations (1–2 days). The likelihood itself needs the unreleased simulation outputs (12,960 particles per run, evolved for 1–2 Gyr); the separate 4 Gyr integrations classify observed-object clones. The final Gaussian-fitting step can be checked from Table 2 without rerunning the dynamics.

**Outcome:** Tables 1 and 2 read from the arXiv v2 LaTeX source (`https://arxiv.org/e-print/2410.18170v2`; the journal's ASCII files still returned empty) and archived in `crates/p9-2024-siraj-orbit/data/` with checksums; Table 1's counts (51 objects, 11 asterisks, 24 beyond 150 AU, 30 with 35.4 ≤ q ≤ 42 AU) match the text. Corrected: the calibration anchor κ 1.09 → 1.275 ("2.7σ at n = 21" is from the 2026 follow-up, arXiv:2604.25990, not this paper; Table 1 has 20 objects beyond 170 AU, R = 0.537), mass 1σ 1.0 → 1.1 and inclination 1σ 1.7° → 5.0° (Sect. 4), and p9-survey's assumed e = 0.30 ± 0.10 → the published 0.29 ± 0.13. The calibration correction moved the headline from 6.96 to 5.95 Earth masses; the later [Brown membership correction](brown-2017-sample-audit.md) supersedes 5.95 with 5.53093, against 4.4 (still a miss; 4.4 on the paper's own sample by construction). The quadrature tension against Brown & Batygin 2021 drops from 2.11σ to 1.75σ; under the published covariance the 2021 point is at Mahalanobis 4.46. Table 2: ln(m/a_p³) scatters 0.22 across the 58 runs, q_p/m_p 0.12. The new `fit_step` implementation recovers the printed mean and covariance from these 58 published likelihoods (4.38463 Earth masses, 287.217 AU, e=0.294976, i=6.83645°). This is a verified final-fit check, not independent dynamics and not the graded result. Its log-likelihood MSE is 0.380720 versus the printed 0.39; excluding simulation 237 gives 0.280535 versus 0.28. The 5.53093-versus-4.4 ledger miss is unchanged.

## p9-2025-akari-refutation — Chen, Goto, Yamamura et al. 2025 (PASA)

**Missing:** where "10 to 25 arcmin" comes from (we get 22.918′ at 300 AU).

**Checked**
- arXiv abs: 1 version, no anc; comments link a Google Doc (`https://docs.google.com/document/d/1WUfVFAe-cWPEq4YJVCMagR3PaN_dudgWsGs9oZnVvQc`), read: a lay summary, no data.
- PDF: no data or code statement. PASA page (`https://www.cambridge.org/core/product/identifier/S1323358025100374/type/journal_article`, first 100k characters read): same sentence, no distance range attached, no supplementary links seen.
- Cowan, Holder & Kaib 2016 (`https://arxiv.org/abs/1602.05963`), the cited source of the formulas.

**Found**
- Cowan Eq. 6: annual parallax `p = 5 arcmin (d/700 AU)^-1`; Eq. 4: `0.3 arcsec/day (d/700 AU)^-1.5`.
- Twice Eq. 6 gives 10′ at 700 AU and 25′ at 280 AU (23.3′ at 300 AU). The exact `2/d` gives 24.6′ at 280 AU and 22.9′ at 300 AU.
- The proper-motion range 0.6–3.2′ is Eq. 4 over half a year at 900 and 300 AU (I get 0.63′ and 3.25′), matching the "300 to 900 au" of Sect. 3.6. The parallax over that range would be 7.6–22.9′.

**Use:** the 25′ endpoint is not a 300 AU value. It is consistent with a round-number reading of Cowan's formula over about 280–700 AU; the paper's explicit 300 AU figure is the 22.9′ we reproduce. This is my inference, not an author statement. Regrade against 22.9′; under an hour.

## p9-2025-oort-structures — Torres 2026 (A&A 708, A301)

**Missing:** the 200 NBODY6++GPU encounter histories; the set-up difference behind Compact 1 (2.4% vs our 9.5–11.3%).

**Checked**
- arXiv abs: v1, v2, no anc. PDF (v2): no data or code statement; "An animation is available on the A&A website."
- A&A pages (`https://www.aanda.org/articles/aa/full_html/2026/04/aa54978-25/aa54978-25.html`): HTTP 403, not read.
- ASCL: no LonelyPlanets entry. GitHub: no account found for the author. Zenodo: nothing.

**Found (confirmed)**
- `https://github.com/spzwart/LonelyPlanets` (Apache-2.0, 623 kB, last push 2025-03-15): an independent AMUSE reimplementation by Portegies Zwart of the Cai et al. scheme. Three-stage scripts (`run_LonelyPlanets_S1/S2/S3.py`) and initial conditions including `ICs/cl_pl_N1000_Rv1pc.amuse` (Plummer, N = 1000, virial radius 1 pc). It is not the NBODY6++GPU + REBOUND version the paper cites (Cai et al. 2015–2018), for which I found no public repository.
- NBODY6++GPU `https://github.com/nbodyx/Nbody6ppGPU` (MIT); REBOUND ascl:1110.016.

**Use:** stage 1 of the AMUSE scripts would give real time-evolving encounter histories for a 2000-star, 1 pc Plummer cluster, replacing our constant-density stand-in (which is far too harsh). That addresses the cluster rows statistically; 3–5 days including an AMUSE install. It does not explain the Compact 1 single-flyby gap.

---

## Sites not reached

- `www.aanda.org` (403 to both curl and fetch).
- `www.sciencedirect.com` (403); a co-author's copy of the published PDF was used instead.
- `www2.boulder.swri.edu` (TLS certificate chain fails); Wayback copy used.
- `iopscience.iop.org/article/10.3847/PSJ/acc7a2` (429, three attempts); IOP `suppdata` ASCII tables returned empty bodies.
- Cambridge PASA page: last 31k characters not read.
- GitHub repository search was rate-limited once; the affected query (flyby/Oort keywords) was not repeated.

## p9-2025-ps1-holman — Holman, Napier, Payne & Kurlander 2025

**Missing:** the search's real spatial completeness. Paper: simulator recovers 75,769/100,000 reference objects (Sec. 8); ours 0.864 with a uniform-depth model.

**Checked**
- https://arxiv.org/abs/2506.02144 — "PSJ accepted 2025 May 23"; no ancillary files.
- PDF: no data/code statement. Software line lists ASSIST, HEALPix, healpy, SciPy only. The simulator is a neural-net logistic regression trained on their catalogue-level injections (Sec. 7); V-to-wgriz colours from Bernardinelli+ 2022 and Jester+ 2005.
- Journal DOI 10.3847/PSJ/addd03 (from search result; IOP page returns a bot challenge). Guessed machine-readable-table URLs return 404.
- GitHub `kjnapier` (spacerocks, pointdexter, skyplot, roboqueue): no PS1 simulator. Zenodo search: nothing.
- https://data.caltech.edu/records/8fjad-x7y61 — confirmed: Planet Nine reference population v3.0 (`reference_population.csv`, 13 MB), the population they used. It carries ZTF, DES and the Brown+ 2024 PS1 results, not the Holman search.

**Found:** only the input population. No trained model, no per-object recovered/missed list, no injection catalogue.

**Use:** nothing new closes the 0.864 vs 0.758 gap. The paper says the weak regions are the Galactic plane where w-band coverage is absent (Fig. 8), which a PS1 exposure-count map could approximate. Effort: days, and still a model.

**Round 11 correction:** the former reproduction was not just a reduced spatial model: it incorrectly described image shift-and-stack, invented a depth gain and combined overlapping PS1 searches independently. The paper uses catalogue injections and a trained linking model, and defers that combination. The corrected original-population brightness diagnostic is context-only (93.12% above its threshold; paper 75.769% above a linking threshold). Its mean efficiency is a separate 92.123912%. The actual trained model/detections remain missing; see `crates/p9-2025-ps1-holman/data/README.md`.

## p9-2025-stacking — Geringer-Sameth, Golovich & Iwabuchi 2025

**Missing:** the Fig. 6 selection: 78% of the reference population already excluded, 18% newly reachable by ZTF stacking; ours 0.21 from a simplified survey union and a single depth cut.

**Checked**
- https://arxiv.org/abs/2509.25428 — "submitted to AJ", report LLNL-JRNL-2011617; no ancillary files; no journal DOI found via Crossref.
- PDF: no data/code statement. Software: Astropy, Astroquery, numdifftools, pandas, SciPy, SSAPy. The search itself uses the HPC code of Golovich+ 2025 (Astron. Comput. 53, 100987; arXiv:2503.08854).
- arXiv:2503.08854 (fetched): "We have begun the process of making our code openly available. It will appear on the LLNL GitHub page after the internal review and the release is complete." GitHub search of org LLNL for "digital tracking": 0 repositories.
- https://github.com/LLNL/SSAPy — confirmed public, MIT.
- Zenodo author search: nothing relevant.

**Found:** SSAPy (orbit propagation) and the public inputs: reference population v3.0 with per-object survey flags (https://doi.org/10.22002/8fjad-x7y61) and ZTF exposure metadata at IRSA.

**Use:** the 78% "already excluded" figure can be taken from the population's own flags instead of our survey union; the per-orbit H10 limit (Eq. 13) still needs the ZTF pointing history. Effort: 2-4 days for a pointing-based depth map; exact Fig. 6 needs their code.

**Round 11 outcome:** a fixed sample of 64 original prior survivors now uses 47,112 real IRSA science-image intersections, with independent propagation, colours and weighted SNR. The derived table is 3.1 MB, with query/checksum recipe. Reach is 13.93% of the original population versus 18%; sampling-only interval 11.27–16.24%, still DIFFERS. Public science-image depth is not the paper's difference-image pixel MAD; per-image noise/calibration and a recovery run remain missing. The 27th-magnitude forecast was also corrected from ZTF to Rubin. See `crates/p9-2025-stacking/data/README.md`.

## p9-2026-cold-classical — Siraj, Chyba & Tremaine 2026

**Missing:** (a) M_CC: Eq. 4 integrates to 1.7e-3 M_Earth, paper quotes ~3e-3 (paper-internal); (b) the free-element catalogue behind Eqs. 20-23 (N = 741).

**Checked**
- https://arxiv.org/abs/2612.08196 — "accepted for publication in ApJ"; no ancillary files; no DOI yet.
- PDF: no data/code statement; REBOUND/MERCURIUS; acknowledgement notes Princeton computing and AI assistance. Sample = objects with free i < 4 deg, 42-47 AU among the 1650 classicals of Volk & Van Laerhoven (2024), free elements from Siraj+ 2025a (ApJL 994, L36).
- ApJL 994, L36 (arXiv:2511.07512), machine-readable Table 1 — confirmed and fetched (186 kB): name, free inclination, free eccentricity, osculating i and e, forced vector components for all 1650 objects. No semimajor axis column.
- https://github.com/katvolk/TNO-classifications (CC-BY-4.0; Zenodo 10.5281/zenodo.10558440) — confirmed: `december-2023-allTNO-classifications.csv`, 3357 rows with class, a, e, i, q.
- GitHub/Zenodo searches for the 2100-run grid: nothing.

**Found:** both tables needed to rebuild the observed sigma_e(a), sigma_i(a) profiles: join on designation, cut 42 <= a <= 47 AU and free i < 4 deg (764 of 1650 pass the inclination cut before the a cut).

**Use:** replaces the transcribed profiles with data and lets us recompute chi^2 (Eq. 24) directly. Effort: about a day. Note the classification table's a may be heliocentric rather than barycentric. The M_CC factor ~1.7 stays unexplained; no code or erratum found.

**Outcome:** both tables are CC-BY-4.0 (L36 is an open-access AAS article; the repository's `License` file and Zenodo record say CC-BY-4.0). The crate now archives a 72 kB derived table (`crates/p9-2026-cold-classical/data/classicals.csv`: designation, a, free i, free e for the 1650 classicals, with URLs, checksums and a standard-library `refresh.py`); the two sources list the classicals in the same order and the join is checked on every row by designation and osculating inclination. The rebuilt sample has 742 objects against the paper's 741 (bins 125/276/221/82/38 against 125/275/221/82/38; 1345 against 1342 at 42-47 AU before the inclination cut). Per-bin Rayleigh modes reproduce Eqs. 20-21 within 0.5σ of the paper's bootstrap errors (largest: 44.5 AU σe 0.05145 against 0.052), and a seeded 10³-resample bootstrap reproduces Eqs. 22-23 to within 5%. Whole-sample modes are σe 0.0497 (paper ≃ 0.05) and σi 1.51° (paper ≃ 1.7°, Fig. 1; its Sec. 1 cold width is 1.5-1.7°). The χ²ν of Eq. 24 now scores against the computed profiles; the paper-scale run gives 4.45 at 46 Myr (was 4.44). The frame of the classification a is not stated anywhere; it is taken as barycentric, which an Albion spot check and the 1342 count are consistent with. Which object the paper dropped from the 43-44 AU bin cannot be told. The catalogue has no magnitudes or sizes and is not debiased, so it cannot check the M_CC arithmetic: the 0.58 shortfall is an integral of the Kavelaars et al. (2021) size law with the paper's albedo and density and is unchanged.

## p9-2026-earth-class — Lykawka, Bernardinelli & Horner 2026

**Missing:** the migration-built initial population (its a distribution), RESTICK, and paper-scale particle counts; our F_ext and r_sca/det misses trace to the population mix.

**Checked**
- https://arxiv.org/abs/2611.39197 — MNRAS 553(3), DOI 10.1093/mnras/stag2033; no ancillary files.
- PDF and the MNRAS page (fetched): "Supplementary data and simulation outputs are available from the corresponding author upon reasonable request." No supplementary files on the journal page. Contact route given: corresponding author (P. S. Lykawka), addresses on the paper and on http://sites.google.com/site/patryksofialykawka/ (fetched; no downloads).
- Confirmed public, as stated: https://github.com/bernardinelli/DESTNOSIM, https://github.com/bernardinelli/des_tno_catalog, https://github.com/bernardinelli/des_tno_likelihood (GPL-3.0).
- Zenodo author search: 0 records.
- CFEPS L7 synthetic model: https://www.cfeps.net/?page_id=105 lists `L7SyntheticModel-v09.txt.gz`. The site's TLS certificate has expired; the page was read with verification off, the file not downloaded.

**Found:** nothing of the simulations. The DES simulator covers Sec. 4, which we do not attempt. The L7 file would replace our reading of Lykawka & Ito's Fig. 1 for the Control-L7 set-up.

**Use:** exact Table 2 numbers need the authors' outputs (request only). Swapping in the L7 orbit list is a few hours and tests one assumption; it does not supply the migration-built population.

**Outcome (2026-12-31):** no source was used. The ledger now grades our own 4.5 Gyr PX2 #7 run (56 particles, archived in `crates/p9-anim-data/data/p9-2026-earth-class/px2_7_56p_4500myr.json`): F_ext 4 of 16 = 25%, 95% Clopper-Pearson interval 7.3%-52.4%, against Table 2's 59.3%, which is outside the interval. This is a recorded miss.

## p9-2026-flyby-evolution — Pfalzner, Wagner & Bischoff 2026

**Missing:** the 4.56 Gyr paper-scale run (about 21 days on our integrator) and the authors' exact post-flyby population.

**Checked**
- https://arxiv.org/abs/2609.03575 — "submitted to AAS journals"; no ancillary files.
- PDF: no data statement; acknowledgement says data management follows PUNCH4NFDI rules (Pfalzner+ 2026, doi:10.3389/fspas.2026.1760522). Codes: REBOUND/IAS15 for the flyby, GENGA hybrid, 23-day step, four giant planets.
- Pfalzner+ 2024 (arXiv:2409.03342): "The data of the complete parameter study are available on the DESTINY database ... The DESTINY code will be available upon reasonable request."
- https://destiny.fz-juelich.de/datasets/ — confirmed listing of three Jülich Dataverse records. DataCite metadata confirmed: 10.26165/JUELICH-DATA/9Z9K47 (this flyby exactly: 0.8 M_sun, 110 au, 70 deg, 80 deg, 150 au disc) and 10.26165/JUELICH-DATA/LGBORQ (Sun plus four giants, several thousand test particles, 1 Gyr, starting 12,000 yr after periastron). Parameter-study HDF5 files (244-446 MB each) are linked directly.
- https://ascl.net/1812.014 — GENGA public at https://bitbucket.org/sigrimm/genga. Zenodo 7357586 is only a video.

**Found:** the starting population and a 1 Gyr evolution, by the same authors. Not found: the 4.5 Gyr outputs. data.fz-juelich.de returned 403/503 to us, so file lists, sizes and licence are unverified ("openly available" per the metadata).

**Use:** load their post-flyby particles as our initial conditions and compare our loss fractions with theirs at 1 Gyr before spending three weeks on 4.56 Gyr. Effort: 1-2 days once the files can be opened in a browser.

**Re-checked 2026-12-31**
- `https://doi.org/10.26165/JUELICH-DATA/9Z9K47` and `.../LGBORQ`: both HTTP 302 to `https://data.fz-juelich.de/citation?persistentId=doi:10.26165/JUELICH-DATA/<id>`. The DOIs are registered and resolve.
- DataCite REST API (`https://api.datacite.org/dois/10.26165/juelich-data/<id>`): HTTP 200 for both. Verified fields: publisher "Jülich DATA", issued 2025, type Dataset, creators Wagner, F. W. and Pfalzner, S. (Forschungszentrum Jülich). 9Z9K47 title: "Simulation data on the effects of a stellar encounter on the protoplanetary disk of the early Solar System" (150 au disc, mass ratio 0.8, periastron 110 au, 70 deg inclination, 80 deg argument of periastron). LGBORQ title: "Simulation data on the long-term evolution of the Solar System following a stellar flyby" (starts 12,000 yr after periastron, Sun plus four giants, "several thousand massless test particles", 1 Gyr). Both descriptions say "The data can be used for visualising particle properties. The data are openly available via the DESTINY project." `rightsList`, `sizes`, `formats` and `relatedIdentifiers` are all empty, and `contentUrl` and `version` are null. DataCite therefore gives no licence, no file list and no link to the paper.
- Jülich DATA landing pages (`/citation?...`, `/dataset.xhtml?persistentId=...`) and the site root: HTTP 503, a maintenance page ("This service is currently under maintenance ... We wish you all a pleasant Christmas and a Happy New Year!", `Retry-After: 3600`).
- Dataverse API (`/api/datasets/:persistentId/?persistentId=doi:...` for both records, `/api/datasets/export?exporter=dataverse_json|schema.org`, `/api/search`, `/api/info/version`, `/oai?verb=Identify`): HTTP 403, body `Forbidden` (9 bytes).
- https://destiny.fz-juelich.de/datasets/ (HTTP 200): it mirrors files only for 331BQM (eight `dataset_m*.hdf5`, 244-446 MB) and HWRH30 (eight `r3bp_m*.hdf5`, 80-106 MB). For 9Z9K47 and LGBORQ it says only "The dataset is available at the Forschungszentrum Jülich Dataverse"; no direct files are given, and the server serves no directory listing ("File not found").
- Wayback Machine: no snapshot of either landing page or of the API record. The CDX query was rate-limited (HTTP 429). B2FIND has no entry for either DOI. arXiv still lists only v1 with no journal reference.

**Outcome:** not used. Both records resolve as DOIs and their DataCite metadata is confirmed, but file names, sizes, formats and the licence remain **unverified**: the repository was down for maintenance (503) and its API refused access (403) on 2026-12-31. The metadata alone describes LGBORQ as "several thousand" particles over 1 Gyr, so it can at best supply the authors' post-flyby initial conditions and a 1 Gyr check (the Table 1 0.1 and 1 Gyr columns, already in `reference`). It cannot supply the 4.5 Gyr numbers or the 10 Myr 30-40 AU loss that the ledger grades. Nothing in the crate, ledger or film changed. Retry after the Jülich DATA maintenance window, then check the licence before downloading anything.

## p9-2026-flyby-survival — Dahlen, Edelman & Martin 2026

**Missing:** the stellar population actually simulated (Salpeter limits, speed law) and classification details; our rates are 2.75-3 times the paper's.

**Checked**
- https://arxiv.org/abs/2611.41595 — "to be submitted to ApJ"; no ancillary files. PDF: no code statement; REBOUND + IAS15; began as a Tufts class project.
- GitHub repository search "planet 9 stellar flyby": https://github.com/NickDahlen/Astro_Research — confirmed, first author's repository, "mainly for simulating Planet 9's survival of stellar flybys", last push 2026-09-29, no licence file. Files fetched and read: `p9Functions.py`, `p9MassRun.py`, `orbitDownload.py`, `dataParser.ipynb`, Slurm scripts.

**Found (from the source text)**
- Masses: Salpeter on **0.1-3 M_sun** (`np.linspace(0.1, 3, 10000)`), inverse-CDF sampled.
- Speeds: Rayleigh sigma = 21 km/s **truncated to 10-140 km/s**.
- Geometry: star starts at a random point on the 5,000 AU sphere; velocity direction uniform in solid angle inside a cone of half-angle atan(1000/5000) about the Sun direction.
- Planet 9: mass uniform 5-20 M_Earth, a uniform between (200+30m) and (600+20m) AU, e = 0.75 - ((250+20m)/a)^8, i ~ N(30 deg, 1 deg), omega uniform 120-160 deg, uniform true longitude.
- Planets from Horizons at 2020-01-01 as Keplerian elements; resonance test compares resonant argument and period ratio with an unperturbed run within 5% over the last eighth of the run.
- The snapshot differs from the paper: perturbation is a 10% relative change in e (paper: |Δe| >= 0.05), the launcher runs 15,000 yr (paper: 60,000 yr), and the notebook shows 850 clean ejections in 1,024,985 runs (paper: 1,848 in 1,050,040).

**Use:** rerun with the 0.1-3 M_sun, 10-140 km/s population and cone aiming; our own inference (a cap near 1 M_sun) was in the right direction. Table 1's single-speed N column is not in the repository. Effort: 1 day.

**Outcome (2026-12-31):** done; the repository was re-read at commit `5a153eaf` (2026-09-29) and its sampling is now the crate's headline (`Setup::AUTHOR_CODE`), chosen for its provenance. With the paper's stated 60,000 yr schedule and |Δe| >= 0.05 criterion it gives 2,680 ejections, 1,770 clean and 910 messy in 1,050,040 flybys against the published 2,756 / 1,848 / 908 (ratios 0.97 / 0.96 / 1.00, all within 3 sigma), and reproduces the messy share and the three Sect. 3.2 shares. Still missing: Table 2 (29.2% and 0.41% against 22.3% and 0.47%), Table 3 (70.2 / 27.6 / 2.1% against 59.4 / 32.3 / 8.4%), the resonance statement (281 clean ejections break it by our test; paper 0), Table 1 (0.57-0.60x) and Gamma (0.91x); the Eq. 6 test, the Sun's final velocity, Table 1 and Gamma are not in the repository. The snapshot as it stands (15,000 yr runs, 10% criterion, its resonance test) gives 805 clean ejections in 1,024,985 runs against its own notebook's 850 (1.1 sigma) and 0.45x the paper's clean rate, so the snapshot is not what produced the paper; the run length and the criterion account for the difference.

Corrections to the list above, from the re-read:
- The resonance test reads output indices 3501-3999 whatever the number of outputs (`p9Functions.py` line 91). That is the last eighth only for 4,000 outputs; the launcher passes 10,000 (`scriptRunner` line 14), which puts the window at 35-40% of the run, 1,500-2,250 yr after the star appears.
- The launcher's 15,000 yr is the whole run; the star appears a quarter of the way through (line 349), at 3,750 yr. With the paper's 60,000 yr the same rule gives the paper's 15,000 yr.
- The cone's largest straight-line impact parameter is 5,000 sin(atan 0.2) = 980.6 AU, not 1,000 AU.
- Planet 9: when e < 0 only a is redrawn, the mass is kept (lines 58-63); the node is never set, so it is 0 (line 79).
- The 10% criterion is applied to rebound's default (Jacobi) eccentricities against the unperturbed run's final values (line 430), and a run is filed as "perturbed" or "off resonance" before Planet 9's ejection is considered (`p9MassRun.py` lines 110-151), so the notebook's 25,669 and 40,428 count all runs, not ejections.
- Not in the repository: the Eq. 6 cross-section test, the Sun's final position and velocity (the paper's step 5 says they are stored), Table 1 and Gamma. Closest approaches are sampled once per output, not continuously. The speed is assigned at 5,000 AU.

## p9-2026-orbit-disruption — Zeebe 2026

**Missing:** how delta is read "across the CE", the Heisler+ 1987 Table I dispersions, the type-to-mass rule, and the encounter angles of Table 1.

**Checked**
- https://arxiv.org/abs/2612.02363 — "In revision. Initial journal submission in different form 03 Feb 2026"; no ancillary files; no data statement; "Software: orbitN, github.com/rezeebe/orbitN".
- https://github.com/rezeebe/orbitN — confirmed: GPL-3.0, `orbitN-1.0.1.tar.gz` (1.25 MB), README. README: "orbitN version 1.0 focuses on hierarchical systems without close encounters"; nothing on passing stars. Zenodo 10.5281/zenodo.8021040 (v1.0.0) and record 15428328 (v1.0.1, 2025-05-15) confirmed.
- Author page https://www.soest.hawaii.edu/oceanography/faculty/zeebe_files/Astro.html — orbital solutions only; nothing on stars or Planet Nine.
- Zeebe & Hernandez 2025 (AJ 170, 71; arXiv:2506.10158; fetched): describes the star generator (Heisler method, G01 Tables 8 and 1) but releases no star lists or generator; H87 Table I is cited, not reprinted.
- Web search for the Heisler, Tremaine & Alcock (1987) Table I values: not found in any open source. https://github.com/zyrxvo/airball (GPL-3.0, confirmed) is the flyby package ZH25 compare against; it is not the H87 table.

**Found:** the integrator only. The stellar-flyby driver, the 480 run inputs and outputs, and the delta post-processing are not public.

**Use:** orbitN could confirm our Wisdom-Holman map, which is not where the miss lies. The Table 2 gap depends on unpublished procedure; only the author's run files would settle it (no availability statement in the paper). Effort to close: not possible from public material.

## p9-2026-pulsar-accelerometer — Wang, Xia, Zhang & Fan 2026

**Missing:** the full McMillan (2017) posterior chain (we used a 512-row third-party subset), the authors' adopted scalar table for the seven replaced pulsars, the MWPotential2014 normalisation, and their random stream. Limits and reaches already pass; Table I means do not match exactly.

**Checked**
- https://arxiv.org/abs/2609.29162 — "Comments welcome"; no ancillary files; no journal version. PDF: no data/code statement.
- https://zenodo.org/records/6219842 — **reachable now** (API returned 200). Confirmed: "MCMC chain of Milky Way gravitational potential models from McMillan (2017)", CC-BY-4.0, `McMillan2017MilkyWayMCMCOutput.csv` 183,998,622 bytes, md5 `8613698df17606134739fe669f204d46`, plus `README` (fetched). README: one model per line with weight column `N_chain`; "The mixing length of the chain is rather long, so it is unwise to sample from a small subset of the chain". The CSV was not downloaded.
- https://github.com/PaulMcMillan-Astro/GalPot (GPL-3.0) and https://github.com/thomasdonlon/Empirical_Model_MSP_Spindown_Accels (no licence file) — confirmed, already in use.
- GitHub and web searches for the authors' analysis code: nothing.

**Found:** the complete chain, with a checksum to validate the manifest we hold.

**Use:** download the chain, verify the md5, and draw rows weighted by `N_chain` across the whole chain instead of 512 rows. This removes one of the four listed causes of the Table I offsets, mainly for the McMillan2017 row; the MW2014 X-sign difference is a normalisation question the chain does not touch. Effort: half a day plus GalPot field regeneration.

**Outcome (2026-12-31):** done, and it did not close the offset. The chain was downloaded (md5 and the manifest's sha256 both confirmed) and 4,096 models drawn systematically in chain steps, weighted by `N_chain`, across all 5,731,769 steps (seed 20261231). The size came from the chain alone: it holds about 430 independent samples, so its own means are uncertain by 0.048 sd, and 4,096 is the smallest doubling whose worst mean shift from the whole chain is below that. GalPot (same commit) regenerated the force grids; it first reproduced the old 512-row grids byte for byte. McMillan2017 Table I mean: published (-.058, .086, .254), 512-row subset (-.0930, .1035, .2749), full chain (-.0964, .1046, .2755) µas/yr; standard deviations (.147, .096, .167), (.1519, .0968, .1674), (.1539, .0975, .1676). The mean moved by at most .0035, away from the paper. MW2014 and Gala2022 do not use the chain and are unchanged. Limits: .198026 / .269647 / .724391 before, .197732 / .269726 / .724391 after, against .198 / .262 / .693; the half-sky reach is .3912 pc against .391 and the ledger entry still matches. The posterior sample is therefore ruled out as a cause; the three remaining ones (adopted timing columns, MWPotential2014 normalisation, the random stream) stand, and how the paper sampled the chain is still not stated. Only the 445 kB table of drawn lines is archived, with its manifest.

## p9-2026-stellar-companions — Benakli 2026

**Missing:** nothing external. Our 40 vs 38 M_Earth at 1000 AU came from grading a 5 M_Earth/500 AU anchor against the paper's K = 1.15e-13 M_sun/AU^3 (Eq. 29); the crate doc says this is already superseded.

**Checked**
- https://arxiv.org/abs/2606.25190 — 25 pages, 30 kB source, no ancillary files, no journal reference. PDF: no code or data statement; the paper is analytic.
- Eq. 29-31 (read): K is "calibrated to the INPOP19a constraints" of Fienga et al. 2020 (A&A 640, A6): 5 M_Earth excluded inside 500 AU and 10 M_Earth inside 650 AU; Table 1 lists 10.5 M_Earth at 650 AU as the "INPOP19a anchor".
- https://ftp.imcce.fr/pub/ephem/planets/inpop19a/ — confirmed: INPOP19a ephemeris files are public. The www.imcce.fr INPOP pages returned 502.
- Zenodo author search: nothing relevant.

**Found:** no code exists or is needed. The envelope is a one-line scaling, and the paper states it is illustrative, "not as a substitute for a full ephemeris likelihood".

**Use:** grade against K d^3 (38.3 M_Earth at 1000 AU), as the crate now does. Effort: none beyond the existing fix.

## p9-2026-variable-galactic-tides — Bougakov et al. 2026

**Missing:** the authors' nominal time series, to separate differences in our AGAMA reconstruction from differences in what the abstract summarises.

**Checked**
- https://arxiv.org/abs/2609.02693 — A&A 712, A162, DOI 10.1051/0004-6361/202660056; no ancillary files. The A&A page returned 403.
- PDF "Data availability": a text file of the nominal evolution, an alternative nominal orbit, and extra figures at https://doi.org/10.5281/zenodo.20933813.
- https://zenodo.org/records/20933813 — **reachable now**. Confirmed: "Supplementary material aa60056-26", CC-BY-4.0, one zip of 1,442,959 bytes (md5 `9be8072ab9f6ef8b4e139dd86b90aee1`), downloaded to `dl-3/zen-tides/`.
- https://ascl.net/2604.002 and https://github.com/AstroLexandre/IsochroneSymplecticIntegrator_QuickExample (MIT, Fortran) — confirmed: Plummer-potential demo of the integrator only; no Milky Way model, no tide parameters.

**Found:** `nominal-axi+bar+arms_+dens+Galactide.dat`: 1000 rows over the past 1 Gyr, 16 columns: id, t (Gyr), x, y, z (kpc), vx, vy, vz (kpc/Gyr), extended Hamiltonian, density (M_sun/kpc^3), G1-G6 (Gyr^-2). The header gives the initial conditions (8.275, 0, 0.0208) kpc and cylindrical (-11.1, 250.2, 7.25) km/s. Also `alternative_Sun_IC/nominal-alternative_Sun_IC.dat` and two PDFs. From the file: G3 spans 2.816e-15 to 9.034e-15 yr^-2 (max/min 3.21), max |G1/G3| = 0.489, |G2/G3| = 0.262, |G4/G3| = 0.035, |G5/G3| = 0.071, |G6/G3| = 0.008.

**Use:** compare our orbit and G1-G6 with theirs row by row. Their G3 range is 3.2, so the abstract's "order 10" is not a nominal-orbit number and our 4.06 should be graded against 3.21; G1 and G2 match the abstract. Effort: half a day.

**Outcome:** done. Every statement above was re-derived from a fresh download (same md5) and holds; the record has no axisymmetric-only or bar-only series. Both series are archived reduced (11 of 16 columns) in `crates/p9-2026-variable-galactic-tides/data/`. Evaluating our field at the authors' tabulated positions put the whole 4.06-versus-3.21 difference in the spiral arms: the paper evaluates Eq. 1 in closed form with a 0.5 kpc taper, and we had solved the arms from a truncated density with the linked example's taper widths. With those two inputs corrected our own integration gives G3 max/min 3.225 against the file's 3.208, all six nominal headlines within 1.6%, radius within 6.7 pc rms and vertical phase within 0.5 Myr after 1 Gyr; the alternative series is reproduced to 0.05%. The abstract's "order of magnitude" is the pooled range of the million-orbit ensemble (Sect. 6, Fig. 12), not a nominal-orbit number. The film ledger entry is now a point comparison against the authors' series and matches. Details in the crate's `RECONSTRUCTION.md`.

## Sites not reached

- data.fz-juelich.de (Jülich Dataverse): 403 on the API, 503 on dataset pages. Metadata taken from DataCite and the DESTINY listing.
- iopscience.iop.org article pages: bot challenge (429). content.cld.iop.org table files work.
- www.aanda.org article page: 403.
- www.nature.com article: login redirect; arXiv copy used.
- www.imcce.fr INPOP pages: 502; ftp.imcce.fr works.
- www.cfeps.net: expired TLS certificate; read with verification off.
- api.github.com: unauthenticated search limit hit twice; all queries eventually completed except `user:matthewjholman` (no such account).
- No erratum, comment or reply was found for any of the ten papers; this was not searched exhaustively.

