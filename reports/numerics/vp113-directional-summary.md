# VP113: directional bounds, not a uniform exclusion radius

Iorio (2014), §2 first describes the Earth/Mars/Saturn surfaces in
[Iorio (2012), Figure 1](https://arxiv.org/abs/1101.2634), then quotes an updated
Mars/Saturn bound "of the order of" 350–400 AU using Pitjeva & Pitjev (2013).
The 2012 figure uses older INPOP data and is not a plot of those updated bounds.
Our former documentation incorrectly said the updated interval was read from
that figure.

[Pitjeva & Pitjev (2013), Table 4](https://arxiv.org/abs/1306.3043) gives Mars
−0.00020 ± 0.00037 and Saturn −0.0032 ± 0.0047 mas/yr. Multiplication by 100
recovers the crate's 0.037/0.47 mas/cy uncertainties. The paragraph immediately
after the table explicitly permits using the uncertainties as upper limits.
Thus the crate's convention has a source; it is not a unit-conversion error.
The nonzero central estimates still motivate a sensitivity check.

The executable example scans the common direction of the perturber before
combining the two planets. A single planet's strongest bound cannot be applied
to every longitude. The 244 AU minimum and roughly 372 AU median refer to
different summaries of this same map. Choosing the median to make the ledger
match would not reproduce a universal 350 AU floor. The paper does not specify
an extremum/quantile definition for its approximate interval or supply an
updated map/code. The trace establishes the directional ambiguity, but not
which unpublished summary produced the author's endpoints.

An additional check includes Earth because the preceding 2012 figure uses
three planets. Retaining its older 0.016 mas/cy Earth bound alongside updated
Mars/Saturn gives minimum 283.669 AU, median 380.266 AU, and 81.1% above
350 AU. Using PP2013's Earth uncertainty of 0.19 mas/cy leaves the two-planet
scan unchanged. Neither produces a uniform 350 AU floor. Earth is represented
by the J2000 Earth-Moon barycentre elements in
[JPL Table 1](https://ssd.jpl.nasa.gov/planets/approx_pos.html), consistently with
the crate's Keplerian-element approximation. This is a sensitivity check, not a
new ephemeris fit or an adopted change to the ledger model.

| convention / latitude | minimum AU | median AU | maximum AU | fraction ≥350 AU |
|---|---:|---:|---:|---:|
| uncertainty alone, 0° | 243.595 | 371.919 | 424.851 | 0.717 |
| uncertainty alone, 5° | 243.823 | 370.974 | 423.960 | 0.711 |
| uncertainty alone, 10° | 244.984 | 368.804 | 420.180 | 0.692 |
| absolute central value + uncertainty, 0° | 207.975 | 318.878 | 357.322 | 0.122 |
| signed central value ± uncertainty, 0° | 207.975 | 500.060 | 621.687 | 0.817 |

All scans use 0.7 Earth masses and one-degree longitude samples. The last
convention uses the appropriate positive/negative endpoint for each predicted
rate, not an absolute envelope. It is a sensitivity calculation, not an
alternative adopted to force agreement.

The ledger's minimum-versus-350 comparison remains a miss. **UNTRACED is
retained** for how the author's approximate interval was produced: the
source chain and uncertainty inputs are now verified, and several candidate
conventions are ruled out as explanations of a uniform floor, but no new
map or aggregation prescription is printed. Do not interpret this as proof
that the paper claimed an exact minimum at every longitude.

## Round 11: version-history check and stopping point

On 2026-12-31 the arXiv record still lists only
[v1 (31 March 2014)](https://arxiv.org/abs/1404.0258v1) and
[v2 (17 July 2014)](https://arxiv.org/abs/1404.0258v2).
Reading §2 in both versions rules out a revision-dependent choice of bound:
both use the same 0.7-Earth-mass 350–400 AU estimate, cite Pitjeva & Pitjev
for Mars/Saturn, invoke the older three-planet directional figure, and give
the same rescaled 496–570 and 970–1111 AU intervals. Neither version supplies
the updated directional map, numerical extremum, quantile, or aggregation
rule. The journal-accepted version changes presentation, not these numbers.

Source PDF SHA256s (PDFs are not redistributed):

- `1404.0258v1.pdf`: `265fc0c4b4725dfde0f912dd7b3d7bfda1743660e648a45a5910820d495e2630`
- `1404.0258v2.pdf`: `7dd056291148a84db7eb91e41267ce8f1065513d77d36ba32706fcf423ef6006`

This adds a negative version-history result to the already completed
uncertainty, latitude and Earth-inclusion checks; it is not a new numerical
reproduction. The computed minimum remains 243.5954 AU and the ledger
comparison remains DIFFERS/UNTRACED. The missing item is the author's
updated map or the definition of its directional summary. More integration
time cannot supply that definition. No additional long computation is
justified, and replacing our minimum by a median merely because it lies
inside the quoted interval would manufacture agreement.
