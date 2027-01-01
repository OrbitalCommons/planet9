# IRAS–AKARI pair-search input audit

**Published / before / after: 13 / not computed / not computed.** The single
image-inspection survivor remains ungraded. The ledger stays context-only and
NEEDS-DATA; no substitute-catalogue count is presented as a reproduction.

## Which catalogue is needed?

[Phan et al. §§2.1–2.2, Table 1 and data statement](https://arxiv.org/html/2504.17288v1)
uses four IRAS lists (PSC, FSC and their rejects) and a custom AKARI Monthly
Unconfirmed Source List (MUSL). MUSL has 996,342 rows and is available on
request to the corresponding author. It is not the public Bright Source
Catalogue (BSC): its selection admits repeated within-day detections without
requiring confirmation months later. BSC cannot supply the missing moving
sources simply by filtering its existing rows.

Section 3.3 supplies the angular, colour, flux-quality and Galactic exclusions.
It also requires catalogue-specific detection limits, association rejection
and an upper flux boundary derived in §3.2. Its statement about identified
sources with `nid=0` conflicts with §2.1, which identifies that value as
unidentified; this needs an explicit implementation choice, not silent reversal.

The [published data statement](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/search-for-planet-nine-with-iras-and-akari-data/4AC94D8DED041495F85F518C286D5284)
also says MUSL is supplied by author request. The [public AKARI archive](https://www.ir.isas.jaxa.jp/AKARI/Archive/)
provides BSC products; it does not establish public availability of this custom
list. No large catalogue was downloaded and no author was contacted.

## Existing implementation is not an end-to-end replay

`candidate_search.rs::search_candidates_paper` implements geometric and colour
cuts on supplied `FirSource` rows. That type carries neither IRAS catalogue
identity nor `nid`; the function cannot apply catalogue-specific lower flux
limits or association rejection. Missing secondary fluxes skip colour checks.
`PaperCuts::default` chooses its own 10-Earth-mass, 50 K upper boundary rather
than loading a recovered author threshold. These are implementation
limitations independent of the missing MUSL data. The documentation now calls
this a partial selection kernel rather than a verbatim end-to-end pipeline;
no numerical behavior changed.

A reproducible pair count needs the exact MUSL release with positions, bands,
quality and scan/confirmation provenance; all four IRAS lists with catalogue
identity and association flags; resolved association/upper-flux conventions;
and a staged count audit. Archive only the small surviving-source/pair tables
plus input checksums and a fetch recipe. Image judgement is a separate step.

Validation: documentation-only change; inspected the source fields and every
selection predicate. No scientific integration, export or film output changed.
