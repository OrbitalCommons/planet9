# WISE coadd: small inventory, missing pixel-level selection

**Published / before / after: W1=16.66 at 90% completeness / not independently
computed / not independently computed.** Retain NEEDS-DATA/context-only.
The existing 16.649 depth is based on a frame count inverted from the target;
it is not an independent recovery test.

A small IRSA inventory probe succeeded: 84 W1 frames covering a 0.01-degree
box at the centre of the paper's example tile 0211p000, before 2016, in a
4,338-byte CSV response. `inventory_probe.json` records the full query and
checksum plus seven visit groups, separated here by gaps over ten days.
These are **unfiltered inventory visits**, not the paper's coadd epochs or
per-pixel good-frame coverage; two visits span several days. The query does
not apply quality, Moon avoidance or outlier rejection. A point probe cannot
establish the full region's area fractions.

The [IRSA inventory API](https://irsa.ipac.caltech.edu/ibe/ibe_search_api.html)
therefore makes small metadata checks feasible. Disk size is not the blocker
for this probe. But it supplies inventory footprints, not the retained pixels
needed for the paper's measured coverage distribution.

[Meisner et al. §§IV–V and VIII](https://arxiv.org/html/1611.00015) processes
about 315,000 W1 framesets into 6,219 epochal coadds over 805 tiles, including
pixel outlier rejection and difference-image injections. Tables 3–4 contain
measured coverage distributions; using those published outputs as our inputs
would reproduce only a downstream calculation, not independently determine
completeness. The search links transients across inertial coadds; the crate's
old description of moving-track shift-and-stacking was incorrect.

[IRSA documents 1016²-pixel intensity, uncertainty and mask images](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec3_1a.html),
with [32-bit intensity](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec3_1b.html)
and [32-bit masks](https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4a.html).
Even intensity alone for 315,000 frames is 1.30 TB uncompressed
(315000 × 1016² × 4 bytes), before uncertainty/masks, coadds, templates or
injection trials. Streaming can reduce storage, but does not turn this into
a small metadata-only reproduction. No images were downloaded.

The authorized metadata-size check is complete; the pixel-level reconstruction
is skipped. To proceed, obtain the author's retained per-pixel coverage and
noise products or authorize a separate streamed image/injection campaign.
Those inputs still need to be labelled if they are outputs of the paper's
own processing. No new ledger MATCH or replacement depth is justified here.

Repeating the probe returned the same 84 rows and all seven group counts; raw
CSV row ordering changed its byte checksum. The stored checksum identifies the
first response, while the derived inventory is invariant to row order.
