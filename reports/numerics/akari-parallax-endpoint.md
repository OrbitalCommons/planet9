# AKARI: compare the actual 300 AU endpoint

The ledger compared 22.9183118 arcmin at 300 AU with the broad 10–25 arcmin
textual range in Chen et al. §3.2. However, §4 explicitly uses **22.9 arcmin**
as the maximum separation for candidate pairs, referring to Figure 3.
The first-principles result `2 / 300 × 180 / π × 60 = 22.9183118` agrees at
the printed 0.1 arcmin precision. This was our endpoint selection error,
not an unexplained parallax-law discrepancy.

[Chen et al. (2025), §4, candidate-pair paragraph](https://arxiv.org/html/2506.12854v1#S4).
Figure 3's axis reaches 900 AU. The film's 300–800 AU display is a subset,
consistent with §5's approximate 800 AU reach for a 53 K planet, not the
full domain of that figure. The export comment now makes this distinction.
The broad 10–25 range remains labelled as the paper's textual range.

The result row now compares the computed endpoint with the explicitly printed
22.9 and uses a 0.05 arcmin absolute tolerance (rounding only). It changes from
**differs to match**; the model, plotted values and candidate-pair dynamics do
not change. This audit does not validate every other claim about orbital
proper motion or the separate IRAS–AKARI pair.
