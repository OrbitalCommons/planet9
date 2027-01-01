# CMB/optical: locate the Figure 4 normalization discrepancy

Source: [Baxter et al. (2018), arXiv:1812.08701v1](https://arxiv.org/abs/1812.08701v1),
§§2–3, Table 1, Figures 3–4. The arXiv source archive contains vector figure
PDFs and TeX, but no plotting program. `scripts/trace_cmb_figures.py` reads their
coordinates; it does not fit a physical model. SHA256 hashes and coordinates
are recorded alongside this report. Values extracted from drawings remain
figure readings, not precision measurements published in text.

## What the drawings say

The Figure 3 red curve has slope −2 in log flux versus log distance. Its AB
magnitude at 1000 AU is 14.674576, or 4.9000 mJy; extrapolating to 700 AU gives
10.0000 mJy. Intersections of that curve with the survey lines recover the
Figure 4 horizons. Thus the disagreement is present in the flux normalization,
not merely a poor reading of the Figure 4 axis.

Figure 4's thermal SNR curves have log slope −1, whereas flux with fixed survey
noise would give −2. This axis/slope issue does not remove the horizon disagreement:
the 5-sigma crossings agree with Figure 3's independent flux-threshold plot.
Without the plotting program we cannot establish the cause of the SNR scaling.

| survey | Figure 4 Neptune crossing (AU) | Planck Neptune (AU) | Figure 4 Earth crossing (AU) | Planck Earth (AU) |
|---|---:|---:|---:|---:|
| SPT-SZ | 1194–1228 | 896.93 | 262–270 | 191.10 |
| SO | 1705 | 1268.45 | 375 | 270.26 |
| CMB-S4 | 3495 | 2614.98 | 768 | 557.15 |

Using `700 sqrt(10 / limit_mJy)` with Table 1’s 3.4/1.7/0.4 mJy thresholds
gives 1200.49/1697.75/3500 AU, within about 1% of the lower SPT edge and the SO/S4 Neptune
crossings. The export now uses graph-precision references 1200/1700/3500
and 270/375/770 AU, replacing the old rough readings, not the model outputs.

## Physical normalization and limits of the trace

For the stated 50 K Neptune-like body, unit emissivity, 150 GHz, and the core's
Neptune radius 3.865 Earth radii, disk-integrated Planck emission is about
5.58 mJy at 700 AU. Figure 3 uses 10 mJy, a factor about 1.79 larger.
Changing RJ versus Planck alone is far too small; no change to π, units, beam,
or detection threshold is justified by the source.

There is a plausible but unconfirmed connection to the cited Cowan et al.
empirical Neptune scaling: their rounded 2 mm flux of 8 mJy at 40 K becomes
10 mJy at 50 K under their linear temperature law. That reproduces the plotted
normalization, but Baxter et al. do not explicitly say they adopted this
normalization. Their text says emissivity one and does not print a thermal
flux prescription or numerical radius. This arithmetic is a diagnostic, not
proof of what their code did. Do not replace the independently computed
Planck flux with the plotted answer.

The model outputs and the ledger's differing verdict remain. Correct the old
rough figure readings with source-vector readings, retain their approximate
precision, and leave the underlying normalization choice explicitly unresolved.

Reproduce the coordinate trace with PyMuPDF installed (tested with 2.3):

```sh
python scripts/trace_cmb_figures.py /path/to/extracted/1812.08701v1-source
cargo run --release -p p9-2018-cmb-optical --example flux_normalization
```

The extraction rejects different source-PDF hashes. The JSON beside this
report records the original hashes, endpoint coordinates, crossing heights,
and derived values; the source PDFs themselves are not redistributed here.

## Round 11: source history and the now-traced Cowan normalization

The [arXiv record](https://arxiv.org/abs/1812.08701), checked 2026-12-31,
still lists only v1. Its source bundle has TeX, bibliography/style files,
PDF figures and flow-chart PNGs, but no numerical plotting program.
`main.tex` SHA256 is
`3e96a59a24b6e7ae504170d0136b33fd9668e6f59eb1ee5f94afe44b230ee663`.
Reading the source confirms the printed 35/50 K temperatures, the unit
emissivity assumption, and Table 1's 150 GHz survey limits; there is no
hidden TeX macro supplying a different thermal normalization or radius.

The Cowan follow-up now reconstructs that paper's empirical normalization
from measured Neptune flux rather than its rounded Planet Nine headline:

```text
25 Jy × (30/700)² × (50/60) × (1 mm / 2 mm)²
    = 0.00956632653 Jy = 9.56632653 mJy.
```

The inputs and their limitations are documented in
[the Cowan crate](../../crates/p9-2016-cowan-thermal/src/lib.rs): a measured
1 mm Neptune flux, rounded 30 AU reference distance, 60 K effective
temperature, and linear-temperature/Rayleigh–Jeans extrapolation. This is
within 4.3% of the Figure 3 reading, explaining why the previously noted
rounded 8-to-10 mJy hypothesis is plausible. It is **not evidence that
Baxter used that prescription**. In particular, that empirical spectral normalization is not implied by
the effective temperatures and unit emissivity used in the paper’s
thermal-balance model. Importing that normalization solely because it matches the
figure would calibrate the answer.

Published / before / after for the graded CMB-S4 reach therefore remains
approximately 3500 / 2614.985 / 2614.985 AU. The report's old 3300 AU row was
a stale rough graph reading and is corrected to the already-exported
source-vector reference, not a new change to the model. The underlying
normalization and Figure 4 SNR slope remain UNTRACED. No larger simulation
can recover the missing plotting prescription; the next useful input is
the authors' figure-generating code or a stated flux normalization.
