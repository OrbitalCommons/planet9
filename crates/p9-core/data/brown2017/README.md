# Brown (2017) sample membership correction

The canonical `data::etno::BROWN_2017_SAMPLE` is the six original objects named
in [Section IV](https://arxiv.org/html/1706.04175v1) (Sedna, 2004 VN112,
2007 TG422, 2010 GB174, 2012 VP113, 2013 RF98) plus 2013 FT28, 2014 SR349,
2014 FE72 and 2013 SY99. Figures 1–2 also identify this membership. Brown has
**no orbital-element Table 1**. The former attribution to one, and the claimed
exception admitting CR105 below 230 AU, were wrong. CR105 and RX245 remain
individually named reference records for broader samples, not a second
purported Brown sample.

## New rows and limitations

- FE72: [Sheppard & Trujillo (2016), Table 2](https://arxiv.org/html/1608.08772v1):
  q=36.3 AU, a=2155 AU, i=20.60°, Ω=336.77°, ω=134.4°. Set e=1−q/a:
  the printed e=0.98 is too coarse (it would imply q=43.1 AU). Brown's
  Figure 2 instead labels a=2055 AU; this source/fit-epoch difference is
  retained, not silently tuned away.
- SY99: [Bannister et al. (2017), Table 1](https://arxiv.org/abs/1704.01952):
  q=50.0 AU, a=733 AU, i=4.2°, Ω=29.5°, ω=32.2°; e=1−q/a. These are
  barycentric ICRS elements at MJD 57793. They are reference inputs, not a
  claim to reconstruct Brown's exact unpublished osculating solutions.
- The other eight rows are unchanged. Their legacy rounded reference
  elements likewise must not be called a complete common-epoch solution.
- Ancillary H values 6.19 (FE72) and 6.83 (SY99) are from the parsed SBDB
  snapshots fetched 2026-07-16T18:49:06Z in `rubin_watch/etno_ledger.json`
  (rw-0103 and rw-0098). The raw responses were not retained there. These
  are not claimed as Brown's 2017 photometric inputs. In particular,
  Bannister's measured **H_r=6.81** is not silently substituted for V-band H.

Membership is now correct; historical discovery bias inputs remain missing.
The separate bias-statistic correction will address the gap statistic versus
Rayleigh comparison. This data correction must not claim a calibrated MATCH.

The perihelion-gap crate intentionally retains its original broader census
of twenty unique objects and its own later FE72/SY99 orbit solutions. It now
composes a private, explicitly reduced `COMPARISON_CENSUS_BASE` from named
reference records instead of falsely calling it Brown's sample. No paper was
found to use exactly the old ten, so no public old-ten constant is retained. Shared rows are reused; CR105/RX245 have named
records. No Brown consumer is silently switched back to this legacy mixture.
This avoids replacing the broader census's near-50-AU SY99 solution with a
different-epoch rounded q=50.0 merely because the Brown membership changed.

Consumer tests and before/after export differences are recorded in the
[consumer audit](../../../../reports/brown-2017-sample-audit.md).
