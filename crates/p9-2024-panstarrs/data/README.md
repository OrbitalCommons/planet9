# Original-population selection audit

This audit runs the existing aggregate PS1 selection on the original 100,000
correlated physical inputs. It does not reproduce the nightly asteroid-derived
efficiency cube or the search over 244 million transients. The public combined
ZTF+PS1 threshold map cannot supply standalone PS1 selection probabilities.

## Sources and definitions

Brown, Holman & Batygin, AJ 167:146 (2024), DOI
https://doi.org/10.3847/1538-3881/ad24e9, section 5 prints:

- 69,082 injected objects with nine or more detections.
- 68,550 objects correctly linked.
- A later paragraph says 69,802 detected, with 17,054 unique to PS1.
- The combined three-survey exclusion is rounded to 78%.

The archived v3 flags instead contain 68,745 PS1 detections, 17,054 unique
to PS1, and 78,260 in the three-survey union. Thus the qualifying, linked,
later-paragraph and archive counts are not interchangeable. The archive was
released before the final journal paper; no public run/version mapping settles
these differences. The later 69,802 may transpose digits of 69,082, but this is
not established. The PS1 standalone comparison uses the explicitly linked
68,550/100,000; the cumulative comparison retains the printed 78%.

The previous Ps1Result::paper_values confused qualifying detections with linked
objects; it now returns the linked count, with all other printed counts retained
as named constants. This changes a comparison label, not any model trajectory.

## Compact, separated inputs

Run refresh.py with requests and astropy. It verifies the source SHA-256 and
checks every original orbital/physical record against p9-core's v2 fixture.
All 100,000 records match exactly. No raw CSV is archived.

- prior.bin: 100 KB, earlier ZTF/DES flags in bits 0/1. These are inputs only to
  the conditional additional/combined exclusion, not new ZTF/DES predictions.
- held_out_ps1.bin: 100 KB, PS1 validation labels. Only the example executable
  reads them, after all predictions have been computed.
- source.json: source URL, raw and derived hashes, epoch and geocentric
  observer vector from astropy's builtin ERFA ephemeris.

The shared core computes geometric sky positions and zero-phase V magnitudes
from radius, albedo and heliocentric/geocentric distances at the catalogue
epoch. The same function now serves ZTF with byte-for-byte unchanged numbers.
The stored 2018-05-31 epoch is not a propagation through PS1's 2009–2014
observations. This diagnostic deliberately isolates population changes from
the still-unavailable nightly coverage/selection.

## Results and limitations

The original-input aggregate model predicts PS1 recovery 78.2991%, versus the
paper's linked 68.550% and archive 68.745%. Additional recovery beyond the
published earlier-survey prior is 20.5399%, versus 17.054%. Its conditional
cumulative exclusion is 81.7459%, versus paper 78% / archive 78.260%.
The old emulator/three-model cumulative value was 71.9601%. These are different
prior constructions: no improvement is claimed merely because a total moves.

The model still uses a uniform declination footprint, 17 effective epochs,
a logistic depth calibrated to the printed 50% point, and a scalar linking
efficiency. It is not an independently computed depth or actual orbit linker.
No parameters are adjusted to either total or object-level recovery flags.
The ledger remains DIFFERS.

Run cargo run --release -p p9-2024-panstarrs --example validate_population to
reproduce validation.json. At the declared probability threshold 0.5,
TP/FP/FN/TN are 67,351 / 11,678 / 1,394 / 19,577; Brier score is 0.12152.
The threshold is a diagnostic classifier, not a stochastic injection run.
The large excess of false positives demonstrates why agreement in a combined
total would not establish reproduction.

A like-for-like end-to-end result requires the PS1 nightly detection and
nondetection probability cube (or rebuilding it from asteroid/transient
records), dated orbital propagation and the linking calculation, plus a
documented mapping of the published and archived injection runs. Counting
the published flags cannot replace that work. The archive does enable the
independent physical-input calculation and held-out audit recorded here.
