# Holman 2025 method correction

[Holman et al. (2025)](https://arxiv.org/html/2506.02144v1) inject synthetic detections into catalogues and link tracklets. They do not coadd images. The old crate's +1 magnitude stacking gain was invented; its nominal 22.5 magnitude was incorrectly labelled r-band instead of the paper's approximate w-band exposure limit. The old ledger also mistook 692 discovered objects (109 new) for stacked fields. These errors are corrected.

The paper's 75,769/100,000 result counts objects above a 50% linking-confidence threshold. It is not a sum of probabilities. Sections VII–VIII require a classifier trained on the injections and the per-exposure detections. Those inputs/model are not public. The paper explicitly defers combining its result with the overlapping Brown 2024 search, so the independent-probability union and cumulative film gauge are removed. No Brown 2024 flag is used as a Holman label, and no new confusion matrix can be constructed without Holman's outcomes.

## What remains computable

The diagnostic uses all original 100,000 correlated physical inputs already archived in `p9-core/data/bb21`, rather than resampling independent posterior summaries. `source.json` records the original source/checksum, compact input checksum, fixed epoch and independently generated ERFA Earth–Sun observer vector. It computes zero-phase V magnitudes and sky positions with the canonical core functions. This is a fixed-epoch snapshot, not propagation through the survey dates.

For colours, Section III uses g-r uniformly distributed between 0 and 1.5 and r-w=0.1. [Jester et al.'s V transformation, tabulated by SDSS](https://www.sdss3.org/dr8/algorithms/sdssUBVRITransform.php), gives V-w = 0.41(g-r)+0.09. We integrate a logistic brightness response over that colour interval analytically, checking it against an independent numerical midpoint sum. This colour approximation follows the stated prescription, not a measured spectrum of Planet Nine.

The w=22.5 depth is a nominal uniform screen. Its slope of 3 per magnitude and declination-only footprint are explicit diagnostic assumptions, not the paper's trained probability model. There is no invented image-stack depth gain and no claim that these assumptions represent Galactic-plane holes, focal-plane masking, cadence or linking.

## Results and comparison status

The old model's mean exclusion was **86.360369%** and its unsupported cumulative union **87.529047%**; `superseded.json` preserves those values with their source commit and invalid assumptions. They are no longer film results.

The corrected physical-input brightness screen gives **93.12% above half efficiency**, while the **mean efficiency is 92.123912%**. These different summaries are both exported. Neither reproduces the paper's **75.769% above half linking probability**. The ledger is now **UNCOMPARED**, not MATCH or an exclusion prediction. Changing the photometric inputs cannot supply the missing linking experiment.

Regenerate with `cargo run --release -p p9-2025-ps1-holman --example brightness` and a per-worktree CARGO_TARGET_DIR. Tests check the analytic colour integral, southern footprint, full physical input population, and the distinction between threshold counts and probability means. The removed tests had pinned the fictional stacking gain and its consequences; retaining those assertions would preserve the original error. The actual injection/linking recovery and per-object validation remain blocked on the unavailable model and detections.
