# Archived 10 Myr end states

The three `depth20_*_10myr.csv` files are bit-exact end states from fresh
`cluster_stage_models` integrations on revision `d978b8b`, 2026-12-31:
1200 initial disk particles, default settings and `FULL_RUN_DISK_SEED` /
`FULL_RUN_STAR_SEED`. All three models completed in 3311.895 seconds on six
threads. These are new integrations, not reloads of the historical checkpoint.

The original test then failed its old 0.1–0.5% implantation window: Cluster2
had seven bodies (0.5833%), previously three (0.25%). The saved states allow
checking the replacement 95% Garwood assertions without another integration.
See `reports/numerics/hybrid-paper-scale-audit.md` at the repository root.

CSV preserves active states and initial semimajor axes of removed particles,
not retirement reasons or runtime counters. A temporary core diagnostic logged
one unresolved retirement in Galaxy (between 0.25 and 0.50 Myr), zero in
Cluster1, zero in Cluster2. `ARCHIVED_STAGE_UNRESOLVED` records those counts;
zero counters on deserialization must not be read as audit results.

The older `cluster1_checkpoint_5p15myr.csv` remains a historical input to
encounter-window experiments. It is not replaced by these end states. The film
now reads the archived full-stage Cluster2 distribution rather than pooling
four windows from that older checkpoint.
