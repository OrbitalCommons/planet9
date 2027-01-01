# Super-Earths: resolution and distinct-body stirring

Source: [Kenyon & Bromley (2015), arXiv:1501.05659v2](https://arxiv.org/html/1501.05659v2), §3.1, §3.3, §4.1.1–4.1.2 and Appendix A.2. The paper uses mass-bin ratio δ = 2^(1/4), while the previous film ran δ = 2. Both are single-annulus coagulation models; our implementation is not Orchestra and does not reproduce its successful super-Earth formation.

## Verified implementation error

The same-bin velocity coefficients used N partner bodies per target, including the target itself. They now use max(N−1, 0) for viscous stirring, dynamical friction and collisional damping. Cross-bin coefficients are unchanged; the collision-event counts already excluded self-pairs. This is a combinatorial correction, with no fitted multiplier.

A single 1000 km body initialized at e = 0.0001, i = 0.00005 previously evolved to e = 0.0061778028 and i = 0.0026048813 in 1 Gyr even with no other bodies. It now preserves both. A separate two-body test checks that real same-bin interactions remain active.

## Controlled first 60 Myr

`cargo run --release -p p9-2015-super-earths --example resolution_audit -- OUT after` runs three mass spacings, three seeds at the paper spacing, and a halved step tolerance. All use 125 AU, 15.79 Earth masses, initial radius 1 cm, b = 9/8, q = 3.5, and six threads. The `before` mode at commit 2976583 plus the same driver recorded the original coefficients. The CSV beside this report retains timings and every summary result. Threshold times are the first saved snapshot reaching the radius, as in `Sim::time_to_reach`, not interpolated crossings.

The self-interaction fix barely changes the first 1/10/100 km milestones, because the populations are initially enormous. It can change the later stochastic cascade; removing a real bug does not explain the early growth-time discrepancy.

The film now grades the paper-spacing run against the paper's approximately 3 Myr to 1 km, replacing the coarse-bin 24.593237 Myr with 19.849642 Myr (6.62 times later). **DIFFERS remains**, with the same tolerance. The history is archived using the standard anim-data generator and checksum, so rendering does not rerun the simulation. The old coarse-bin result remains a resolution control in the audit CSV.

The first-runaway timing is much more seed-stable than the subsequent size: seeds 1–3 give 19.45–19.85 Myr to 1 km, but 438–1514 km at 60 Myr. These three seeds do not establish a population distribution or convergence. The paper itself reports ensembles; we do not compare our single-seed final size with its ensemble median as a match.

Halving the step tolerance changes the 1 km time from 19.8496 to 20.0605 Myr (1.1%) but the final size from 438 to 1179 km. This is strong evidence against treating one late-time size as a converged prediction; no tolerance was selected to match the paper. The six post-fix runs took 2.7–50.1 seconds each.

## Remaining model differences

Matching the mass bins does not match the dynamics. The small-body relative eccentricity at a 30 km largest body stays far below the paper's roughly 10. Our Ohtsuki stirring rates, isotropic replacements for the unreprinted Hornung damping integrals, implicit population stepping and omitted inter-annulus long-range oligarch stirring differ from Orchestra. No one of these has been demonstrated to explain the remaining timing gap. The paper-scale 1–3 Gyr super-Earth suite has not been run or reproduced here; the longer regression runs below retain coarse δ = 2 and are not promoted to paper-resolution results.
