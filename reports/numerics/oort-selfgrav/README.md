# Inner Oort Cloud: the orbit behind the 25% share

The requested orbit check does **not** explain the remaining discrepancy.
Published / before / after remains **25% / 29.1958% / 29.1958%** at a=1000 AU,
q=30 AU. The ledger stays DIFFERS and this residual stays UNTRACED. There is
no new production-model, export, scene or tolerance change.

## Which orbit and cloud?

[Batygin & Nesvorny 2024, Section 3](https://arxiv.org/html/2405.15139v1#S3)
places the quoted shares immediately after the Figure 3 discussion: the cloud
has 3 Earth masses and the orbit follows Eq. (4)'s vertical action, fixed by
a planar orbit with perihelion at Neptune. This is **not** Figure 4's
1-Earth-mass propagation. Section 2's adopted cloud lengths are 200 and
1000 AU. Only arXiv v1 is listed in the [version history](https://arxiv.org/abs/2405.15139).

Our existing `j2_fraction_eq4` already uses that cloud/action. At q=30 AU,
Neptune's canonical a=30.07 AU puts the requested point slightly outside
the action's accessible domain, so our documented clamp takes i=0. Evaluating
at q=30.07 exactly instead changes 29.1958% to **29.1241%**, nowhere near 25%.
At i=0 the potential is independent of argument of perihelion: choosing a
different phase cannot explain this particular discrepancy.

## Direct numerical checks

`examples/share_audit.rs` calls the production Hamiltonian directly. It checks
64, 128, 256, 1024 and 4096 true-anomaly points at arguments of perihelion 0,
45 and 90 degrees. It separately integrates in eccentric anomaly using
`dM=(1-e cos E)dE`, instead of the production true-anomaly Jacobian. At 4096
points the independent shares agree to better than 1e-10 in every case.
The complete output is [shares.csv](shares.csv).

| a (AU) | q (AU) | Paper | Our share at omega=0 | Range over tested phases |
|---|---|---|---|---|
| 1000 | 30 | 25% | 29.19578% | identical (planar) |
| 1000 | 50 | 7% | 7.36734% | 7.367–7.472% |
| 1000 | 75 | <2% | 1.21417% | 1.214–1.238% |
| 5000 | 30 | ~10% | 10.71443% | identical (planar) |
| 5000 | 50 | 2% | 2.20317% | 2.203–2.232% |

For the disputed (1000,30) point, increasing the default 128 quadrature points
to 4096 changes the share by only **1.2e-14** in fractional units. At the more
eccentric (5000,30) point, the change is 1.85e-7. Insufficient orbit averaging
does not explain the 0.042 shortfall to 25%.

## Denominator and printed sign

The production diagnostic is the magnitude fraction
`abs(H_J2)/(abs(H_J2)+abs(H_MN))`, with the physically signed interior-ring
potential. The paper's printed Eq. (3) instead places a positive quadrupole
beside the negative cloud potential, a sign inconsistency already documented
in the crate's dynamical audit. Taking that printed sum literally gives
`abs(H_J2)/abs(abs(H_J2)-abs(H_MN))` = **70.1679%** at (1000,30), and 8.6405%
at (1000,50), worsening the comparison. The sign issue therefore does not
supply the missing 25% normalization. This check does not reverse the previously
verified dynamical sign correction.

The remaining discrepancy is not assigned to a different orbit, phase,
quadrature, or 1-versus-3-Earth-mass mix-up. Its cause would require the authors'
actual percentage calculation or an unstated convention; neither is recovered
here. No cloud parameter or denominator has been tuned to 25%.

Reproduce:

```sh
cargo run --release -p p9-2024-oort-selfgrav --example share_audit > shares.csv
```

The audit takes well under a second after compilation and requires no long
integration. The 4096-point independent-average assertion verifies the
calculation, not agreement with the paper.
