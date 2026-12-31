# Stellar-companion envelope normalization

The former envelope used exactly 5 Earth masses at 500 AU, giving 40 at
1000 AU. Benakli’s actual adopted coefficient is
`K = 1.15e-13 solar masses / AU^3` (Eq. 29), giving approximately **38.29**
Earth masses at 1000 AU after the core mass conversion; Eq. 32 prints 38.
The approximate calibration points and the rounded Table 1 rows are not
more precise substitutes for that coefficient.
[Source: Section 3.2](https://arxiv.org/html/2606.25190v1#S3.SS2).

The implementation now evaluates `K*d^3` directly. This corrects our choice
of normalization; it does not independently reproduce an ephemeris fit.
The ledger retains its original comparison tolerance and changes from differs
to match. The former 40/320 Earth-mass envelope at 1000/2000 AU is superseded.
The separate smooth-halo calculation is unchanged.

An independent regression checks the integer-rounded Eq. 32 value with a
half-Earth-mass rounding allowance. The old normalization fails that check.
Crate tests also retain cubic scaling and the mass-regime checks. The film
labels the envelope as illustrative and distinguishes it from a new orbit fit.
