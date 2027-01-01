# IRAS candidate: two different distance estimators

Rowan-Robinson obtains 225 ± 15 AU from the candidate’s motion. Section 6.5
and Figure 9 explicitly give its 60-micron flux as 0.57 Jy, contrary to our
former crate documentation. Figure 9 constrains temperature and radius at the
fitted distance; it does not derive that distance using our fixed 40 K model.
[Source](https://arxiv.org/html/2111.03831v2#S6.SS5).

Our 4-Earth-mass, 40 K thermal inversion of the observed flux gives
176.801513 AU, unchanged. The older 0.352 Jy crate reference was back-derived
from its own model at 225 AU and is retained as an arithmetic round-trip
fixture, not an observation or an independent reproduction.

The ledger now treats 177 versus 225 AU as context only: no success/failure
mark or ratio. The scene labels the thermal estimate and orbit fit separately.
No temperature, radius, flux law, or physical result was adjusted to close
the gap. Export tests preserve the observed flux, thermal output and neutral
comparison semantics.
