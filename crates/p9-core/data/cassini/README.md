# Cassini INPOP19a normal points

Canonical shared table from [GéoAzur's Saturn data page](https://www.geoazur.fr/astrogeo/observations/base/saturn_div2b.html), accompanying Di Ruscio et al. (2020), A&A 640 A7, DOI 10.1051/0004-6361/202037920. The three linked data files contain 623 rows: 572 navigation, 42 Titan gravity-flyby and 9 Grand Finale points. `source.json` records each original URL, SHA-256 and row count, the provider ReadMe hash, and the derived CSV hash. `refresh.py` verifies these hashes before replacing the deterministic derived table. No raw catalogue is archived.

Columns: group, DSN station, decimal UTC year of reception, and **observed minus computed two-way range residual in metres relative to INPOP19a**. These are not one-way metres, not raw round-trip light times and not the old INPOP15b residuals used in Fienga et al. (2016). When a model predicts a one-way distance displacement, multiply it by two before comparing to this table. No uncertainty column is supplied; do not invent per-point sigmas or present an unweighted diagnostic as a calibrated likelihood.

The page labels navigation as 2006–2016, but the actual navigation file spans 2006.0128886486–2009.8347001615. Titan points span 2006.1569291866–2016.6087623900, and Grand Finale 2017.3504656565–2017.5467308350. Consumers should use the rows, not the broader link label.

The Rust epoch accessor explicitly interprets a decimal year as a fraction of its 365/366-day Gregorian calendar year, then applies starfield's UTC conversion. The provider does not state a more exact fractional-year convention. The original decimal values remain available for consumers with a different justified convention. The data reader preserves source residual units and supplies no implicit weighting or baseline fit.
