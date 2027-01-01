# Archived comparison initial conditions

Retrieved 2026-12-29 from the JPL Horizons API. Each `horizons-N.json`
contains the full query URL and raw response; `states-1992.json` extracts
X,Y,Z,VX,VY,VZ from the single CSV row between `$$SOE` and `$$EOE`.
Commands 1–8 select planetary barycentres, DE441, Sun-centred, J2000 ecliptic,
AU and AU/day, JD 2448977.5 TDB (1992-12-21 00:00).

These are new, fully specified comparison initial conditions, not Cowley &
Hughes's unpublished AstroGrav state. Their Planet X Table2 is interpreted in
this frame without a rotation to engineer a collision. The 20-Julian-year
endpoint is an explicit choice and does not reproduce their collision event;
in fact Planet X has not reached its first perihelion by this endpoint.
Period changes are differences in final osculating periods with and without
Planet X, not measured return times. All Table3 differences must be reported
as such, not as a failed replication of a fully matched experiment.


## Corrected epoch (Round 3)

The old date above was a mistake in our baseline, not a missing paper input.
Page 7 explicitly states **1992-08-28**. `august-1992/` contains fresh raw
Horizons responses for JD 2448862.5 and their parsed vectors, retrieved
2026-12-31. The named endpoint 2012-12-21 is 7420 days later. Frames, units
and parsing are the same as above. Original files remain to reproduce the
before/after comparison. See `../RECONSTRUCTION.md` for encounter diagnostics.
