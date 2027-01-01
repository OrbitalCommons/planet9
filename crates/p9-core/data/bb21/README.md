# Original BB21 population inputs

Source: Brown (2022), Planet Nine reference population version 2.0,
https://data.caltech.edu/records/0yypt-j3n93 (DOI 10.22002/D1.11545).
The refresh script downloads the CSV in memory and retains an explicit
allowlist of input columns. No raw catalogue is saved. The DES recovery
column is excluded from model inputs; derived sky positions/magnitudes are
discarded. Recovery labels are archived separately for held-out validation.

inputs.bin contains 100,000 fixed 37-byte little-endian records: nine f32
values (mass in Earth masses, a in AU, e, inclination in degrees, longitude
of perihelion in degrees, ascending node in degrees, mean anomaly in
degrees, radius in Earth radii, geometric albedo), then one u8 flag for the
published earlier ZTF detection. This flag is an observational prior when
computing DES's *additional* exclusion; it is not an independent ZTF result.
Float32 retains substantially more precision than the printed CSV.

Elements are heliocentric osculating J2000 at JD 2458270.0 (2018 May 31 at noon),
as stated in the CSV header. Longitude of perihelion must have the node
subtracted to obtain the argument of perihelion. Radius and albedo are
population inputs rather than fitted recovery parameters. This shared
input population preserves the posterior correlations omitted by the
workspace's synthetic posterior emulator.

Refresh: python3 refresh.py (requires requests). Output is 3.7 MB; no
recovery target enters the orbital propagation or photometric calculation.

validation_flags.bin contains one byte per input row (100 KB): bit 0 is the
published ZTF result and bit 1 the published DES result. Version 2 has no
PS1 flag; no missing flag is interpreted as a nondetection. Only the DES
validation executable includes this file, after generating all predictions;
the model library does not read it. The published ZTF prior in inputs.bin
remains an earlier-survey input to conditional DES exclusion.

source.json records the source URL and SHA-256 checksums for the raw CSV,
model inputs and held-out labels. The refresh script checks the source hash
before writing any derived data. The raw 12.7 MB CSV is never archived.
