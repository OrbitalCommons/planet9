#!/usr/bin/env python3
"""Keep only independent orbital/physical inputs and the earlier ZTF prior."""
import csv
import io
import pathlib
import struct
import requests

URL = 'https://data.caltech.edu/records/0yypt-j3n93/files/reference_population.csv?download=1'
response = requests.get(URL, timeout=90)
response.raise_for_status()
text = response.text
rows = csv.DictReader(line for line in text.splitlines() if not line.startswith('#'))
out = io.BytesIO()
count = 0
for row in rows:
    row = {k.strip(): v.strip() for k, v in row.items()}
    # Explicit allowlist: never keep the DES recovery column or computed sky/flux.
    values = [float(row[k]) for k in ['mass', 'a', 'e', 'inc', 'varpi', 'Omega', 'M', 'rad', 'albedo']]
    out.write(struct.pack('<9fB', *values, int(row['ZTF'])))
    count += 1
assert count == 100000
pathlib.Path(__file__).with_name('inputs.bin').write_bytes(out.getvalue())
print(f'{count} rows, {out.tell()} bytes; no DES results retained')
