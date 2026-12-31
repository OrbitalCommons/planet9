#!/usr/bin/env python3
"""Separate model inputs from held-out recovery labels; archive source hashes."""
import csv
import io
import hashlib
import json
import pathlib
import struct
import requests

URL = 'https://data.caltech.edu/records/0yypt-j3n93/files/reference_population.csv?download=1'
response = requests.get(URL, timeout=90)
response.raise_for_status()
assert hashlib.sha256(response.content).hexdigest() == 'b5a2240f4aeeb5822c3501d7bea24eda46e5f1ea047f58be46f1b850731ad339', 'source version changed'
text = response.text
rows = csv.DictReader(line for line in text.splitlines() if not line.startswith('#'))
out = io.BytesIO()
validation = bytearray()
count = 0
for row in rows:
    row = {k.strip(): v.strip() for k, v in row.items()}
    # Model allowlist excludes DES outcomes and computed sky/flux.
    # Recovery labels are written separately, for validation code only.
    values = [float(row[k]) for k in ['mass', 'a', 'e', 'inc', 'varpi', 'Omega', 'M', 'rad', 'albedo']]
    out.write(struct.pack('<9fB', *values, int(row['ZTF'])))
    assert row['ZTF'] in ('0','1') and row['DES'] in ('0','1')
    validation.append(int(row['ZTF']) | (int(row['DES']) << 1))
    count += 1
assert count == 100000
root=pathlib.Path(__file__).parent
root.joinpath('inputs.bin').write_bytes(out.getvalue())
root.joinpath('validation_flags.bin').write_bytes(validation)
manifest={'source_url':URL,'source_sha256':hashlib.sha256(response.content).hexdigest(),
          'rows':count,'validation_bits':{'ZTF':0,'DES':1},
          'inputs_sha256':hashlib.sha256(out.getvalue()).hexdigest(),
          'validation_sha256':hashlib.sha256(validation).hexdigest()}
root.joinpath('source.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(f'{count} model rows, {out.tell()} bytes; {len(validation)} held-out validation bytes')
