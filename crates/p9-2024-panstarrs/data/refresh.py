#!/usr/bin/env python3
"""Separate earlier-survey inputs from held-out PS1 outcomes; no raw catalogue."""
import csv
import hashlib
import json
import struct
from pathlib import Path
import requests
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

URL = 'https://data.caltech.edu/records/8fjad-x7y61/files/reference_population.csv?download=1'
r = requests.get(URL, timeout=90)
r.raise_for_status()
assert hashlib.sha256(r.content).hexdigest() == '050b68182ecbf7fd76f280d8cc43c0683d207499aba1488a68092b834420a422'
root = Path(__file__).parent
physical = (root / '../../p9-core/data/bb21/inputs.bin').read_bytes()
prior, held_out = bytearray(), bytearray()
for i, row in enumerate(csv.DictReader(x for x in r.text.splitlines() if not x.startswith('#'))):
    row = {k.strip(): v.strip() for k, v in row.items()}
    values = [float(row[k]) for k in ['mass','a','e','inc','varpi','Omega','M','rad','albedo']]
    assert struct.pack('<9fB', *values, int(row['ZTF'])) == physical[37*i:37*(i+1)]
    assert all(row[k] in ('0','1') for k in ['ZTF','DES','PS1'])
    prior.append(int(row['ZTF']) | (int(row['DES']) << 1))
    held_out.append(int(row['PS1']))
assert len(prior) == len(held_out) == 100000
t = Time(2458270.0, format='jd', scale='tdb')
observer = (get_body_barycentric('earth',t)-get_body_barycentric('sun',t)).xyz.to_value('AU').tolist()
(root/'prior.bin').write_bytes(prior)
(root/'held_out_ps1.bin').write_bytes(held_out)
(root/'source.json').write_text(json.dumps({
    'url':URL,'raw_sha256':hashlib.sha256(r.content).hexdigest(),
    'prior_sha256':hashlib.sha256(prior).hexdigest(),
    'held_out_sha256':hashlib.sha256(held_out).hexdigest(),
    'rows':len(prior),'epoch_jd_tdb':2458270.0,
    'observer_icrs_au':observer,
    'observer_source':'astropy builtin ERFA geocentre, Earth minus Sun',
    'prior_bits':{'ZTF':0,'DES':1},
    'physical_inputs':'all 100000 records identical to p9-core v2 input fixture',
},indent=2)+'\n')
