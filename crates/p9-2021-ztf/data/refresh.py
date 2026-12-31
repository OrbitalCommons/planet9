#!/usr/bin/env python3
"""Fetch the ZTF-only map; requires requests, numpy and astropy."""
import hashlib
import io
import json
from pathlib import Path
import requests
import numpy as np
from astropy.io import fits
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

URL = 'https://data.caltech.edu/records/w8rjd-z2291/files/mag_limit.fits?download=1'
r = requests.get(URL, timeout=60)
r.raise_for_status()
assert hashlib.md5(r.content).hexdigest() == 'ead481b57f25ff39c8c9672bc9217c33', 'source changed'
values = fits.getdata(io.BytesIO(r.content))
assert values.shape == (12288,) and np.count_nonzero(values > 0) == 2281
blob = values.astype('<f4').tobytes()
t = Time(2458270.0, format='jd', scale='tdb')
observer = (get_body_barycentric('earth', t) - get_body_barycentric('sun', t)).xyz.to_value('AU').tolist()
root = Path(__file__).parent
(root / 'depth.bin').write_bytes(blob)
(root / 'source.json').write_text(json.dumps({
    'source_url': URL, 'source_sha256': hashlib.sha256(r.content).hexdigest(),
    'derived_sha256': hashlib.sha256(blob).hexdigest(),
    'nside': 32, 'ordering': 'RING', 'frame': 'equatorial J2000',
    'epoch_jd_tdb': 2458270.0, 'observer_heliocentric_icrs_au': observer,
    'observer_source': 'astropy builtin ERFA Earth minus Sun, geocentre',
}, indent=2) + '\n')
