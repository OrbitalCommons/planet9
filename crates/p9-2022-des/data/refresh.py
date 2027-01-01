#!/usr/bin/env python3
"""Derive compact exposure inputs without storing raw catalogues/CCD tables.
Requires numpy, requests, astropy. Downloads ~363 MB; streams CCD rows.
"""
import gzip
import io
import json
from pathlib import Path
import struct
import numpy as np
import requests
from astropy.io import fits
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

COMMIT = 'e01395db3b8c9c8577f008c9d9eb3ac499d0cbba'
BASE = f'https://media.githubusercontent.com/media/bernardinelli/DESTNOSIM/{COMMIT}/data/'
ROOT = Path(__file__).parent
r = requests.get(BASE + 'y6a1c.exposures.positions.fits', timeout=90)
r.raise_for_status()
with fits.open(io.BytesIO(r.content)) as hdus:
    e = hdus[1].data.copy()
del r
index = {int(x): i for i, x in enumerate(e['expnum'])}
masks = np.zeros(len(e), dtype=np.uint64)
sums = np.zeros((63, 4, 2))
sums2 = np.zeros_like(sums)
counts = np.zeros(63, dtype=int)
dtype = np.dtype([('exp', '>i4'), ('det', 'S3'), ('ccd', '>i2'),
                  ('band', 'S1'), ('mjd', '>f8'), ('ra', '>f8', 5), ('dec', '>f8', 5)])
with requests.get(BASE + 'y6a1c.ccdcorners.fits.gz', stream=True, timeout=90) as response:
    response.raise_for_status()
    with gzip.GzipFile(fileobj=response.raw) as stream:
        headers = stream.read(5760)
        assert b'NAXIS1  =                   98' in headers
        assert b'NAXIS2  =              4596148' in headers
        for start in range(0, 4596148, 16384):
            size = min(16384, 4596148 - start)
            data = stream.read(size * 98)
            assert len(data) == size * 98
            a = np.frombuffer(data, dtype=dtype)
            ii = np.array([index.get(int(v), -1) for v in a['exp']])
            valid = ii >= 0
            a, ii = a[valid], ii[valid]
            cc = a['ccd'].astype(int)
            np.bitwise_or.at(masks, ii, np.left_shift(np.uint64(1), cc.astype(np.uint64)))
            ra, dec = np.deg2rad(a['ra'][:, :4]), np.deg2rad(a['dec'][:, :4])
            r0, d0 = np.deg2rad(e['ra'][ii, None]), np.deg2rad(e['dec'][ii, None])
            den = np.sin(d0)*np.sin(dec) + np.cos(d0)*np.cos(dec)*np.cos(ra-r0)
            x = np.rad2deg(np.cos(dec)*np.sin(ra-r0)/den)
            y = np.rad2deg((np.cos(d0)*np.sin(dec)-np.sin(d0)*np.cos(dec)*np.cos(ra-r0))/den)
            xy = np.stack([x, y], axis=-1)
            np.add.at(sums, cc, xy)
            np.add.at(sums2, cc, xy*xy)
            np.add.at(counts, cc, 1)
used = counts > 0
mean = sums[used]/counts[used, None, None]
sd = np.sqrt(np.maximum(0, sums2[used]/counts[used, None, None]-mean*mean))
selected = e['band'] != 'Y'
e, masks = e[selected], masks[selected]
# The supplied vectors are BARYCENTRIC ICRS observatory positions: compared
# to ERFA Earth's barycentric position they differ by one Earth radius, not
# the ~0.0025 AU barycentric Sun offset. Convert before heliocentric use.
t = Time(e['mjd_mid'], format='mjd', scale='utc')
sun = get_body_barycentric('sun', t, ephemeris='builtin').xyz.to_value('au').T
observer = e['observatory'] - sun
out = bytearray()
for row, mask, mjd, obs in zip(e, masks, t.tdb.mjd, observer):
    out.extend(struct.pack('<I6d3fQB', int(row['expnum']), mjd,
               float(row['ra']), float(row['dec']), *obs,
               float(row['m50']), float(row['k']), float(row['c']),
               int(mask), 'griz'.index(row['band'])))
(ROOT/'exposures.bin').write_bytes(out)
camera = {'ccds': [{'id': int(i), 'vertices_tan_deg': v.tolist()}
                  for i, v in zip(np.where(used)[0], mean)],
          'max_vertex_coordinate_rms_arcsec': float(sd.max()*3600),
          'median_vertex_coordinate_rms_arcsec': float(np.median(sd)*3600),
          'n_exposures': len(e), 'record_bytes': 73}
epoch = Time(2458270., format='jd', scale='tdb')
camera['population_epoch_jd'] = 2458270.
camera['epoch_observer_heliocentric_icrs_au'] = (get_body_barycentric('earth', epoch, ephemeris='builtin')-get_body_barycentric('sun', epoch, ephemeris='builtin')).xyz.to_value('au').tolist()
(ROOT/'camera.json').write_text(json.dumps(camera, indent=2)+'\n')
print(f'{len(e)} exposures, {len(out)} bytes; no raw inputs retained')
