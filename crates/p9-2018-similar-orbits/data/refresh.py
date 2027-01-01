"""Fetch/check DES Y4 ancillary FITS and extract only the available triplet member.
Requires Astropy. No missing covariance is synthesized.
"""
from pathlib import Path
from urllib.request import urlopen
import hashlib, io, json
from astropy.io import fits
root = Path(__file__).resolve().parent
url = 'https://arxiv.org/src/1909.01478v2/anc/destno_main.fits'
expected = 'ab4c21ba783426a71a0a8762f323562ba35f87a4fbf3e1f150b9a0427be7dd32'
raw = urlopen(url, timeout=60).read()
assert hashlib.sha256(raw).hexdigest() == expected
with fits.open(io.BytesIO(raw)) as h:
    rows = h[1].data
    names = {str(row['MPC']).strip() for row in rows}
    missing = [name for name in ['2013 UH15', '2016 QU89'] if name not in names]
    assert len(missing) == 2
    row = next(row for row in rows if str(row['MPC']).strip() == '2016 QV89')
    fields = ['x', 'y', 'z', 'vx', 'vy', 'vz']
    cov = [[0.0] * 6 for _ in fields]
    for i, a in enumerate(fields):
        for j in range(i, 6):
            cov[i][j] = cov[j][i] = float(row[f'Sigma_{a}_{fields[j]}'])
    derived = dict(name='2016 QV89', source_url=url, source_sha256=expected,
                   epoch='2016.0', frame='barycentric ICRS',
                   units=['AU'] * 3 + ['AU/year'] * 3,
                   state=[float(row[k]) for k in fields], covariance=cov,
                   published_elements={k: float(row[k]) for k in ['a', 'e', 'i', 'sigma_a', 'sigma_e', 'sigma_i']},
                   missing=missing)
(root / 'qv89-des-y4.json').write_text(json.dumps(derived, indent=2) + '\n')
