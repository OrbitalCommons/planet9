#!/usr/bin/env python3
"""Derive 16 small rows; raw catalogue bytes stay in memory. Requires astropy/numpy."""

import json, hashlib, io, tarfile, urllib.request
from pathlib import Path
from astropy.table import Table
from astropy.coordinates import get_body_barycentric_posvel
from astropy.time import Time
import numpy as np

root = Path(__file__).resolve().parent
urls = [
    "https://content.cld.iop.org/journals/0067-0049/258/2/41/revision1/apjsac3914_table3.tar.gz",
    "https://raw.githubusercontent.com/bernardinelli/des_tno_catalog/8f254ca30fa0e8fc1576a5a9fad7300124d3b3ee/y6_des_tnos_color.fits",
]
raw = [urllib.request.urlopen(url, timeout=60).read() for url in urls]
with tarfile.open(fileobj=io.BytesIO(raw[0])) as archive:
    t = Table.read(
        io.BytesIO(archive.extractfile("y6_paper_table.fits").read()), format="fits"
    )
u = Table.read(io.BytesIO(raw[1]), format="fits")
rows = []
for r in t[(t["a"] > 150) & (t["q"] > 30)]:
    name = str(r["MPC"]).strip()
    c = next(x for x in u if str(x["MPC"]).strip() == name)
    assert all(r[k] == c[k] for k in ["a", "e", "i", "aop", "lan"])
    rows.append(
        dict(
            name=name,
            a=float(r["a"]),
            e=float(r["e"]),
            i_deg=float(r["i"]),
            node_deg=float(r["lan"]),
            argp_deg=float(r["aop"]),
            varpi_deg=float((r["aop"] + r["lan"]) % 360),
            h_mag=float(r["H_r"]),
            g_minus_r=float(c["g-r"]),
            r_minus_i=float(c["r-i"]),
            r_minus_z=float(c["r-z"]),
        )
    )
rows.sort(key=lambda r: r["name"])
(root / "extreme_tnos.json").write_text(json.dumps(rows, indent=2) + "\n")
sources = [
    dict(url=url, sha256=hashlib.sha256(data).hexdigest())
    for url, data in zip(urls, raw)
]
pos, vel = get_body_barycentric_posvel("sun", Time(2016.0, format="jyear", scale="tdb"))
eps = np.deg2rad(23.439291111)
rot = np.array(
    [[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]]
)
(root / "source.json").write_text(
    json.dumps(
        dict(
            sources=sources,
            journal_rows=len(t),
            selected_rows=len(rows),
            epoch_jd=2457389.0,
            sun_barycentric_ecliptic_au=(rot @ pos.xyz.to_value("AU")).tolist(),
            sun_barycentric_ecliptic_au_day=(rot @ vel.xyz.to_value("AU/day")).tolist(),
            sun_model="astropy builtin ERFA epv00",
            photometry="journal H_r; 2023 public g-r, r-i, r-z (not confirmed original isotropy inputs)",
        ),
        indent=2,
    )
    + "\n"
)
