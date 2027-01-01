"""Fetch bounded public inputs; requires numpy/astropy. Keeps only 46 derived rows.

Refreshing uses the CURRENT MPC solutions, not the unavailable May 2025 snapshot.
"""

import json, gzip, hashlib, urllib.request, re
from html.parser import HTMLParser
from pathlib import Path
from astropy.coordinates import get_body_barycentric_posvel
from astropy.time import Time
import numpy as np

root = Path(__file__).resolve().parent
paper_url = "https://arxiv.org/html/2508.14156v1"
mpc_url = "https://www.minorplanetcenter.net/Extended_Files/distant_extended.json.gz"
paper = urllib.request.urlopen(paper_url, timeout=60).read()
with urllib.request.urlopen(mpc_url, timeout=60) as response:
    raw = response.read(8_000_001)
    last_modified = response.headers.get("Last-Modified")
if len(raw) > 8_000_000:
    raise RuntimeError("MPC archive exceeds eight-megabyte fetch budget")


class TableParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rows = []
        self.row = None
        self.cell = None

    def handle_starttag(self, t, a):
        if t == "tr":
            self.row = []
        if t in ("td", "th"):
            self.cell = ""

    def handle_data(self, s):
        if self.cell is not None:
            self.cell += s

    def handle_endtag(self, t):
        if t in ("td", "th") and self.cell is not None:
            if self.row is not None:
                self.row.append(" ".join(self.cell.split()))
            self.cell = None
        if t == "tr" and self.row:
            self.rows.append(self.row)
            self.row = None


parser = TableParser()
parser.feed(paper.decode())
rows = [r for r in parser.rows if len(r) == 5 and re.match(r"^\d{4} [A-Z]+\d*$", r[0])]
assert len(rows) == 46
objects = json.loads(gzip.decompress(raw))
byname = {r["Principal_desig"]: r for r in objects}

eps = np.deg2rad(23.439291111)
rot = np.array(
    [[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]]
)
frames = []
for date in ["2025-05-14", "2026-06-09"]:
    t = Time(date, scale="tdb")
    p, v = get_body_barycentric_posvel("sun", t)
    frames.append(
        dict(
            date=date,
            jd=t.jd,
            sun_pos_au=(rot @ p.xyz.to_value("AU")).tolist(),
            sun_vel_au_day=(rot @ v.xyz.to_value("AU/day")).tolist(),
        )
    )
out = []
for p in rows:
    r = byname[p[0]]
    out.append(
        dict(
            name=p[0],
            paper_a_au=float(p[1]),
            paper_q_au=float(p[2]),
            paper_i_deg=float(p[3]),
            paper_node_deg=float(p[4]),
            epoch_jd=r["Epoch"],
            a_au=r["a"],
            e=r["e"],
            i_deg=r["i"],
            node_deg=r["Node"],
            argp_deg=r["Peri"],
            mean_anomaly_deg=r["M"],
            condition_code=r["U"],
            reference=r["Ref"],
        )
    )
(root / "table1_mpc.json").write_text(json.dumps(out, indent=2) + "\n")
(root / "source.json").write_text(
    json.dumps(
        dict(
            paper_url="https://arxiv.org/html/2508.14156v1",
            paper_sha256=hashlib.sha256(paper).hexdigest(),
            mpc_url="https://www.minorplanetcenter.net/Extended_Files/distant_extended.json.gz",
            mpc_sha256=hashlib.sha256(raw).hexdigest(),
            mpc_last_modified=last_modified,
            mpc_rows=len(objects),
            selected_rows=len(out),
            frame_model="ERFA epv00, J2000 ecliptic",
            frames=frames,
            note="Published Table 1 identities and bins; newer heliocentric MPC elements, Kepler propagated then Sun barycentric state added. Original May 2025 SBDB fits and full 154-object list unavailable.",
        ),
        indent=2,
    )
    + "\n"
)
print(frames)
