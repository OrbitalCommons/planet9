"""Repeat the small IRSA inventory probe; no image or large catalogue fetch."""

import csv
import hashlib
import io
import json
import urllib.request
from pathlib import Path

path = Path(__file__).with_name("inventory_probe.json")
old = json.loads(path.read_text())
with urllib.request.urlopen(old["query"], timeout=60) as response:
    raw = response.read(1_000_001)
if len(raw) > 1_000_000:
    raise RuntimeError("probe exceeded its one-megabyte budget")
rows = sorted(
    csv.DictReader(io.StringIO(raw.decode())), key=lambda r: float(r["mjd_obs"])
)
groups = []
for row in rows:
    t = float(row["mjd_obs"])
    if not groups or t - groups[-1]["last_mjd"] > 10:
        groups.append(dict(first_mjd=t, last_mjd=t, exposures=0))
    groups[-1]["last_mjd"] = t
    groups[-1]["exposures"] += 1
print(
    json.dumps(
        dict(
            response_sha256=hashlib.sha256(raw).hexdigest(),
            response_bytes=len(raw),
            rows=len(rows),
            groups=groups,
        ),
        indent=2,
    )
)
