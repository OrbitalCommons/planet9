"""Refresh the compact derived INPOP table; fail if the provider changes it."""
import csv
import hashlib
import io
import json
from pathlib import Path
from urllib.request import urlopen

root = Path(__file__).resolve().parent
metadata = json.loads((root / "source.json").read_text())
rows = []
for item in metadata["sources"]:
    raw = urlopen(item["url"], timeout=60).read()
    assert hashlib.sha256(raw).hexdigest() == item["sha256"], item["url"]
    source_rows = [line.split() for line in raw.decode().splitlines() if line.strip()]
    assert len(source_rows) == item["rows"]
    for station, year, residual in source_rows:
        rows.append((item["group"], int(station), year, residual))
rows.sort(key=lambda row: float(row[2]))
text = io.StringIO()
writer = csv.writer(text, lineterminator="\n")
writer.writerow(["group", "station", "decimal_year_utc", "residual_two_way_m"])
writer.writerows(rows)
encoded = text.getvalue().encode()
assert hashlib.sha256(encoded).hexdigest() == metadata["derived_sha256"]
(root / "normal_points.csv").write_bytes(encoded)
print(f"Verified {len(rows)} original normal points")
