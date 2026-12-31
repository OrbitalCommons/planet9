"""Archive only compact derived survey metadata, never source catalogues."""
import csv
import io
import json
from pathlib import Path
from urllib.request import urlopen

SOURCE = (
    "https://web.archive.org/web/20230523130658id_/"
    "https://faun.rc.fas.harvard.edu/ameisner/p9w1_3pi/p9w1_3pi-tiles.csv"
)

if __name__ == "__main__":
    with urlopen(SOURCE, timeout=60) as response:
        text = response.read().decode("utf-8")
    rows = []
    for row in csv.DictReader(io.StringIO(text)):
        flags = (int(row["HIGH_BETA"]) + 2 * int(row["HIGH_BG_DENS"])
                 + 4 * int(row["DUST_ILLUM"]))
        rows.append([row["COADD_ID"], round(float(row["RA"]), 6),
                     round(float(row["DEC"]), 6), flags])
    if len(rows) != 18240:
        raise ValueError("Unexpected tile table size")
    Path(__file__).with_name("tiles.json").write_text(
        "[\n" + ",\n".join(json.dumps(row, separators=(",", ":")) for row in rows)
        + "\n]\n", encoding="utf-8")
