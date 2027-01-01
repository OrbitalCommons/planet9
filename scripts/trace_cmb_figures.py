"""Read the original arXiv:1812.08701v1 vector figures (tested: PyMuPDF 2.3).

Usage: python scripts/trace_cmb_figures.py /path/to/extracted/arxiv/source
The manually identified axes/paths below belong ONLY to the hashed PDFs.
Printed coordinate precision is not scientific measurement precision.
"""
import hashlib
import json
import math
import sys
from pathlib import Path

import pymupdf

HASHES = {
    "planet_9_cmb_vs_optical.pdf": "30ee04a51ce12f3f37230bd552ec1d81e3e0c73be42246865846fe12de1010fa",
    "earth_cmb_vs_optical.pdf": "06e865f209430138df0201ec15abcfca82b451a04c1ccd8a4f4bf7eab1372ba2",
    "signal_cmb_vs_optical_magnitudes.pdf": "b833ac1f0a8630537130f1f50e13764b77d121daf08316d0fd5970fe88b12f71",
}


def read_figures(root):
    for name, expected in HASHES.items():
        actual = hashlib.sha256((root / name).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"{name}: different source PDF; re-identify axes and paths")
    out = {"pymupdf_version": pymupdf.VersionBind}
    for name in list(HASHES)[:2]:
        with pymupdf.open(root / name) as doc:
            draw = doc[0].get_drawings()
        rows = []
        for index, y5 in [(3, 179.4117431640625), (80, 396.85174560546875)]:
            items = draw[index]["items"]
            # x=72..518.4 maps logarithmically to r=200..10000 AU.
            # Forward/returning edges of the orange SPT and SO/S4 polygons.
            for a, b in [(items[1][1], items[99][2]), (items[101][1], items[-1][2])]:
                x = a.x + (y5 - a.y) * (b.x - a.x) / (b.y - a.y)
                radius = 200 * 50 ** ((x - 72) / 446.4)
                # One SNR decade spans 39.7 PDF points (downward y).
                slope = -(b.y - a.y) / (b.x - a.x) * (446.4 / math.log10(50)) / 39.7
                rows.append({"path": index, "endpoints_pdf": [list(a), list(b)],
                             "five_sigma_y_pdf": y5, "radius_au": radius,
                             "log_snr_log_r_slope": slope})
        out[name] = {"sha256": HASHES[name], "crossings": rows}
    name = "signal_cmb_vs_optical_magnitudes.pdf"
    with pymupdf.open(root / name) as doc:
        curve = doc[0].get_drawings()[33]
    a, b = curve["items"][0][1], curve["items"][-1][2]
    # Left AB axis: magnitude40 at y504; 5 magnitudes per58.76757 points.
    y1000 = a.y + math.log(5) / math.log(50) * (b.y - a.y)
    mag = 40 + (y1000 - 504) / (58.76757 / 5)
    flux = 3631000 * 10 ** (-0.4 * mag)  # AB zero point3631 Jy -> mJy
    out["figure3"] = {"sha256": HASHES[name], "endpoints_pdf": [list(a), list(b)],
                      "ab_mag_at1000": mag, "flux_mjy_at1000": flux,
                      "flux_mjy_at700": flux / 0.49,
                      "log_flux_log_r_slope": -0.4 * (b.y - a.y) / (58.76757 / 5) / math.log10(50)}
    return out


if __name__ == "__main__":
    print(json.dumps(read_figures(Path(sys.argv[1])), indent=2))
