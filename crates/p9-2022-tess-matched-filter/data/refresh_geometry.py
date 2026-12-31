"""Refresh derived geometry only; raw cutouts are discarded in memory.

Requires requests, numpy and astropy. See README.md for provenance and scope.
"""
import io
import json
from pathlib import Path
import zipfile

import numpy as np
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

TARGETS = [
    # Rice & Laughlin Table 1 coordinates; Ganapathi Table 1 nominal shifts.
    ("90377", 56.896, 7.6094, [46, -1]),
    ("2015 BP519", 66.8552, -33.6904, [75, -6]),
    ("2007 TG422", 69.9593, 8.7433, [94, -6]),
]


def derive(target, ra, dec, published):
    mast_query = {"ra": ra, "dec": dec, "x": 20, "y": 20,
                  "units": "px", "sector": 5}
    response = requests.get("https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
                            params=mast_query, timeout=60)
    response.raise_for_status()
    with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
        name = archive.namelist()[0]
        with fits.open(io.BytesIO(archive.read(name))) as hdus:
            wcs = WCS(hdus[2].header)
            table = hdus[1].data
            good = np.isfinite(table["TIME"]) & (table["QUALITY"] == 0)
            jd_tdb = (table["TIME"] - table["TIMECORR"])[good] + hdus[1].header["BJDREFI"]
            times = Time([jd_tdb.min(), jd_tdb.max()], format="jd", scale="tdb").tt.jd.tolist()
            first_ffi = str(table["FFI_FILE"][0])

    horizons_query = {
        "format": "json", "COMMAND": f"'{target}'", "CENTER": "'500@-95'",
        "EPHEM_TYPE": "'OBSERVER'", "TLIST": "'" + " ".join(map(str, times)) + "'",
        "QUANTITIES": "'1,20'", "CSV_FORMAT": "'YES'", "ANG_FORMAT": "'DEG'",
        "EXTRA_PREC": "'YES'", "TIME_TYPE": "'TT'",
    }
    response = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api",
                            params=horizons_query, timeout=60)
    response.raise_for_status()
    text = response.json().get("result", "")
    if "$$SOE" not in text or "$$EOE" not in text:
        raise ValueError(f"No Horizons ephemeris for {target}")
    coords = []
    for line in text.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines():
        fields = line.split(",")
        coords.append([float(fields[3]), float(fields[4])])
    if len(coords) != 2:
        raise ValueError("Expected exactly two ephemeris endpoints")
    pixels = wcs.all_world2pix(coords, 0)
    return {
        "target": target, "mast_query": mast_query, "horizons_query": horizons_query,
        "quality": 0, "epochs_jd_tt": times, "coordinates_deg": coords,
        "wcs_reference_deg": list(wcs.wcs.crval),
        "wcs_matrix_deg_per_pixel": wcs.pixel_scale_matrix.tolist(),
        "published_shift_px": published,
        "astropy_check_shift_px": (pixels[1] - pixels[0]).tolist(),
        "ffi_first": first_ffi, "source_cutout": name,
    }


if __name__ == "__main__":
    results = [derive(*target) for target in TARGETS]
    Path(__file__).with_name("sector5_geometry.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8")
