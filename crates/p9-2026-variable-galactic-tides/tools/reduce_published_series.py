#!/usr/bin/env python3
"""Reduce one of the authors' nominal time series to the columns this crate uses.

Source: Bougakov, Khalil, Fouchard, Saillenfest, Famaey, Di Matteo & Haywood
(2026), "Supplementary material aa60056-26", Zenodo,
https://doi.org/10.5281/zenodo.20933813, licence CC-BY-4.0.

    curl -L -o sm.zip \
      https://zenodo.org/api/records/20933813/files/aa60056-26_SupplementaryMaterial.zip/content
    md5sum sm.zip      # 9be8072ab9f6ef8b4e139dd86b90aee1 (the checksum Zenodo lists)
    unzip sm.zip 'aa60056-26_SupplementaryMaterial/*.dat' \
      'aa60056-26_SupplementaryMaterial/alternative_Sun_IC/*.dat'
    python3 -I reduce_published_series.py <file.dat> <out.csv>

The original has 16 columns: nID, t, x, y, z, vx, vy, vz, H, dens, G1..G6.
Kept: t, x, y, z, dens, G1..G6, rounded to 10 significant digits. Dropped: the
row id, the velocities and the extended Hamiltonian. Nothing is rescaled; the
units stay the authors' (Gyr, kpc, Msun/kpc^3, Gyr^-2).
"""
import hashlib
import sys

KEEP = [1, 2, 3, 4, 9, 10, 11, 12, 13, 14, 15]
NAMES = "t_gyr,x_kpc,y_kpc,z_kpc,density_msun_kpc3,g1,g2,g3,g4,g5,g6"


def main(source, target):
    raw = open(source, "rb").read()
    title = ""
    initial = []
    rows = []
    for line in raw.decode("utf-8").splitlines():
        if line.startswith("#"):
            text = line.strip("#\\|/ ").strip()
            if "nominal orbit" in text:
                title = text
            if "±" in text:
                initial.append(text)
            continue
        fields = line.split()
        if len(fields) != 16:
            raise SystemExit(f"unexpected row width {len(fields)}")
        rows.append(",".join(f"{float(fields[i]):.10g}" for i in KEEP))
    if len(rows) != 1000 or len(initial) != 2:
        raise SystemExit(f"unexpected shape: {len(rows)} rows, {len(initial)} initial-condition lines")
    name = source.rsplit("/", 1)[-1]
    header = [
        "# Reduced from Bougakov, Khalil, Fouchard, Saillenfest, Famaey, Di Matteo & Haywood (2026),",
        "# 'Supplementary material aa60056-26', Zenodo, https://doi.org/10.5281/zenodo.20933813",
        "# (https://zenodo.org/records/20933813), licence CC-BY-4.0",
        "# (https://creativecommons.org/licenses/by/4.0/). Companion to A&A 712, A162, arXiv:2609.02693.",
        f"# Original file: {name}, sha256 {hashlib.sha256(raw).hexdigest()}",
        "# inside aa60056-26_SupplementaryMaterial.zip, md5 9be8072ab9f6ef8b4e139dd86b90aee1.",
        "# Changes made: kept 11 of 16 columns (dropped nID, vx, vy, vz, H); values rounded to 10",
        "# significant digits; header rewritten. Reduced by tools/reduce_published_series.py.",
        f"# Authors' header: {title}; full Galactic model.",
        f"# Initial Cartesian galactocentric position {initial[0]};",
        f"# initial cylindrical galactocentric velocity {initial[1]}.",
        "# Units: t Gyr; x, y, z kpc; density Msun/kpc^3; G1..G6 Gyr^-2.",
        NAMES,
    ]
    with open(target, "w", encoding="utf-8") as out:
        out.write("\n".join(header + rows) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
