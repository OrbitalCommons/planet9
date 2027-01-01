#!/usr/bin/env python3
"""Rebuild classicals.csv from its two public sources (standard library only).

1. Siraj, Chyba & Tremaine 2025, ApJL 994, L36, machine-readable Table 1
   (free inclination and eccentricity of the 1650 Volk & Van Laerhoven 2024
   classicals; no semimajor axis). CC-BY-4.0.
2. Volk & Van Laerhoven, TNO-classifications, december-2023 table
   (class and a, e, i for 3356 objects; the frame of a is not stated,
   see README.md). CC-BY-4.0.

The two tables list the 1650 classicals in the same order. The join is by
position, checked row by row: the unpacked Volk designation must be the
L36 name, start it, appear in it in parentheses (objects numbered since
December 2023) or follow an "=" (identifications), and the osculating
inclinations must agree.

Usage: python3 -I refresh.py [OUT_CSV]   (default: classicals.csv next to it)
"""
import hashlib
import sys
import urllib.request
from pathlib import Path

L36_URL = ("https://content.cld.iop.org/journals/2041-8205/994/2/L36/"
           "revision1/apjlae1ca4t1_mrt.txt")
L36_SHA256 = "259e61a049d8fc9b04f39111833b70b8dcbc12441e064790070eecf581658412"
VOLK_URL = ("https://raw.githubusercontent.com/katvolk/TNO-classifications/"
            "main/december-2023-allTNO-classifications.csv")
VOLK_SHA256 = "1091b3cb52c9543c9568d8a6cf8f7cd1d99641b3f19d49009aa283ad9a3b11cb"


def fetch(url, sha):
    with urllib.request.urlopen(url, timeout=120) as r:
        raw = r.read()
    got = hashlib.sha256(raw).hexdigest()
    if got != sha:
        sys.exit(f"{url}: sha256 {got} != {sha}; source changed")
    return raw.decode("utf-8-sig")


def unpack_number(s):
    if s.isdigit():
        return str(int(s))
    raise ValueError(s)


def unpack_provisional(p):
    # MPC packed provisional designation, e.g. K22QQ1D -> 2022 QD261.
    century = {"I": 18, "J": 19, "K": 20}[p[0]]
    year = century * 100 + int(p[1:3])
    half, second = p[3], p[6]
    c = p[4]
    if c.isdigit():
        cycle = int(c) * 10
    elif c.isupper():
        cycle = (ord(c) - ord("A") + 10) * 10
    else:
        cycle = (ord(c) - ord("a") + 36) * 10
    cycle += int(p[5])
    return f"{year} {half}{second}{cycle if cycle else ''}"


def unpack(des):
    des = des.strip()
    if des.isdigit():
        return unpack_number(des)
    if len(des) == 7:
        return unpack_provisional(des)
    raise ValueError(f"unhandled designation {des!r}")


def parse_l36(text):
    lines = text.splitlines()
    # Data start after the last dashed rule of the byte-by-byte header.
    start = max(i for i, l in enumerate(lines) if l.startswith("-----")) + 1
    rows = []
    for l in lines[start:]:
        if not l.strip():
            continue
        rows.append({
            "name": l[0:36].strip(),
            "free_i": float(l[37:45]),
            "free_e": float(l[46:53]),
            "i": float(l[54:62]),
            "e": float(l[63:70]),
        })
    return rows


def parse_volk(text):
    rows = []
    for l in text.splitlines()[1:]:
        f = [x.strip() for x in l.split(",")]
        if len(f) < 9 or f[1] != "classical":
            continue
        rows.append({"des": f[0], "a": float(f[5]), "e": float(f[6]),
                     "i": float(f[7])})
    return rows


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else \
        Path(__file__).with_name("classicals.csv")
    l36 = parse_l36(fetch(L36_URL, L36_SHA256))
    volk = parse_volk(fetch(VOLK_URL, VOLK_SHA256))
    assert len(l36) == len(volk) == 1650, (len(l36), len(volk))
    lines = ["des,name,a_au,free_i_deg,free_e"]
    for s, v in zip(l36, volk):
        d = unpack(v["des"])
        n = s["name"]
        assert (n == d or n.startswith(d + " ") or f"({d})" in n
                or n.endswith(f"= {d}")), (v["des"], d, n)
        # Osculating elements of the two tables (different epochs and
        # orbit fits) agree to 0.0104 deg in i and 0.071 in e (2003 FJ127).
        assert abs(s["i"] - v["i"]) < 0.02 and abs(s["e"] - v["e"]) < 0.1, (n, s, v)
        assert "," not in n
        lines.append(f"{v['des']},{n},{v['a']},{s['free_i']},{s['free_e']}")
    blob = ("\n".join(lines) + "\n").encode()
    out.write_bytes(blob)
    print(f"wrote {out}: {len(lines) - 1} rows, sha256 {hashlib.sha256(blob).hexdigest()}")


if __name__ == "__main__":
    main()
