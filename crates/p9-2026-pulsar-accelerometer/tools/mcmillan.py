"""Compute shared posterior fields with McMillan's GalPot (see README).
Low-rank compression is numerical, not a Gaussian posterior approximation:
every coefficient row still denotes one actual joint posterior parameter draw.
"""

import csv
import hashlib
import json
from pathlib import Path
import tempfile
import subprocess
import GalPot
import numpy as np
import astropy.units as u
from astropy.constants import c
from GalPot import GalaxyPotential

galpot_commit = "bbb56db68f1a5c2de2259660e04c6a19e1898a4e"
assert (
    subprocess.check_output(
        ["git", "-C", str(Path(GalPot.__file__).parent), "rev-parse", "HEAD"], text=True
    ).strip()
    == galpot_commit
)
base = Path(__file__).resolve().parents[1] / "data"
raw = (base / "mcmillan-draws.csv").read_bytes()
manifest = json.loads((base / "mcmillan-manifest.json").read_text())
assert hashlib.sha256(raw).hexdigest() == manifest["sha256"]
rows = list(csv.DictReader(raw.decode().splitlines()))
inputs = json.loads((base / "inputs.json").read_text())
# Same fine grid as the fixed potentials, including the inverse-parallax tail.
distances = np.array(inputs["distances_kpc"])
directions = np.array([s["direction"] for s in inputs["sources"]])
sun = np.array([-8.178, 0, 0.0208])
x = sun + distances[None, :, None] * directions[:, None, :]
flat = x.reshape(-1, 3)
radius = np.hypot(flat[:, 0], flat[:, 1])
angular = (
    (u.kpc / u.Myr**2).to(u.m / u.s**2)
    * u.rad.to(u.microarcsecond)
    * u.yr.to(u.s)
    / c.to_value(u.m / u.s)
)
# The cache name binds all geometric inputs, posterior rows and solver version.
cache_key = hashlib.sha256(
    raw
    + distances.tobytes()
    + directions.tobytes()
    + sun.tobytes()
    + galpot_commit.encode()
).hexdigest()
cache = Path(tempfile.gettempdir()) / f"wang-mcmillan-{cache_key}.npy"
if cache.exists():
    fields = np.load(cache)
    assert fields.shape == (len(rows), flat.shape[0])
else:
    fields = np.empty((len(rows), flat.shape[0]))
    with tempfile.TemporaryDirectory(prefix="wang-galpot-") as tmp:
        path = Path(tmp) / "draw.Tpot"
        for i, row in enumerate(rows):
            # Chain text, already in GalPot units; fixed values as checked
            # against every chain line by draw_chain.py.
            path.write_text(
                f"4\n{row['DiskPar00']} {row['DiskPar01']} .3 0 0\n"
                f"{row['DiskPar10']} {row['DiskPar11']} .9 0 0\n"
                "53131900 7 -.085 4 0\n2179950000 1.5 -.045 12 0\n2\n"
                f"{row['SphrPar00']} .5 0 1.8 .075 2.1\n"
                f"{row['SphrPar10']} 1 1 3 {row['SphrPar14']} 0\n"
            )
            pot = GalaxyPotential(str(path))
            fr, fz = pot.ForceRz(radius, flat[:, 2])
            force = np.column_stack(
                (fr * flat[:, 0] / radius, fr * flat[:, 1] / radius, fz)
            )
            fr0, fz0 = pot.ForceRz(abs(sun[0]), sun[2])
            delta = force - np.array([-fr0, 0, fz0])
            fields[i] = (delta.reshape(x.shape) * directions[:, None, :]).sum(
                axis=2
            ).ravel() * angular
            if i % 32 == 0:
                print("posterior potential", i, "/", len(rows), flush=True)
    np.save(cache, fields)  # about 1.7 MB per draw; delete it afterwards
assert np.isfinite(fields).all()
mean = fields.mean(axis=0)
# The grids for all draws take several GB: centre in place and check in blocks.
fields -= mean
centered = fields


def worst(offset, basis):
    """Largest |centred field + offset - coefficients @ basis| over all draws."""
    return max(
        np.max(
            np.abs(centered[i : i + 256] + offset - coefficients[i : i + 256] @ basis)
        )
        for i in range(0, len(rows), 256)
    )


# Gram eigendecomposition avoids a much larger right-singular matrix.
eigenvalues, vectors = np.linalg.eigh(centered @ centered.T)
order = np.argsort(eigenvalues)[::-1]
vectors = vectors[:, order]
errors = []
for rank in (8, 12, 16, 24, 32, 48, 64):
    coefficients = vectors[:, :rank]
    basis = coefficients.T @ centered
    error = worst(0.0, basis)
    errors.append([rank, float(error)])
    print("rank/max absolute field error (microarcsec/yr)", rank, error, flush=True)
    if error < 1e-5:
        break
assert error < 1e-5, "Increase rank; do not relax precision to fit the headline."
# Store f32 fields, f64 posterior coefficients; verify the combined numerical
# error against every original draw/grid point, not only the SVD truncation.
stored = np.vstack((mean[None, :], basis)).astype("<f4")
error = worst(mean - stored[0].astype(float), stored[1:].astype(float))
assert error < 1e-5
field_file = base / "mcmillan-fields.f32"
field_file.write_bytes(stored.tobytes())
coefficient_file = base / "mcmillan-coefficients.f64"
coefficient_file.write_bytes(np.ascontiguousarray(coefficients, dtype="<f8").tobytes())
output = dict(
    name="McMillan2017",
    coefficients_sha256=hashlib.sha256(coefficient_file.read_bytes()).hexdigest(),
    coefficients_format="little-endian f64; [posterior draw][basis field], draws in the order of mcmillan-draws.csv",
    rank=rank,
    sources=len(directions),
    grid_points=len(distances),
    max_compression_error=float(error),
    compression_checks=errors,
    posterior_draws=len(rows),
    galpot_commit="bbb56db68f1a5c2de2259660e04c6a19e1898a4e",
    posterior_sha256=manifest["sha256"],
    fields_sha256=hashlib.sha256(field_file.read_bytes()).hexdigest(),
    format="little-endian f32; [mean then rank basis fields][source][log-distance]; microarcsec/year",
)
(base / "mcmillan-fields.json").write_text(json.dumps(output, indent=2) + "\n")
print("saved", field_file, "max error", error, flush=True)
