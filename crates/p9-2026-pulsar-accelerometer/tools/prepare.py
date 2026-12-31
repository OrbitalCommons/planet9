"""Prepare sourced scalar timing inputs and independently computed force grids.
Run in this crate; uses galpy MWPotential2014 and Gala MilkyWayPotential2022.
No table-I output or desired sky limit is an input.
"""

import csv, json, math
from pathlib import Path
import numpy as np
import astropy.units as u
from astropy.constants import c
import gala, gala.potential as gp
import galpy
from galpy.potential import MWPotential2014, evaluateRforces, evaluatezforces

b = Path(__file__).resolve().parents[1] / "data"
with (b / "donlon-final-v3.csv").open() as f:
    rows = [
        {k: (v if k == "NAME" else float(v)) for k, v in row.items()}
        for row in list(csv.DictReader(f))[1:]
        if row["NAME"]
    ]


def setv(r, k, v, e):
    r[k] = v
    r[k + "_ERR"] = e


def components(r, x, ex, y, ey):
    setv(r, "PMTOT", math.hypot(x, y), math.hypot(x * ex, y * ey) / math.hypot(x, y))


for r in rows:
    n = r["NAME"]
    if (
        n == "J0437-4715"
    ):  # Reardon2024 Table1, longer DR2e column, NOT Shklovskii distance.
        setv(r, "PX", 6.43, 0.04)
        setv(r, "PB", 5.74104582, 0.00000016)
        setv(r, "PBDOT", 3.7329e-12, 0.0015e-12)
        components(r, 121.4429, 0.0005, -71.4715, 0.0005)
    if (
        n == "J0737-3039A/B"
    ):  # Kramer2021 TableIV and Eq47; symmetric quoted-error midpoint.
        setv(r, "PX", 1.36, 0.11)
        setv(r, "PB", 0.1022515592973, 1e-12)
        setv(r, "PBDOT", -1.247920e-12, 0.000078e-12)
        setv(r, "PBDOT_GR", -1.247827e-12, 0.0000065e-12)
        components(r, -2.567, 0.030, 2.082, 0.038)
    if (
        n == "J0613-0200"
    ):  # Antoniadis2023 TableB1, published fitted values, not tutorial parfiles.
        setv(r, "PB", 1.198512575192, 8e-12)
        setv(r, "PBDOT", 3.5e-14, 0.2e-14)
        setv(r, "PX", 1.00, 0.05)
        components(r, 1.837, 0.002, -10.359, 0.006)
    if n == "J1012+5307":  # TableB2 orbital timing only; astrometry remains final-v3.
        setv(r, "PB", 0.604672722921, 3e-12)
        setv(r, "PBDOT", 5.46e-14, 0.06e-14)
    if n == "J1022+1001":  # TableB2 astrometry only.
        setv(r, "PX", 1.16, 0.08)
        components(r, -15.916, 0.004, -18.0, 4.0)
    if n == "J1600-3053":  # TableB3 orbital timing + Reardon2021 TableA4 parallax.
        setv(r, "PB", 14.3484635, 0.0000002)
        setv(r, "PBDOT", 3.6e-13, 0.3e-13)
        setv(r, "PX", 0.53, 0.06)
    if n == "J1909-3744":  # Liu2020 Table1
        setv(r, "PX", 0.861, 0.013)
        setv(r, "PB", 1.533449474305, 5e-12)
        setv(r, "PBDOT", 5.1087e-13, 0.0013e-13)
        components(r, -9.512, 0.001, -35.782, 0.005)
        setv(
            r, "PBDOT_GR", -2.79e-15, 0.03e-15
        )  # Liu2020 Eq6, not a fitted Galactic residual.
sources = []
for r in rows:
    l = math.radians(r["GL"])
    lat = math.radians(r["GB"])
    sources.append(
        dict(
            name=r["NAME"],
            direction=[
                math.cos(lat) * math.cos(l),
                math.cos(lat) * math.sin(l),
                math.sin(lat),
            ],
            parallax=[r["PX"], r["PX_ERR"]],
            pm=[r["PMTOT"], r["PMTOT_ERR"]],
            period=[r["PB"], r["PB_ERR"]],
            pdot=[r["PBDOT"], r["PBDOT_ERR"]],
            gr=[r["PBDOT_GR"], r["PBDOT_GR_ERR"]],
        )
    )
# Log-grid includes extreme inverse-parallax tails without clipping draws.
# Beyond the final grid point the smooth Galactic pulsar acceleration tends to
# zero; grids cover 1e12 kpc, vastly beyond any finite sampled distance.
d = np.geomspace(1e-6, 1e12, 8193)
sun = np.array([-8.178, 0, 0.0208])
gala_pot = gp.MilkyWayPotential2022()


def force(x, model):
    if model == "Gala2022":
        return gala_pot.acceleration(x.T * u.kpc).to_value(u.m / u.s**2).T
    R = np.hypot(x[:, 0], x[:, 1])
    z = x[:, 2]
    # Published MW2014 defaults: 8 kpc, 220 km/s; observation point remains8.178.
    fr = evaluateRforces(MWPotential2014, R / 8, z / 8, use_physical=False)
    fz = evaluatezforces(MWPotential2014, R / 8, z / 8, use_physical=False)
    factor = ((220 * u.km / u.s) ** 2 / (8 * u.kpc)).to_value(u.m / u.s**2)
    return np.column_stack((fr * x[:, 0] / R, fr * x[:, 1] / R, fz)) * factor


angular = u.rad.to(u.microarcsecond) * u.yr.to(u.s) / c.to_value(u.m / u.s)
models = []
for model in ["MW2014", "Gala2022"]:
    a0 = force(sun[None, :], model)[0]
    grids = []
    for s in sources:
        n = np.array(s["direction"])
        a = force(sun[None, :] + d[:, None] * n, model)
        grids.append(((a - a0) @ n * angular).tolist())
    models.append(dict(name=model, galactic=grids))
result = dict(
    sources=sources,
    distances_kpc=d.tolist(),
    models=models,
    versions=dict(gala=gala.__version__, galpy=galpy.__version__),
)
(b / "inputs.json").write_text(json.dumps(result, separators=(",", ":")) + "\n")
print(len(sources), "sources; galpy", galpy.__version__, "gala", gala.__version__)
