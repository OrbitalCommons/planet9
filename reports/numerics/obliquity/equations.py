"""Independent Appendix Hamiltonian check (SciPy, no fitted coefficients).

Generate inputs with the Rust contour_inputs example, then run this file with
that JSON path as argv[1]. Times are Gyr; canonical momenta are normalized by
sqrt(Gamma). The explicit Appendix sign of H is used (main Eq. 4 omits it).
Solar spin uses the crate's capped 10-to-25.4-day Skumanich normalization:
this is a stated common assumption, not a recovered author implementation.
"""

import json, math, sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

p = json.loads(Path(sys.argv[1]).read_text())
G = p["g"]
D = p["gyr_days"]
giants = np.array(p["giants"])
L = sum(m * math.sqrt(G * a) for m, a in giants)
Q = sum(m * a * a for m, a in giants)
SG = sum(m / a**3 for m, a in giants)


def sun(t):
    omega = min(
        2 * math.pi / p["initial_period_days"],
        2 * math.pi / p["present_period_days"] * math.sqrt(4.5 / max(t, 1e-20)),
    )
    a = (
        16 * omega**2 * p["k2"] ** 2 * p["r_sun_au"] ** 6 / (9 * p["i_hat"] ** 2 * G)
    ) ** (1 / 3)
    return math.sqrt(G * a), G / 4 * SG * a * a


GS0, _ = sun(0)


def end(mass, a, e, inc, mode="paper", rtol=2e-10):
    m = mass * p["earth_mass_solar"]
    L9 = m * math.sqrt(G * a * (1 - e * e))
    C = G / 4 * Q * m / (a**3 * (1 - e * e) ** 1.5)

    def rhs(t, w):
        x, y, u, v, sx, sy = w
        r = x * x + y * y
        z = u * u + v * v
        c = 1 - z / 2
        f = math.sqrt(1 - z / 4)
        dot = x * u + y * v
        A = 0.5 - 0.75 * r
        hx = -1.5 * x * (3 * c * c - 1) + 3 * c * f * u
        hy = -1.5 * y * (3 * c * c - 1) + 3 * c * f * v
        hu = -6 * A * c * u + 3 * (-u * (f + c / (4 * f)) * dot + c * f * x)
        hv = -6 * A * c * v + 3 * (-v * (f + c / (4 * f)) * dot + c * f * y)
        if mode == "fixed":
            dsx = dsy = 0
        else:
            gs, cs = sun(t)
            fac = cs / gs * D
            q = math.sqrt(gs / GS0)
            dsx = -fac * (0.75 * y * q + 3 * sy)
            dsy = fac * (0.75 * x * q + 3 * sx)
        return [
            D * C / L * hy,
            -D * C / L * hx,
            D * C / L9 * hv,
            -D * C / L9 * hu,
            dsx,
            dsy,
        ]

    y0 = [0, 0, math.sqrt(2 * (1 - math.cos(math.radians(inc)))), 0, 0, 0]
    sol = solve_ivp(rhs, [0, 4.5], y0, method="DOP853", rtol=rtol, atol=rtol / 200)
    assert sol.success
    x, y, u, v, sx, sy = sol.y[:, -1]
    gs, _ = sun(4.5)

    def normal(x, y):
        r = x * x + y * y
        f = math.sqrt(1 - r / 4)
        return np.array([x * f, -y * f, 1 - r / 2])

    n = normal(x, y)
    ns = normal(sx * math.sqrt(GS0 / gs), sy * math.sqrt(GS0 / gs))
    return math.degrees(math.acos(np.clip(n @ ns, -1, 1)))


def gradient_check():
    # Central differences of the printed dimensionless orbital Hamiltonian;
    # this checks the four derivatives independently of their integration.
    w = np.array([0.03, -0.02, 0.31, 0.17])

    def h(w):
        x, y, u, v = w
        r = x * x + y * y
        z = u * u + v * v
        c = 1 - z / 2
        return (0.5 - 0.75 * r) * (3 * c * c - 1) + 3 * c * math.sqrt(1 - z / 4) * (
            x * u + y * v
        )

    x, y, u, v = w
    c = 1 - (u * u + v * v) / 2
    f = math.sqrt(1 - (u * u + v * v) / 4)
    A = 0.5 - 0.75 * (x * x + y * y)
    dot = x * u + y * v
    analytic = np.array(
        [
            -1.5 * x * (3 * c * c - 1) + 3 * c * f * u,
            -1.5 * y * (3 * c * c - 1) + 3 * c * f * v,
            -6 * A * c * u + 3 * (-u * (f + c / (4 * f)) * dot + c * f * x),
            -6 * A * c * v + 3 * (-v * (f + c / (4 * f)) * dot + c * f * y),
        ]
    )
    finite = []
    for j in range(4):
        d = np.zeros(4)
        d[j] = 1e-6
        finite.append((h(w + d) - h(w - d)) / 2e-6)
    assert np.max(np.abs(analytic - finite)) < 1e-8
    # Numerical precision check, not an agreement assertion against a paper.
    assert abs(end(20, 400, 0.4, 12.85) - end(20, 400, 0.4, 12.85, rtol=2e-12)) < 1e-6


if __name__ == "__main__":
    gradient_check()
    for cell in p["cells"]:
        m, a, e = [cell[k] for k in ["mass_earth", "a_au", "e"]]
        out = dict(cell)
        for mode in ["fixed", "paper"]:
            try:
                out[mode + "_required_deg"] = brentq(
                    lambda i: end(m, a, e, i, mode) - 6, 5, 50, xtol=1e-6
                )
            except ValueError:
                out[mode + "_required_deg"] = None
        print(json.dumps(out), flush=True)

    # Approximate vector-arrow anchors from inc.pdf, not exact contour samples.
    anchor_path = Path(__file__).with_name("contour-anchors.jsonl")
    if anchor_path.exists():
        for line in anchor_path.read_text().splitlines():
            anchor = json.loads(line)
            value = brentq(
                lambda i: end(anchor["mass_earth"], anchor["a"], anchor["e"], i) - 6,
                5,
                50,
            )
            assert abs(value - anchor["paper"]) < 1e-5
