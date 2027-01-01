"""Independent SciPy check of the Rust conditional likelihood fit (Eq. 16)."""

from pathlib import Path
import json
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import i0e

root = Path(__file__).resolve().parents[3]
data = root / "crates/p9-2025-planet-y/data"
rows = json.loads((data / "table1_mpc.json").read_text())
frames = json.loads((data / "source.json").read_text())["frames"]
# Same standard gravitational parameter, in AU^3/day^2; check against core.
mu = 0.0002959122082855911


def state(o, f):
    a, e = o["a_au"], o["e"]
    m = np.deg2rad(o["mean_anomaly_deg"]) + np.sqrt(mu / a**3) * (
        f["jd"] - o["epoch_jd"]
    )
    E = m
    for _ in range(50):
        step = (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
        E -= step
        if abs(step) < 1e-13:
            break
    x = a * (np.cos(E) - e)
    y = a * np.sqrt(1 - e * e) * np.sin(E)
    fac = np.sqrt(mu * a) / (a * (1 - e * np.cos(E)))
    vx = -fac * np.sin(E)
    vy = fac * np.sqrt(1 - e * e) * np.cos(E)
    n, w, i = np.deg2rad([o["node_deg"], o["argp_deg"], o["i_deg"]])
    rz = lambda t: np.array(
        [[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]]
    )
    rx = np.array([[1, 0, 0], [0, np.cos(i), -np.sin(i)], [0, np.sin(i), np.cos(i)]])
    R = rz(n) @ rx @ rz(w)
    pos = R @ np.array([x, y, 0]) + f["sun_pos_au"]
    vel = R @ np.array([vx, vy, 0]) + f["sun_vel_au_day"]
    pole = np.cross(pos, vel)
    return pos / np.linalg.norm(pos), pole / np.linalg.norm(pole)


def fit(objects, frame):
    r, j = map(np.array, zip(*(state(o, frame) for o in objects)))

    def nll(b):
        x = np.linalg.norm(np.cross(b, r), axis=1)
        return np.sum(np.log(i0e(x)) + x) - b @ j.sum(axis=0)

    fits = [
        minimize(nll, start, method="BFGS", options={"gtol": 1e-7})
        for start in [[0.0, 0.0, 0.0], [1.0, 2.0, 10.0], [-5.0, 5.0, 50.0]]
    ]
    best = min(fits, key=lambda z: z.fun)
    b = best.x
    g = np.linalg.norm(b)
    m = b / g
    i, n = np.deg2rad([1.6, 107.0])
    inv = np.array([np.sin(i) * np.sin(n), -np.sin(i) * np.cos(n), np.cos(i)])
    null = minimize_scalar(lambda g: nll(g * inv), bounds=(0, 1000), method="bounded")
    delta = null.fun - best.fun
    return dict(
        n=len(objects),
        inclination_deg=float(np.rad2deg(np.arccos(m[2]))),
        node_deg=float(np.rad2deg(np.arctan2(m[0], -m[1])) % 360),
        gamma=g,
        log_likelihood=-best.fun,
        null_log_likelihood=-null.fun,
        sqrt_2_delta_log_likelihood=float(np.sqrt(2 * delta)),
        false_alarm_probability=float(np.exp(-delta)),
    )


print(
    json.dumps(
        [
            dict(
                epoch_jd=f["jd"],
                bins=[
                    dict(
                        lo_au=lo,
                        hi_au=hi,
                        fit=fit([o for o in rows if lo <= o["paper_a_au"] < hi], f),
                    )
                    for lo, hi in [(80, 200), (200, 400), (80, 400)]
                ],
            )
            for f in frames
        ],
        indent=2,
    )
)
