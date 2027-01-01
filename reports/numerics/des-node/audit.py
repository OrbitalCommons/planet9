"""Audit the archived DES Kuiper null; numpy/scipy, no target fitting.

Pass --holdout to use an independent seed run through the exposure replay.
Frame verification reads the original journal FITS via --fits (astropy).
"""

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.stats import kstest
from astropy.stats import kuiper_false_positive_probability

ROOT = Path(__file__).resolve().parents[3]
p = argparse.ArgumentParser()
p.add_argument("--holdout", type=Path, required=True)
p.add_argument("--fits", type=Path, required=True)
a = p.parse_args()
base = ROOT / "crates/p9-2021-des-catalog/data"
train = json.loads((base / "replay.json").read_text())
held = json.loads(a.holdout.read_text())
objects = json.loads((base / "extreme_tnos.json").read_text())
rng = np.random.default_rng(20270101)
N, TRIALS = len(objects), 20000


def vstat(u):
    u = np.sort(np.mod(u, 1), axis=-1)
    return np.max(np.arange(1, N + 1) / N - u, axis=-1) + np.max(
        u - np.arange(N) / N, axis=-1
    )


# Independent reference distribution, not fitted to observed catalogue p-values.
null = np.sort(vstat(rng.random((200000, N))))


def pvalue(u):
    return (len(null) - np.searchsorted(null, vstat(u), side="left") + 1) / (
        len(null) + 1
    )


def cdf(h):
    return np.r_[0, np.cumsum(np.mean(h / h.sum(axis=1)[:, None], axis=0))]


def transform(deg, f):
    return np.interp(np.mod(deg, 360), np.arange(361), f)


def summarize(values):
    t = kstest(values, "uniform")
    return dict(
        mean=float(np.mean(values)),
        fraction_below_005=float(np.mean(values < 0.05)),
        decile_counts=np.histogram(values, np.linspace(0, 1, 11))[0].tolist(),
        ks_D=float(t.statistic),
        ks_p=float(t.pvalue),
    )


def sample_mixture(h, size):
    # Inverse-detection weighting makes each detected object component equally likely.
    f = cdf(h)
    return np.interp(rng.random(size), f, np.arange(361))


results = []
for k, key in enumerate(["argp_deg", "node_deg", "varpi_deg"]):
    h = np.array([x["histograms"][k] for x in train["objects"]])
    h2 = np.array([x["histograms"][k] for x in held["objects"]])
    f = cdf(h)
    f2 = cdf(h2)
    observed = np.array([x[key] for x in objects])
    V = float(vstat(transform(observed, f)))
    same = pvalue(transform(sample_mixture(h, (TRIALS, N)), f))
    control = pvalue(transform(sample_mixture(h2, (TRIALS, N)), f))
    # Conditional-one-per-object sampling is NOT the same iid mixture null.
    stratified = np.column_stack(
        [
            np.interp(
                rng.random(TRIALS), np.r_[0, np.cumsum(row) / row.sum()], np.arange(361)
            )
            for row in h2
        ]
    )
    wrong = pvalue(sample_mixture(h2, (TRIALS, N)) / 360)
    wrap = []
    for shift in [1, 90, 180, 359]:
        shifted = np.roll(h, shift, axis=1)
        wrap.append(abs(float(vstat(transform(observed + shift, cdf(shifted)))) - V))
    results.append(
        dict(
            angle=train["kuiper"][k]["angle"],
            observed_V=V,
            asymptotic_p=float(kuiper_false_positive_probability(V, N)),
            observed_p=float(pvalue(transform(observed, f))),
            holdout_observed_p=float(pvalue(transform(observed, f2))),
            same_distribution=summarize(same),
            heldout_replay=summarize(control),
            one_per_object=summarize(pvalue(transform(stratified, f))),
            ignoring_footprint=summarize(wrong),
            max_wrap_error=max(wrap),
            max_train_holdout_cdf_gap=float(np.max(np.abs(f - f2))),
            occupied_node_bins_per_object=(
                [int(np.count_nonzero(row)) for row in h] if k == 1 else None
            ),
        )
    )

from astropy.table import Table

fits = Table.read(a.fits)
rows = fits[(fits["a"] > 150) & (fits["q"] > 30)]
eps = np.deg2rad(23.439291111)
rot = np.array(
    [[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]]
)
frame = []
for r in rows:
    pos = np.array([r[k] for k in ["x", "y", "z"]])
    vel = np.array([r[k] for k in ["vx", "vy", "vz"]])
    h = np.cross(pos, vel)
    ecl = rot @ h
    node = lambda h: float(np.rad2deg(np.arctan2(h[0], -h[1])) % 360)
    error = lambda x, y: float(abs((x - y + 180) % 360 - 180))
    frame.append(
        dict(
            name=str(r["MPC"]),
            catalogue_node_deg=float(r["lan"]),
            equatorial_node_deg=node(h),
            ecliptic_node_deg=node(ecl),
            error_deg=error(node(ecl), r["lan"]),
        )
    )
# Deliberately wrong-frame observed nodes scored against the correct ecliptic null.
byname = {x["name"]: x for x in frame}
wrong_nodes = np.array([byname[x["name"]]["equatorial_node_deg"] for x in objects])
h = np.array([x["histograms"][1] for x in train["objects"]])
out = dict(
    seed=20270101,
    trials=TRIALS,
    reference_draws=len(null),
    training_seed=train["seed"],
    holdout_seed=held["seed"],
    holdout_sha256=hashlib.sha256(a.holdout.read_bytes()).hexdigest(),
    results=results,
    frames=frame,
    wrong_frame_observed_p=float(pvalue(transform(wrong_nodes, cdf(h)))),
)
print(json.dumps(out, indent=2))
