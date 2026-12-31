"""Draw Galactic-potential models from the full McMillan (2017) posterior chain.

Source: Paul J. McMillan, "MCMC chain of Milky Way gravitational potential
models from McMillan (2017)", https://doi.org/10.5281/zenodo.6219842, CC BY 4.0.
The 184 MB chain is not archived here; fetch it to a directory outside the
repository and pass its path:

    curl -L -o McMillan2017MilkyWayMCMCOutput.csv \
      "https://zenodo.org/records/6219842/files/McMillan2017MilkyWayMCMCOutput.csv?download=1"
    python -I tools/draw_chain.py /path/to/McMillan2017MilkyWayMCMCOutput.csv write

Without the final `write` it prints the chain statistics and changes nothing.

Each line of the chain is one model that the Metropolis-Hastings walk stayed at
for `N_chain` steps, so a fair draw weights a line by `N_chain`. The chain mixes
slowly, so the draw is spread over all of it: with S the total number of steps,
draw k of N is the line holding step (k + u) S / N, where u is one uniform
number from the seeded generator. This is systematic sampling: every step has
the same chance 1/S of being picked for each draw, and no stretch of the chain
longer than S / N steps is skipped.

The draw size is set by the chain alone, before any pulsar quantity is
computed. The chain holds only a few hundred independent samples (`ESS`, from
batch means), so its own means are uncertain by 1 / sqrt(ESS) standard
deviations. The draw is the smallest size on `LADDER` whose worst-case mean
shift from the whole chain (see `convergence`) is below that: a larger draw
would resolve the chain no better than the chain resolves the posterior.
Parameter text is copied from the chain unchanged. Needs only numpy.
"""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np

SOURCE_URL = "https://zenodo.org/records/6219842/files/McMillan2017MilkyWayMCMCOutput.csv?download=1"
SOURCE_MD5 = "8613698df17606134739fe669f204d46"
SOURCE_BYTES = 183998622
SEED = 20261231
LADDER = (256, 512, 1024, 2048, 4096, 8192, 16384)
OFFSETS = 64
# The seven parameters the chain varies, and what each is.
FREE = {
    "DiskPar00": "thin-disc central surface density, Msun/kpc^2",
    "DiskPar01": "thin-disc scale length, kpc",
    "DiskPar10": "thick-disc central surface density, Msun/kpc^2",
    "DiskPar11": "thick-disc scale length, kpc",
    "SphrPar00": "bulge scale density, Msun/kpc^3",
    "SphrPar10": "halo scale density, Msun/kpc^3",
    "SphrPar14": "halo scale radius, kpc",
}
# Derived columns, carried for checking only; the force grids do not use them.
DERIVED = ("R0", "v0", "Kz")
# Everything else GalPot needs is constant along the chain; `tools/mcmillan.py`
# writes these values into the potential file, so check them here.
FIXED = {
    "DiskPar02": 0.3,
    "DiskPar03": 0,
    "DiskPar04": 0,
    "DiskPar12": 0.9,
    "DiskPar13": 0,
    "DiskPar14": 0,
    "DiskPar20": 53131900.0,
    "DiskPar21": 7,
    "DiskPar22": -0.085,
    "DiskPar23": 4,
    "DiskPar24": 0,
    "DiskPar30": 2179950000.0,
    "DiskPar31": 1.5,
    "DiskPar32": -0.045,
    "DiskPar33": 12,
    "DiskPar34": 0,
    "SphrPar01": 0.5,
    "SphrPar02": 0,
    "SphrPar03": 1.8,
    "SphrPar04": 0.075,
    "SphrPar05": 2.1,
    "SphrPar11": 1,
    "SphrPar12": 1,
    "SphrPar13": 3,
    "SphrPar15": 0,
}


def systematic(cumulative, n, offset):
    """Lines holding steps (k + offset) S / n, k = 0..n-1."""
    steps = (np.arange(n) + offset) * (cumulative[-1] / n)
    return np.searchsorted(cumulative, steps, side="right")


def moments(values, weights):
    mean = np.average(values, axis=0, weights=weights)
    centred = values - mean
    covariance = (centred * weights[:, None]).T @ centred / weights.sum()
    sd = np.sqrt(np.diag(covariance))
    return mean, sd, covariance / np.outer(sd, sd)


def autocorrelation_steps(values, weights):
    """Integrated autocorrelation time, in chain steps, from batch means.

    The chain is cut into 64 stretches of equal step count; the variance of
    the stretch means, compared with the variance of single steps, gives the
    number of steps per independent sample. Returns the largest over columns.
    """
    cumulative = np.cumsum(weights)
    batches = 64
    edges = np.searchsorted(
        cumulative, np.arange(1, batches) * cumulative[-1] / batches
    )
    mean, sd, _ = moments(values, weights)
    batch_means = np.array(
        [
            np.average(v, axis=0, weights=w)
            for v, w in zip(np.split(values, edges), np.split(weights, edges))
        ]
    )
    batch_steps = cumulative[-1] / batches
    return float(np.max(batch_steps * batch_means.var(axis=0, ddof=1) / sd**2))


def convergence(values, weights):
    """How far a systematic draw of each size sits from the whole chain.

    For each size, 64 evenly spaced offsets are tried and the worst case over
    offsets and over the ten columns is kept: the mean in units of the chain's
    standard deviation, the standard deviation as a fraction, and the largest
    change in any correlation coefficient.
    """
    cumulative = np.cumsum(weights)
    mean, sd, correlation = moments(values, weights)
    rows = []
    for n in LADDER:
        worst = np.zeros(3)
        for j in range(OFFSETS):
            picked = values[systematic(cumulative, n, (j + 0.5) / OFFSETS)]
            m, s, c = moments(picked, np.ones(n))
            worst = np.maximum(
                worst,
                [
                    np.max(np.abs(m - mean) / sd),
                    np.max(np.abs(s / sd - 1)),
                    np.max(np.abs(c - correlation)),
                ],
            )
        rows.append(
            dict(draws=n, mean_sd=worst[0], sd_fraction=worst[1], correlation=worst[2])
        )
    return rows


def main():
    chain_path = Path(sys.argv[1])
    raw = chain_path.read_bytes()
    assert len(raw) == SOURCE_BYTES, len(raw)
    assert hashlib.md5(raw).hexdigest() == SOURCE_MD5, "chain md5 mismatch"
    lines = raw.decode().splitlines()
    header = lines[0].split(",")
    body = [line.split(",") for line in lines[1:]]
    assert all(len(row) == len(header) for row in body)
    column = {name: i for i, name in enumerate(header)}
    for name, value in FIXED.items():
        assert all(float(row[column[name]]) == value for row in body), name
    names = list(FREE) + list(DERIVED)
    values = np.array([[float(row[column[k]]) for k in names] for row in body])
    weights = np.array([float(row[column["N_chain"]]) for row in body])
    assert (weights >= 1).all() and (weights == np.round(weights)).all()
    cumulative = np.cumsum(weights)
    steps = int(cumulative[-1])
    mean, sd, _ = moments(values, weights)
    tau = autocorrelation_steps(values, weights)
    table = convergence(values, weights)
    print(f"{len(body)} lines, {steps} steps")
    print(
        f"slowest autocorrelation time {tau:.0f} steps; about {steps / tau:.0f} independent samples"
    )
    for name, m, s in zip(names, mean, sd):
        print(f"  {name}: mean {m:.6g}, sd {s:.6g}")
    print(
        "draws: worst |mean shift|/sd, worst |sd ratio - 1|, worst |correlation shift|"
    )
    for row in table:
        print(
            f"  {row['draws']}: {row['mean_sd']:.4f} {row['sd_fraction']:.4f} {row['correlation']:.4f}"
        )
    limit = (tau / steps) ** 0.5
    n = next(row["draws"] for row in table if row["mean_sd"] < limit)
    print(f"chain's own mean uncertainty {limit:.4f} sd; draw size {n}")
    if sys.argv[2:] != ["write"]:
        return
    offset = float(np.random.default_rng(SEED).random())
    picked = systematic(cumulative, n, offset)
    keep = ["N_chain"] + names
    text = "chain_line," + ",".join(keep) + "\n"
    for i in picked:
        text += f"{i}," + ",".join(body[i][column[k]] for k in keep) + "\n"
    base = Path(__file__).resolve().parents[1] / "data"
    (base / "mcmillan-draws.csv").write_text(text)
    draw_mean, draw_sd, _ = moments(values[picked], np.ones(n))
    manifest = dict(
        title="MCMC chain of Milky Way gravitational potential models from McMillan (2017)",
        author="Paul J. McMillan",
        doi="10.5281/zenodo.6219842",
        license="CC BY 4.0 https://creativecommons.org/licenses/by/4.0/",
        source=dict(
            url=SOURCE_URL,
            bytes=SOURCE_BYTES,
            md5=SOURCE_MD5,
            sha256=hashlib.sha256(raw).hexdigest(),
        ),
        chain_lines=len(body),
        chain_steps=steps,
        autocorrelation_steps=tau,
        independent_samples=steps / tau,
        method="systematic sampling in chain steps: draw k is the line holding step (k + offset) * chain_steps / draws; a line is weighted by N_chain",
        modifications="lines selected as described; seven varied parameter columns, N_chain, R0, v0 and Kz copied as text; other columns dropped",
        seed=SEED,
        offset=offset,
        draws=n,
        draw_size_rule="smallest size in the convergence table whose worst mean shift is below sqrt(autocorrelation_steps / chain_steps), the chain's own uncertainty on a mean in standard deviations",
        draw_size_limit=limit,
        unique_lines=int(len(set(picked.tolist()))),
        file="data/mcmillan-draws.csv",
        sha256=hashlib.sha256(text.encode()).hexdigest(),
        units="chain units: Msun/kpc^2 (disc surface densities), Msun/kpc^3 (spheroid densities), kpc, km/s; chain_line counts data lines from 0",
        columns=FREE,
        fixed=FIXED,
        chain_mean_sd_and_draw_mean_sd={
            name: [float(a), float(b), float(c), float(d)]
            for name, a, b, c, d in zip(names, mean, sd, draw_mean, draw_sd)
        },
        convergence=dict(
            description="worst case over 64 evenly spaced offsets and the ten listed columns, systematic draw against the whole weighted chain: mean shift in chain standard deviations, fractional standard-deviation change, correlation-coefficient change",
            rows=table,
        ),
    )
    (base / "mcmillan-manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("wrote", n, "draws; offset", offset, "; sha256", manifest["sha256"])


main()
