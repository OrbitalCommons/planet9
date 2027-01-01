"""Plot two Rust archives; input arguments: old.json, corrected.json, output.svg."""

import json
from pathlib import Path
import sys
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

bg, fg, muted = "#1a1b26", "#c0caf5", "#565f89"
plt.rcParams.update(
    {
        "figure.facecolor": bg,
        "axes.facecolor": bg,
        "savefig.facecolor": bg,
        "text.color": fg,
        "axes.labelcolor": fg,
        "xtick.color": fg,
        "ytick.color": fg,
        "axes.edgecolor": muted,
        "grid.color": muted,
        "font.size": 11,
    }
)
fig, axs = plt.subplots(2, 1, figsize=(9, 6), sharex=True, layout="constrained")
for path, label, color in [
    (sys.argv[1], "Superseded barycentric input", "#f7768e"),
    (sys.argv[2], "Corrected heliocentric input", "#7aa2f7"),
]:
    h = json.loads(Path(path).read_text())["result"]
    t = np.asarray(h["t_yr"]) / 1e6
    axs[0].plot(t, np.degrees(h["i"]), color=color, label=label)
    axs[1].plot(t, h["a"], color=color)
for ax in axs:
    ax.grid(alpha=0.3)
axs[0].set_ylabel("Ecliptic inclination (degrees)")
axs[1].set_ylabel("Barycentric semimajor axis (AU)")
axs[1].set_xlabel("Time from assumed J2000 start (Myr)")
axs[0].legend(facecolor=bg, edgecolor=muted)
fig.suptitle("2016 SD106: one nominal orbit, four giant planets, 180-day steps")
fig.savefig(sys.argv[3], transparent=False)

# Keep an explicit opaque SVG backdrop, including when viewed on a light page.
svg_path = Path(sys.argv[3])
svg = svg_path.read_text()
start = svg.index(">", svg.index("<svg")) + 1
svg = svg[:start] + '<rect width="100%" height="100%" fill="#1a1b26"/>' + svg[start:]
svg_path.write_text("\n".join(line.rstrip() for line in svg.splitlines()) + "\n")
if len(sys.argv) > 4:
    fig.savefig(sys.argv[4], transparent=False)
