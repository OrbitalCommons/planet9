"""Load data computed by the Rust crates.

The film is data-driven: physics numbers come from the workspace, not from
hand-tuned constants in Python. Almost everything is read from
``animations/data/anim.json`` (``cargo run --release -p p9-anim-data``); the
space-telescope finale reads ``figures/space_strategy.json``.

Every loader fails loudly. A missing file or key is a build error to fix, never
a blank frame to render around.
"""
import json
import os

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(os.path.dirname(_HERE))


def repo_path(*parts):
    return os.path.join(_REPO, *parts)


def load_json(rel_path, regenerate):
    """Load a JSON file relative to the repo root. ``regenerate`` is the command
    that writes it, quoted in the error when the file is absent."""
    p = repo_path(*rel_path.split("/"))
    if not os.path.exists(p):
        raise FileNotFoundError(f"{rel_path} is missing; regenerate it with `{regenerate}`")
    with open(p) as fh:
        return json.load(fh)


def space_strategy():
    """Where a small space telescope should image (zones, tiles, frontier,
    calendar)."""
    return load_json("figures/space_strategy.json", "cargo run --release -p p9-space-strategy")


_ANIM_CACHE = {}


def anim():
    """Everything ``p9-anim-data`` computed from the reproduction crates."""
    if "d" not in _ANIM_CACHE:
        _ANIM_CACHE["d"] = load_json("animations/data/anim.json",
                                     "cargo run --release -p p9-anim-data")
    return _ANIM_CACHE["d"]


def section(name):
    """One named top-level section of the anim dataset."""
    d = anim()
    if name not in d:
        raise KeyError(f"anim.json has no section {name!r}; is it stale? "
                       "Regenerate with `cargo run --release -p p9-anim-data`")
    return d[name]


def paper(crate):
    """One paper's export, ``anim.json -> papers -> <crate>``."""
    papers = section("papers")
    if crate not in papers:
        raise KeyError(f"anim.json has no export for {crate}")
    return papers[crate]


def solar_system():
    """Real solar-system reference scales (bodies with a/e/q/Q/period/speed,
    plus reference magnitudes, temperatures, and survey depths)."""
    return section("solar_system")


def body(name):
    """One solar-system body's real parameters, by name prefix."""
    for b in section("solar_system")["bodies"]:
        if b["name"].startswith(name):
            return b
    raise KeyError(f"no solar-system body named {name!r} in anim.json")
