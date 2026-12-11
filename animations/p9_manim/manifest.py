"""The film's running order, read from ``animations/manifest.yaml``.

Pure data (no manim import): the assembler uses it to build the render list and
the framing scenes use it to draw the film's own structure (which papers belong
to which act, and in what order).
"""
import json
import os

import yaml

from . import content, ledger

_HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
COMPANIONS = "scenes/companions.py"
# Written by the assembler once every clip is rendered and measured.
CHAPTER_TIMES = os.path.join(_HERE, "out", "chapters.json")
_CACHE = {}


def groups():
    """The manifest as written: ``{group name: [entries]}`` in film order."""
    if "groups" not in _CACHE:
        with open(os.path.join(_HERE, "manifest.yaml")) as fh:
            _CACHE["groups"] = yaml.safe_load(fh)
    return _CACHE["groups"]


def crate_of(entry):
    """The crate a paper scene reproduces, or None for any other scene."""
    if "/papers/" not in entry.get("file", ""):
        return None
    return os.path.basename(os.path.dirname(entry["file"])).replace("_", "-")


def acts():
    """Every act in order: its marker fields (``act``, ``title``, ``question``,
    ``leaves``, optional ``trend``) plus ``papers``, the ledger entries of the
    papers it contains in playing order."""
    if "acts" not in _CACHE:
        out = []
        for e in groups()["papers"]:
            if "act" in e:
                out.append({**e, "papers": []})
                continue
            crate = crate_of(e)
            if crate is None:
                continue
            if not out:
                raise ValueError(f"manifest: {e['scene']} comes before the first act marker")
            out[-1]["papers"].append(ledger.entry(crate))
        _CACHE["acts"] = out
    return _CACHE["acts"]


def act(key):
    for a in acts():
        if a["act"] == key:
            return a
    raise KeyError(f"manifest has no act {key!r}")


def _scene(file, scene):
    return {"file": file, "scene": scene}


def running_order():
    """Every scene the film plays, in order, with the generated companions in
    place: a preface scene is followed by its key learning, a paper by its claim
    and contribution beats, and an act by its card and recap."""
    out = []
    learnt = set()
    open_act = None

    def close_act():
        if open_act is None:
            return
        out.append(_scene(COMPANIONS, "ActRecap_" + open_act["act"]))
        if open_act.get("trend"):
            out.append(dict(open_act["trend"]))

    for group in groups().values():
        for e in group or []:
            if "act" in e:
                close_act()
                open_act = e
                out.append(_scene(COMPANIONS, "ActCard_" + e["act"]))
                continue
            crate = crate_of(e)
            if crate is not None:
                tag = crate.replace("-", "_")
                out.append(_scene(COMPANIONS, "Claim_" + tag))
                out.append(_scene(e["file"], e["scene"]))
                out.append(_scene(COMPANIONS, "Adds_" + tag))
                continue
            if open_act is not None and group is not groups()["papers"]:
                close_act()
                open_act = None
            out.append({k: e[k] for k in ("file", "scene", "timeline") if k in e})
            if e["scene"] in content.PREFACE_LEARNING:
                learnt.add(e["scene"])
                out.append(_scene(COMPANIONS, "Learn_" + e["scene"]))
    close_act()

    orphans = sorted(set(content.PREFACE_LEARNING) - learnt)
    if orphans:
        raise ValueError(f"content.PREFACE_LEARNING names scenes the manifest does not play: {orphans}")
    names = [(s["file"], s["scene"]) for s in out]
    dupes = sorted({n[1] for n in names if names.count(n) > 1})
    if dupes:
        raise ValueError(f"manifest plays these scenes more than once: {dupes}")
    return out


def chapters():
    """Where a viewer can jump in, in film order: ``[{title, scene, shortcut}]``.
    A chapter opens at every scene the manifest gives a ``chapter`` title and
    at every act card; ``shortcut`` is what the jump is for on the ones the
    Chapters scene recommends, and empty on the rest."""
    out = []
    for group in groups().values():
        for e in group or []:
            if "act" in e:
                out.append({"title": f"Act {e['act']} · {e['title']}",
                            "scene": "ActCard_" + e["act"],
                            "shortcut": e.get("shortcut", "")})
            elif "chapter" in e:
                out.append({"title": e["chapter"], "scene": e["scene"],
                            "shortcut": e.get("shortcut", "")})
    return out


def clock(seconds):
    """A film timestamp as a viewer types it into a player: ``h:mm:ss``."""
    s = int(seconds)
    return f"{s // 3600}:{s // 60 % 60:02d}:{s % 60:02d}"


def chapter_starts():
    """``{scene: seconds into the film}`` for every chapter, as the assembler
    last measured them, or ``{}`` before the first full build."""
    if not os.path.exists(CHAPTER_TIMES):
        return {}
    with open(CHAPTER_TIMES) as fh:
        return json.load(fh)["starts"]
