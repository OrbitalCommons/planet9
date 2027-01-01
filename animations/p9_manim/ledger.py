"""The publication ledger: one dated entry per reproduced paper, and the state
of the field that each entry changes.

Entries live one-per-file in ``animations/ledger/<crate>.yaml`` so a paper's
scene, data export and ledger entry can be edited independently. The ledger
orders the papers in time and replays them to answer, for any paper, "what did
the field know the day before this appeared?" -- the *before* half of every
contribution beat.

Entry schema (YAML)::

    crate: p9-2021-ztf
    cite: Brown & Batygin (2022)
    arxiv: "2110.13117"
    date: "2021-10"            # arXiv posting month
    kind: search               # see KINDS
    headline: First big bite out of the search
    claim: one sentence -- what the paper sets out to show
    adds: one or two sentences -- what the field knew after it that it did
          not know before
    track: excluded            # clustering | orbit | excluded | sample | none
    excluded:   {label: ZTF, cumulative: "@combined_after"}
    clustering: {sigma: 3.8, stance: pro, label: BB16}
    orbit:      {mass: 6.2, a: 380, e: 0.30, i: 16}
    sample:     {n: 14, what: "ETNOs with a > 250 AU"}
    result:     {label: excluded fraction, key: ztf, fmt: pct1, published: 0.564}

Any numeric field may be written ``"@key"``: it is then read from the Rust
export ``anim.json -> papers -> <crate> -> key`` so the film draws what the
reproduction crate computed.
"""
import glob
import os

import yaml

from . import dataio
from . import theme as T

KINDS = {
    "evidence": ("EVIDENCE", T.GREEN),
    "discovery": ("DISCOVERY", T.GREEN),
    "critique": ("CRITIQUE", T.RED),
    "dynamics": ("DYNAMICS", T.BLUE),
    "indirect": ("INDIRECT SIGNATURE", T.ORANGE),
    "search": ("SEARCH", T.PURPLE),
    "forecast": ("FORECAST", T.TEAL),
    "alternative": ("ALTERNATIVE", "#ff9e64"),
    "physical": ("PHYSICAL MODEL", "#e0af68"),
    "review": ("SYNTHESIS", T.FG),
}

TRACKS = ("clustering", "orbit", "excluded", "sample")

_LEDGER_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ledger")
_CACHE = {}


def _month_index(date):
    """'2021-10' -> fractional year 2021.75 (mid-month)."""
    y, m = str(date).split("-")[:2]
    return int(y) + (int(m) - 0.5) / 12.0


def _resolve(crate, value):
    """Resolve an ``@key`` reference against the Rust export; pass numbers through.
    A key the export does not carry is an error."""
    if isinstance(value, str) and value.startswith("@"):
        export = dataio.paper(crate)
        if value[1:] not in export:
            raise KeyError(f"ledger/{crate}.yaml references {value} but the export has no such "
                           "key; if the key is new, regenerate anim.json with `make -C animations data`")
        return export[value[1:]]
    return value


def _resolve_payload(crate, payload):
    if not isinstance(payload, dict):
        return payload
    return {k: _resolve(crate, v) for k, v in payload.items()}


def entries():
    """Every ledger entry, oldest first (ties broken by crate name)."""
    if "entries" not in _CACHE:
        out = []
        for path in sorted(glob.glob(os.path.join(_LEDGER_DIR, "*.yaml"))):
            with open(path) as fh:
                e = yaml.safe_load(fh)
            e["t"] = _month_index(e["date"])
            for track in TRACKS:
                if track in e:
                    e[track] = _resolve_payload(e["crate"], e[track])
            if "result" in e:
                r = e["result"] = _resolve_payload(e["crate"], e["result"])
                r["reproduced"] = _resolve(e["crate"], "@" + r["key"]) if r.get("key") else None
            out.append(e)
        out.sort(key=lambda e: (e["t"], e["crate"]))
        _CACHE["entries"] = out
    return _CACHE["entries"]


def entry(crate):
    for e in entries():
        if e["crate"] == crate:
            return e
    raise KeyError(f"no ledger entry for {crate}")


def has(crate):
    return any(e["crate"] == crate for e in entries())


def earlier(crate, track=None):
    """Entries strictly before ``crate`` in ledger order, optionally only those
    carrying a payload on ``track``."""
    out = []
    for e in entries():
        if e["crate"] == crate:
            break
        if track is None or e.get(track):
            out.append(e)
    return out


def shown_before(crate, track=None):
    """Like :func:`earlier`, but only the entries the viewer has already seen:
    earlier by date *and* played earlier in the film (``manifest.yaml`` order).
    A gauge's "before" state must not quote a paper the film has not shown yet.
    For a crate the manifest does not play, this is :func:`earlier`."""
    from . import manifest  # manifest imports ledger

    order = {}
    for e in manifest.groups()["papers"]:
        c = manifest.crate_of(e)
        if c is not None:
            order.setdefault(c, len(order))
    prior = earlier(crate, track)
    if crate not in order:
        return prior
    return [e for e in prior if order.get(e["crate"], len(order)) < order[crate]]


def kind_label(e):
    return KINDS.get(e.get("kind"), ("PAPER", T.FG))


def span():
    """(first, last) fractional years covered by the ledger, padded to whole years."""
    ts = [e["t"] for e in entries()]
    return int(min(ts)), int(max(ts)) + 1


DEFAULT_TOLERANCE = 0.05
# A significance is compared absolutely: 3.95σ against a published 3.8σ is a match.
SIGMA_TOLERANCE = 0.2
PCT_FORMATS = ("pct0", "pct1", "pct2")


def agreement(e):
    """Return (ratio, within), or None for an uncompared result.

    Exported comparisons take precedence over absolute then relative tolerance.
    Bounds have a verdict but no ratio; context-only comparisons have neither.
    A zero published point can be compared absolutely but has no ratio.

    Without an explicit tolerance the format decides: a ``sigma`` result is
    compared absolutely (``SIGMA_TOLERANCE``), and a percentage above 50% is
    compared on its complement (1 - x), so that 95% against 99.9% is not called
    a 5% match; it is a factor of 50 in what is left over.
    """
    r = e.get("result") or {}
    if "comparison" in r:
        within = r["comparison"]["within"]
        if within is not None and not isinstance(within, bool):
            raise ValueError("comparison.within must be a boolean or null")
        return None if within is None else (None, within)
    if r.get("reproduced") is None or r.get("published") is None:
        return None
    reproduced, published = float(r["reproduced"]), float(r["published"])
    ratio = reproduced / published if published != 0 else None
    if "tolerance_absolute" in r:
        return ratio, abs(reproduced - published) <= float(r["tolerance_absolute"])
    fmt = r.get("fmt")
    if fmt == "sigma" and "tolerance" not in r:
        return ratio, abs(reproduced - published) <= SIGMA_TOLERANCE
    if ratio is None:
        return None
    tol = float(r.get("tolerance", DEFAULT_TOLERANCE))
    if fmt in PCT_FORMATS and 0.5 < published < 1.0:
        return ratio, abs((1.0 - reproduced) / (1.0 - published) - 1.0) <= tol
    return ratio, abs(ratio - 1.0) <= tol


def value_heading(e):
    """Heading over our number on a result card, following the verdict.

    "reproduced here" only when our number agrees with the paper's;
    "recomputed here" when we recomputed the paper's quantity and it differs;
    "computed here" when there is no like-for-like comparison (context only,
    calibrated, or no published number), where claiming a reproduction would
    be false.
    """
    agree = agreement(e)
    if agree is None:
        return "computed here"
    return "reproduced here" if agree[1] else "recomputed here"


def format_value(value, fmt):
    """Format a result number: pct0/pct1 (fractions -> percent), sigma, deg, au,
    mearth, mag, or a plain ``{:...}`` format spec."""
    if value is None:
        return None
    if fmt in ("pct0", "pct1", "pct2"):
        return f"{100.0 * value:.{fmt[-1]}f}%"
    if fmt == "sigma":
        return f"{value:.1f}σ"
    if fmt == "deg":
        return f"{value:.1f}°"
    if fmt == "au":
        return f"{value:.0f} AU"
    if fmt == "mearth":
        return f"{value:.1f} M⊕"
    if fmt == "mag":
        return f"V = {value:.1f}"
    if fmt and "{" in fmt:
        return fmt.format(value)
    return f"{value:.3g}"


MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
          "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]


def date_label(e):
    y, m = str(e["date"]).split("-")[:2]
    return f"{MONTHS[int(m) - 1]} {y}"
