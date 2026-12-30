"""The score, arranged against the film's running order.

The film is cut into sections: the preface, one per act, and the finale. Each
section has its own tempo, key and drum feel and runs on a fixed bar grid from
its first frame, so an act opens exactly on a downbeat. Inside a section the
arrangement follows the picture, a bar at a time: a claim card thins the music
to pad and arpeggio, the paper's own scene brings in drums, bass and a lead,
and the contribution card settles it again. Every paper draws its own chord
progression, key offset, arpeggio and melody from a generator seeded by its
name, so the score is the same on every build and no two papers sound alike.

One four-note figure recurs on bells at every act card and learning card:
tonic, fifth, seventh, ninth. The ninth is the joke.
"""
import math
import zlib
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from . import synth
from .synth import SR, samples

MINOR = (0, 2, 3, 5, 7, 8, 10)
DORIAN = (0, 2, 3, 5, 7, 9, 10)
MAJOR = (0, 2, 4, 5, 7, 9, 11)
MINOR_PROGRESSIONS = ((0, 5, 2, 6), (0, 3, 5, 4), (0, 6, 5, 6), (5, 6, 0, 0),
                      (0, 0, 5, 6), (0, 2, 6, 3), (3, 5, 0, 6), (0, 5, 3, 4))
MAJOR_PROGRESSIONS = ((0, 4, 5, 3), (5, 3, 0, 4), (0, 3, 5, 4), (3, 4, 5, 5))
NINE = (0, 7, 10, 14)  # tonic, fifth, seventh, ninth
TAIL = 3.0  # seconds a section may ring on into the next

# 16 steps to the bar. kick, snare, clap, closed hat, open hat.
DRUMS = {
    "four": ((0, 4, 8, 12), (), (4, 12), (0, 2, 4, 6, 8, 10, 12, 14), (2, 6, 10, 14)),
    "drive": ((0, 4, 8, 12), (4, 12), (), tuple(range(16)), (14,)),
    "break": ((0, 6, 10), (4, 12), (), (0, 2, 4, 6, 8, 10, 12, 14), (14,)),
    "half": ((0, 10), (8,), (), (0, 2, 4, 6, 8, 10, 12, 14), ()),
    "soft": ((0, 8), (), (12,), (2, 6, 10, 14), ()),
    "shuffle": ((0, 7, 10), (4, 12), (), (0, 3, 4, 7, 8, 11, 12, 15), (6,)),
}
BASS = {
    "eighths": tuple((s, 2, 12 if s == 14 else 0) for s in range(0, 16, 2)),
    "offbeat": ((2, 2, 0), (6, 2, 0), (10, 2, 0), (14, 2, 12)),
    "synco": ((0, 3, 0), (3, 3, 0), (6, 2, 12), (8, 3, 0), (11, 3, 0), (14, 2, 7)),
    "long": ((0, 12, 0), (12, 4, 7)),
}
ARPS = ((0, 1, 2, 3, 4, 3, 2, 1, 0, 1, 2, 3, 4, 5, 4, 2),
        (0, 2, 4, 2, 1, 3, 5, 3, 0, 2, 4, 2, 3, 4, 5, 4),
        (4, 2, 1, 0, 4, 2, 1, 0, 5, 3, 2, 1, 5, 4, 3, 2),
        (0, None, 2, 3, None, 4, 2, None, 0, None, 3, 4, None, 5, 4, 2),
        (0, 4, 2, 4, 1, 4, 2, 4, 0, 5, 3, 5, 2, 5, 3, 5))

# How loud each layer plays under each kind of scene.
LAYERS = {
    "card":    dict(pad=1.0, bell=1.0),
    "hook":    dict(pad=1.0, bell=1.0, arp=0.6, hats=0.4),
    "claim":   dict(pad=0.9, arp=0.6, hats=0.5),
    "scene":   dict(kick=1.0, snare=1.0, hats=1.0, bass=1.0, arp=1.0, pad=0.7, lead=1.0),
    "adds":    dict(kick=1.0, hats=0.7, bass=1.0, arp=0.5, pad=0.9, bell=0.6),
    "learn":   dict(pad=1.0, bell=1.0),
    "recap":   dict(kick=0.6, hats=0.4, bass=0.6, pad=1.0, bell=0.8),
    "credits": dict(kick=1.0, snare=1.0, hats=1.0, bass=1.0, arp=1.0, pad=1.0, lead=1.0, bell=1.0),
}
PREFIX_ROLES = (("Claim_", "claim"), ("Adds_", "adds"), ("Learn_", "learn"),
                ("ActCard_", "card"), ("ActRecap_", "recap"))
NAMED_ROLES = {"P00Hook": "hook", "Credits": "credits"}


@dataclass(frozen=True)
class Style:
    bpm: float
    root: int  # tonic as a MIDI note, in the bass octave
    scale: tuple
    drums: tuple
    bass: tuple
    arp_step: int  # 1 plays sixteenths, 2 plays eighths
    swing: float = 0.0
    soft: bool = False


STYLES = {
    "preface": Style(100, 38, DORIAN, ("soft", "half"), ("long", "eighths"), 2, soft=True),
    "I": Style(112, 33, MINOR, ("drive", "break"), ("eighths", "synco"), 1),
    "II": Style(120, 42, MINOR, ("four", "drive"), ("offbeat", "eighths"), 1),
    "III": Style(96, 36, MINOR, ("half", "break"), ("long", "synco"), 2),
    "IV": Style(124, 40, MINOR, ("four", "four", "drive"), ("offbeat", "synco"), 1),
    "V": Style(108, 43, DORIAN, ("shuffle", "break"), ("synco", "eighths"), 1, swing=0.18),
    "finale": Style(116, 38, MAJOR, ("drive", "four"), ("eighths", "offbeat"), 1),
}


def role_of(scene):
    if scene in NAMED_ROLES:
        return NAMED_ROLES[scene]
    for prefix, role in PREFIX_ROLES:
        if scene.startswith(prefix):
            return role
    return "scene"


def sections(timeline, finale_first):
    """Cut ``timeline`` (a list of ``(scene, start, duration)``) into
    ``(style name, start, [(scene, start within section, duration)])``. A new
    section opens at every act card and at ``finale_first``."""
    out = []
    for scene, start, dur in timeline:
        if scene.startswith("ActCard_"):
            out.append((scene[len("ActCard_"):], start, []))
        elif scene == finale_first:
            out.append(("finale", start, []))
        elif not out:
            out.append(("preface", start, []))
        out[-1][2].append((scene, start - out[-1][1], dur))
    unknown = [name for name, _, _ in out if name not in STYLES]
    if unknown:
        raise ValueError(f"no score style for sections {unknown}; add them to score.STYLES")
    return out


def _units(scenes):
    """The unit each scene belongs to: a paper's claim, scene and contribution
    share one, as do a preface scene and its learning card."""
    out, paper = [], None
    for scene, _, _ in scenes:
        role = role_of(scene)
        if role == "claim":
            paper = scene[len("Claim_"):]
            out.append(paper)
        elif role == "adds":
            out.append(scene[len("Adds_"):])
            paper = None
        elif role == "learn":
            out.append(scene[len("Learn_"):])
        elif role == "scene" and paper is not None:
            out.append(paper)
        else:
            out.append(scene)
    return out


def _rng(*key):
    return np.random.default_rng(zlib.crc32("/".join(map(str, key)).encode()))


def _motif(rng):
    """A two-bar melody: ``(step, length in steps, index into the pentatonic)``."""
    notes, step, idx = [], 0, int(rng.choice([2, 3, 4]))
    while step < 32:
        length = int(rng.choice([2, 2, 3, 4, 4, 6]))
        if rng.random() > 0.2:
            notes.append((step, min(length, 32 - step), idx))
            idx = int(np.clip(idx + rng.choice([-2, -1, -1, 1, 1, 2]), 0, 9))
        step += length
    return notes


@lru_cache(maxsize=None)
def _palette(section, unit):
    """What one unit plays: progression, key, drum pattern, bass line, arpeggio
    and melody, drawn from a generator seeded by the unit's name."""
    style = STYLES[section]
    rng = _rng(section, unit)
    progressions = MAJOR_PROGRESSIONS if style.scale is MAJOR else MINOR_PROGRESSIONS
    progression = progressions[int(rng.integers(len(progressions)))]
    key = style.root + int(rng.choice([0, 0, 0, 3, 5, -2, -4]))
    drums = DRUMS[style.drums[int(rng.integers(len(style.drums)))]]
    bassline = BASS[style.bass[int(rng.integers(len(style.bass)))]]
    return progression, key, drums, bassline, ARPS[int(rng.integers(len(ARPS)))], _motif(rng)


def _put(buf, t, x, gain=1.0, pan=0.0):
    i = samples(t)
    if i < 0:
        x, i = x[-i:], 0
    x = x[:max(0, len(buf) - i)]
    if not len(x):
        return
    if buf.ndim == 1 or x.ndim == 2:
        buf[i:i + len(x)] += gain * x
    else:
        buf[i:i + len(x), 0] += gain * math.sqrt(0.5 * (1 - pan)) * x
        buf[i:i + len(x), 1] += gain * math.sqrt(0.5 * (1 + pan)) * x


def _pump(n, kick_times, depth=0.55):
    """Gain that dips on every kick and recovers: the bass and pad breathe
    around the drum."""
    m = samples(0.5)
    t = np.arange(m) / SR
    shape = (1 - depth * np.exp(-t / 0.13) * np.minimum(t / 0.004, 1)).astype(np.float32)
    gain = np.ones(n, dtype=np.float32)
    for kt in kick_times:
        seg = gain[samples(kt):samples(kt) + m]
        np.minimum(seg, shape[:len(seg)], out=seg)
    return gain


def render_section(name, scenes):
    """Stereo float32 for one section, ``TAIL`` seconds longer than its scenes."""
    style = STYLES[name]
    total = scenes[-1][1] + scenes[-1][2]
    bar = 240.0 / style.bpm
    step = bar / 16
    n = samples(total + TAIL)
    kicks = np.zeros(n, dtype=np.float32)
    bass = np.zeros(n, dtype=np.float32)
    perc, pad, arp, lead, fx = (np.zeros((n, 2), dtype=np.float32) for _ in range(5))
    kick_times = []

    # Which scene each bar belongs to: the one playing at the bar's midpoint,
    # so a cut lands on the nearest bar line.
    units = _units(scenes)
    starts = [s for _, s, _ in scenes]
    nbars = int(math.ceil(total / bar))
    owner = [max(0, int(np.searchsorted(starts, (b + 0.5) * bar, side="right")) - 1)
             for b in range(nbars)]
    for _, start, _ in scenes[1:]:
        _put(fx, start - 0.35, synth.whoosh(), 0.8)

    def at(b, s):
        swing = style.swing * step if s % 2 else 0.0
        return b * bar + s * step + swing

    u = v = 0  # bars into the unit, bars into the scene
    for b in range(nbars):
        k = owner[b]
        role = role_of(scenes[k][0])
        layers = LAYERS[role]
        new_scene = b == 0 or owner[b - 1] != k
        u = 0 if b == 0 or units[owner[b - 1]] != units[k] else u + 1
        v = 0 if new_scene else v + 1
        next_role = role_of(scenes[owner[b + 1]][0]) if b + 1 < nbars else None
        progression, key, drums, bassline, arp_pattern, motif = _palette(name, units[k])
        degree = progression[u % len(progression)]

        def tone(i, degree=degree, key=key):
            idx = degree + i
            return key + 12 * (idx // 7) + style.scale[idx % 7]

        chord = [tone(0), tone(2), tone(4), tone(6)]
        intro = role == "scene" and v < 2
        last_of_scene = next_role is not None and owner[b + 1] != k

        if b == 0 or (new_scene and role in ("card", "credits")):
            _put(fx, b * bar, synth.impact(), 0.9)
        if new_scene and role == "scene":
            _put(perc, b * bar, synth.hat(True), 0.5, 0.2)
        if last_of_scene and next_role == "scene":
            _put(fx, b * bar, synth.riser(samples(bar), b % 4), 1.0)

        if "kick" in layers:
            for s in drums[0]:
                if last_of_scene and role == "scene" and s >= 8:
                    continue
                kick_times.append(at(b, s))
                _put(kicks, at(b, s), synth.kick(style.soft), layers["kick"])
        if "snare" in layers and not intro:
            for s in drums[1]:
                _put(perc, at(b, s), synth.snare(), 0.6 * layers["snare"])
            for s in drums[2]:
                _put(perc, at(b, s), synth.clap(), 0.7 * layers["snare"], -0.1)
            if last_of_scene:
                for s in range(8, 16):
                    _put(perc, at(b, s), synth.snare(), 0.25 + 0.04 * (s - 8))
        if "hats" in layers:
            for s in drums[3]:
                accent = 0.32 if s % 4 == 2 else 0.2
                _put(perc, at(b, s), synth.hat(False, s % 3), accent * layers["hats"], 0.25)
            for s in drums[4]:
                if role in ("scene", "credits"):
                    _put(perc, at(b, s), synth.hat(True), 0.22 * layers["hats"], -0.25)
        if "bass" in layers:
            low = tone(0)
            while low > key + 7:
                low -= 12
            pattern = BASS["long"] if role == "recap" else bassline
            for s, length, lift in pattern:
                _put(bass, at(b, s), synth.bass(low + lift, samples(length * step * 0.92)),
                     0.5 * layers["bass"])
        if "pad" in layers:
            voicing = tuple(sorted(m + 12 if m + 12 <= key + 31 else m for m in chord))
            _put(pad, b * bar, synth.pad(voicing, samples(bar * 1.08), u % 3), layers["pad"])
        if "arp" in layers:
            tones = [m + 24 for m in chord] + [chord[0] + 36, chord[1] + 36]
            bright = 1.0 if role in ("scene", "credits") else 0.35
            for s in range(0, 16, style.arp_step):
                pick = arp_pattern[s]
                if pick is None:
                    continue
                length = samples(step * style.arp_step * 1.8)
                _put(arp, at(b, s), synth.pluck(tones[pick], length, bright),
                     0.55 * layers["arp"], 0.6 * (-1) ** (s // style.arp_step))
        if "lead" in layers and not intro and (v % 8 >= 4 or name == "finale"):
            penta = (0, 2, 4, 7, 9) if style.scale is MAJOR else (0, 3, 5, 7, 10)
            for s, length, idx in motif:
                if s // 16 != v % 2:
                    continue
                note = key + 36 + 12 * (idx // 5) + penta[idx % 5]
                _put(lead, at(b, s % 16), synth.lead(note, samples(length * step * 0.95)),
                     0.55 * layers["lead"], 0.1)
        if "bell" in layers:
            if u == 0 and role in ("card", "hook", "learn", "credits"):
                for beat, interval in enumerate(NINE):
                    _put(fx, b * bar + beat * bar / 4,
                         synth.bell(key + 36 + interval, samples(2.5)), 0.9 * layers["bell"],
                         -0.3 + 0.2 * beat)
            elif u % 2 == 0:
                _put(fx, b * bar, synth.bell(chord[2] + 36, samples(2.5)),
                     0.6 * layers["bell"], 0.3)

    beat = 60.0 / style.bpm
    pump = _pump(n, kick_times)
    arp = synth.echo(arp, 0.75 * beat, 0.4)
    lead = synth.echo(lead, 0.75 * beat, 0.35, taps=3)
    fx = synth.echo(fx, beat, 0.3, taps=3)
    send = 0.22 * arp + 0.4 * lead + 0.3 * fx + 0.25 * pad + 0.2 * perc
    mix = (pad + arp) * pump[:, None] + 1.4 * lead + 0.65 * fx + 1.6 * perc
    mix += 0.28 * synth.reverb(send)
    mono = kicks + synth.highpass(bass, 30) * pump
    mix += 0.5 * mono[:, None]
    del pad, arp, lead, fx, perc, send

    fade = samples(1.2)
    end = samples(total)
    mix[end - fade:end] *= np.linspace(1, 0.25, fade, dtype=np.float32)[:, None]
    mix[end:] *= 0.25 * np.linspace(1, 0, n - end, dtype=np.float32)[:, None]
    return mix
