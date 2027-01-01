"""Instruments and effects for the score, in plain numpy.

Every voice returns a mono float32 array at ``SR``. Oscillators read
band-limited wavetables, so a high note does not alias. Notes are cached by
pitch and length: a score repeats the same few hundred notes thousands of times.
"""
from functools import lru_cache

import numpy as np
from scipy.signal import butter, oaconvolve, sosfilt

SR = 44100
_TABLE = 2048
_F0 = 27.5  # lowest table covers 27.5-55 Hz, each next one an octave higher


def hz(midi):
    return 440.0 * 2.0 ** ((midi - 69) / 12.0)


def samples(seconds):
    return int(round(seconds * SR))


@lru_cache(maxsize=None)
def _saw_table(octave):
    """One cycle of a sawtooth holding only the harmonics that stay under
    Nyquist for the highest pitch in this octave band."""
    top = _F0 * 2.0 ** (octave + 1)
    x = np.arange(_TABLE) / _TABLE
    table = np.zeros(_TABLE)
    for h in range(1, max(1, int(SR / 2 / top)) + 1):
        table += np.sin(2 * np.pi * h * x) / h
    return (table * 2 / np.pi).astype(np.float32)


def _read(table, phase):
    pos = (phase % 1.0) * _TABLE
    i = pos.astype(np.int64)
    frac = (pos - i).astype(np.float32)
    return table[i % _TABLE] * (1 - frac) + table[(i + 1) % _TABLE] * frac


def _phase(freq, n, start=0.0):
    if np.isscalar(freq):
        return start + np.arange(n) * (freq / SR)
    return start + np.cumsum(freq) / SR


def saw(freq, n, start=0.0):
    top = freq if np.isscalar(freq) else float(np.max(freq))
    octave = max(0, int(np.floor(np.log2(max(top, _F0) / _F0))))
    return _read(_saw_table(octave), _phase(freq, n, start))


def square(freq, n, start=0.0):
    return saw(freq, n, start) - saw(freq, n, start + 0.5)


def sine(freq, n, start=0.0):
    return np.sin(2 * np.pi * _phase(freq, n, start)).astype(np.float32)


@lru_cache(maxsize=None)
def _lowpass(cutoff, order=2):
    return butter(order, min(cutoff, SR * 0.45), btype="low", fs=SR, output="sos")


@lru_cache(maxsize=None)
def _highpass(cutoff, order=2):
    return butter(order, cutoff, btype="high", fs=SR, output="sos")


def lowpass(x, cutoff, order=2):
    return sosfilt(_lowpass(cutoff, order), x, axis=0).astype(np.float32)


def highpass(x, cutoff, order=2):
    return sosfilt(_highpass(cutoff, order), x, axis=0).astype(np.float32)


def swept(x, low, high, env):
    """A filter that opens with ``env`` (0..1): a crossfade between a dark and
    a bright copy, which is close enough to a moving cutoff for short notes."""
    dark, bright = lowpass(x, low), lowpass(x, high)
    return dark + env * (bright - dark)


def decay(n, tau):
    return np.exp(-np.arange(n) / (tau * SR)).astype(np.float32)


def envelope(n, attack, release):
    """Linear attack, hold, linear release, over ``n`` samples."""
    env = np.ones(n, dtype=np.float32)
    a, r = min(samples(attack), n // 2), min(samples(release), n // 2)
    if a:
        env[:a] = np.linspace(0, 1, a, dtype=np.float32)
    if r:
        env[-r:] *= np.linspace(1, 0, r, dtype=np.float32)
    return env


def _noise(n, seed):
    return np.random.default_rng(seed).uniform(-1, 1, n).astype(np.float32)


# --- drums ---------------------------------------------------------------------

@lru_cache(maxsize=None)
def kick(soft=False):
    n = samples(0.42)
    t = np.arange(n) / SR
    pitch = 44 + (130 if soft else 190) * np.exp(-t / 0.028)
    body = sine(pitch, n) * decay(n, 0.16 if soft else 0.13)
    click = highpass(_noise(n, 1), 3000) * decay(n, 0.004) * (0.15 if soft else 0.4)
    return np.tanh(1.6 * (body + click)).astype(np.float32)


@lru_cache(maxsize=None)
def snare():
    n = samples(0.3)
    tone = sine(185.0, n) * decay(n, 0.05)
    rattle = highpass(_noise(n, 2), 1200) * decay(n, 0.085)
    return (0.5 * tone + 0.8 * rattle).astype(np.float32)


@lru_cache(maxsize=None)
def clap():
    n = samples(0.35)
    burst = np.zeros(n, dtype=np.float32)
    for k, start in enumerate((0.0, 0.011, 0.023)):
        i = samples(start)
        burst[i:] += decay(n - i, 0.012 if k < 2 else 0.09)
    return (lowpass(highpass(_noise(n, 3), 900), 6000) * burst * 0.7).astype(np.float32)


@lru_cache(maxsize=None)
def hat(open_=False, variant=0):
    n = samples(0.32 if open_ else 0.08)
    ring = sum(square(f, n) for f in (5237.0, 6841.0, 8123.0, 9469.0)) * 0.12
    out = highpass(_noise(n, 10 + variant) * 0.7 + ring, 7000)
    return (out * decay(n, 0.09 if open_ else 0.018)).astype(np.float32)


# --- pitched voices ------------------------------------------------------------

@lru_cache(maxsize=4096)
def bass(midi, n):
    f = hz(midi)
    raw = 0.7 * saw(f, n) + 0.4 * square(f * 1.003, n) + 0.8 * sine(f / 2 if midi > 40 else f, n)
    out = swept(raw, 220, 1500, decay(n, 0.11))
    return (out * envelope(n, 0.004, 0.03)).astype(np.float32)


@lru_cache(maxsize=4096)
def pluck(midi, n, bright=1.0):
    f = hz(midi)
    raw = saw(f, n) + 0.6 * square(f * 1.006, n) + 0.5 * saw(f * 0.994, n, 0.3)
    out = swept(raw, 700, 2500 + 4500 * bright, decay(n, 0.07))
    return (0.4 * out * decay(n, 0.22) * envelope(n, 0.002, 0.02)).astype(np.float32)


@lru_cache(maxsize=4096)
def lead(midi, n):
    f = hz(midi)
    t = np.arange(n) / SR
    wobble = f * (1 + 0.006 * np.sin(2 * np.pi * 5.3 * t) * np.minimum(t / 0.25, 1.0))
    raw = square(wobble, n) + 0.6 * saw(wobble * 1.004, n) + 0.3 * sine(wobble * 2, n)
    out = lowpass(raw, 3600)
    return (0.32 * out * envelope(n, 0.012, 0.06)).astype(np.float32)


@lru_cache(maxsize=4096)
def bell(midi, n):
    f = hz(midi)
    t = np.arange(n) / SR
    mod = np.sin(2 * np.pi * f * 3.5 * t) * 2.2 * np.exp(-t / 0.35)
    out = np.sin(2 * np.pi * f * t + mod) * np.exp(-t / 0.9)
    return (0.3 * out * envelope(n, 0.002, 0.05)).astype(np.float32)


@lru_cache(maxsize=1024)
def pad(midis, n, seed=0):
    """A chord on detuned saws; returns stereo ``(n, 2)``, the two sides
    detuned differently so the chord sits wide."""
    rng = np.random.default_rng(seed)
    out = np.zeros((n, 2), dtype=np.float32)
    for m in midis:
        for side in (0, 1):
            for cents in (-11, -4, 3, 9):
                f = hz(m + (cents + rng.uniform(-2, 2)) / 100.0)
                out[:, side] += saw(f, n, rng.uniform())
    out = lowpass(out, 1700)
    env = envelope(n, 0.35, 0.5)[:, None]
    return (out * env * 0.24 / len(midis)).astype(np.float32)


# --- effects -------------------------------------------------------------------

@lru_cache(maxsize=64)
def riser(n, seed=0):
    """Noise that brightens and swells into the downbeat it ends on."""
    x = _noise(n, 20 + seed)
    ramp = np.linspace(0, 1, n, dtype=np.float32)
    lo, mid, hi = lowpass(x, 500), lowpass(x, 2500), highpass(x, 5000)
    sweep = lo * (1 - ramp) + mid * np.sin(np.pi * ramp) + hi * ramp ** 2
    return (0.35 * sweep * ramp ** 2).astype(np.float32)


@lru_cache(maxsize=None)
def impact():
    n = samples(2.6)
    t = np.arange(n) / SR
    boom = sine(38 + 70 * np.exp(-t / 0.06), n) * decay(n, 0.7)
    crash = lowpass(_noise(n, 30), 5000) * decay(n, 0.5) * 0.5
    return np.tanh(1.4 * (boom + crash)).astype(np.float32)


@lru_cache(maxsize=None)
def whoosh():
    n = samples(0.7)
    shape = np.sin(np.pi * np.linspace(0, 1, n, dtype=np.float32)) ** 2
    return (0.25 * highpass(lowpass(_noise(n, 40), 4000), 600) * shape).astype(np.float32)


def echo(x, delay_seconds, feedback=0.42, taps=5):
    """Ping-pong feedback delay on a stereo buffer."""
    out = x.copy()
    d = samples(delay_seconds)
    for k in range(1, taps + 1):
        if k * d >= len(x):
            break
        src = x[:-k * d]
        src = src[:, ::-1] if k % 2 else src
        out[k * d:] += src * feedback ** k
    return out


@lru_cache(maxsize=None)
def _room(seconds=2.4):
    n = samples(seconds)
    rng = np.random.default_rng(50)
    ir = rng.normal(0, 1, (n, 2)).astype(np.float32) * decay(n, seconds / 5)[:, None]
    ir[:samples(0.012)] = 0
    ir = highpass(lowpass(ir, 6000), 250)
    return ir / np.sqrt(np.sum(ir ** 2, axis=0))


def reverb(x):
    """The wet signal only, same length as ``x``."""
    ir = _room()
    wet = np.stack([oaconvolve(x[:, c], ir[:, c])[:len(x)] for c in (0, 1)], axis=1)
    return wet.astype(np.float32)
