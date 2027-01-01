#!/usr/bin/env python3
"""Give the assembled film a soundtrack: a synthesised score under a spoken narration.

Usage:
    python3 soundtrack.py [--quality l|m|h|k] [--voice NAME] [--jobs N] [--check] [--no-voice]

Run the assembler first: this reads the film it wrote and the per-scene clips
it rendered, so the sound is cut to exactly the frames in the picture. The
narration comes from narration/*.yaml and is spoken by a local speech model;
the score is arranged against the running order by p9_audio/score.py. The
result is animations/out/planet9_film_sound.mp4 (the picture is copied, not
re-encoded).

--check validates the narration files against the running order and stops.
A line that still overruns its scene when spoken fails the build.
"""
import argparse
import os
import subprocess
import sys
from multiprocessing import Pool

import numpy as np
from scipy.ndimage import maximum_filter1d
from scipy.signal import resample_poly

import assembler
from p9_audio import narration, score, synth
from p9_audio.synth import SR, samples
from p9_manim import manifest

VOICE_LEVEL = 0.15  # RMS of a spoken line in the mix
MUSIC_LEVEL = 0.42  # gain on the score when nobody is speaking
DUCK = 0.36  # further gain on the score under the narrator (about -9 dB)


def finale_first():
    """The scene that opens the finale: the first one after the papers group."""
    names = list(manifest.groups())
    return manifest.groups()[names[names.index("papers") + 1]][0]["scene"]


def voice_track(lines, n):
    """The narrator alone, mono at ``SR``: ``lines`` is ``[(start, audio at
    VOICE_SR)]``."""
    track = np.zeros(n, dtype=np.float32)
    for start, audio in lines:
        x = resample_poly(audio, SR, narration.VOICE_SR).astype(np.float32)
        x = synth.highpass(x, 70)
        loud = x[np.abs(x) > 0.02]
        x *= VOICE_LEVEL / max(1e-4, float(np.sqrt(np.mean(loud ** 2))) if len(loud) else 1.0)
        i = samples(start + narration.LEAD_IN)
        track[i:i + len(x)] += x[:n - i]
    return track


def duck(voice):
    """Score gain that falls while the narrator speaks and recovers between
    lines, without following the gaps between words."""
    step = 441  # 10 ms
    frames = np.abs(voice[:len(voice) // step * step]).reshape(-1, step).max(axis=1)
    held = maximum_filter1d((frames > 0.01).astype(np.float32), size=70)
    smooth = np.convolve(held, np.hanning(60) / np.hanning(60).sum(), mode="same")
    gain = 1 - (1 - DUCK) * smooth
    return np.interp(np.arange(len(voice)) / step, np.arange(len(gain)), gain).astype(np.float32)


def limit(x, knee=0.6):
    """Leave everything under ``knee`` alone and ease the rest in under 1."""
    over = np.abs(x) > knee
    y = x.copy()
    y[over] = np.sign(x[over]) * (knee + (0.98 - knee) * np.tanh((np.abs(x[over]) - knee) / (0.98 - knee)))
    return y


def _render(job):
    return score.render_section(*job)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quality", default="l", choices=list(assembler.QMAP))
    ap.add_argument("--voice", default=narration.VOICE, help="Kokoro voice name")
    ap.add_argument("--jobs", type=int, default=4, help="parallel speech workers")
    ap.add_argument("--check", action="store_true", help="validate the narration and exit")
    ap.add_argument("--no-voice", action="store_true", help="score only")
    args = ap.parse_args()

    qdir = assembler.QMAP[args.quality]
    stem = "planet9_film" if args.quality == "l" else f"planet9_film_{qdir}"
    film = os.path.join(assembler.OUT, stem + ".mp4")
    if not os.path.exists(film):
        sys.exit(f"{film} does not exist; run the assembler first")
    scenes = assembler.timeline(manifest.running_order(), assembler.shared_fingerprint(), qdir)
    names = [s for s, _, _ in scenes]
    total = scenes[-1][1] + scenes[-1][2]

    fatal, over = narration.problems(names, [d for _, _, d in scenes])
    for message in over:
        print(f"over budget: {message}")
    if fatal:
        sys.exit("\n".join(fatal))
    if args.check:
        print(f"narration covers {len(names)} scenes; {len(over)} lines over their word budget")
        return

    spoken = {}
    if not args.no_voice:
        said, data, words = narration.lines(), narration.anim_data(), narration.lexicon()
        cache = os.path.join(assembler.WORK, "voice")
        jobs = [(s, narration.spoken(said[s], data, words), d, args.voice, cache)
                for s, _, d in scenes]
        late = []
        with Pool(args.jobs) as pool:
            for done, (scene, audio, speed, excess) in enumerate(
                    pool.imap_unordered(narration.speak, jobs), start=1):
                spoken[scene] = audio
                if excess > 0:
                    late.append(f"{scene}: {excess:.1f}s too long at speed {speed}")
                if done % 20 == 0 or done == len(jobs):
                    print(f"spoken {done}/{len(jobs)}", flush=True)
                assembler.progress(done, len(jobs), "Speaking the narration")
        if late:
            sys.exit("these lines overrun their scenes; shorten them:\n" + "\n".join(late))

    out_path = os.path.join(assembler.OUT, stem + "_sound.mp4")
    # FFmpeg 9.1 can choose a movie timescale that overflows long chapter
    # packet durations; milliseconds preserve chapter markers during audio muxing.
    mux = subprocess.Popen(
        ["ffmpeg", "-y", "-v", "error", "-i", film, "-f", "s16le", "-ar", str(SR), "-ac", "2",
         "-i", "-", "-map", "0:v", "-map", "1:a", "-c:v", "copy", "-c:a", "aac", "-b:a", "160k",
         "-movie_timescale", "1000", "-movflags", "+faststart", out_path], stdin=subprocess.PIPE)
    parts = score.sections(scenes, finale_first())
    bounds = [samples(start) for _, start, _ in parts] + [samples(total)]
    carry = np.zeros((0, 2), dtype=np.float32)
    with Pool(3) as pool:
        rendered = pool.imap(_render, [(name, part) for name, _, part in parts])
        for k, music in enumerate(rendered):
            name, start, part = parts[k]
            n = bounds[k + 1] - bounds[k]
            music[:len(carry)] += carry[:len(music)]
            music, carry = music[:n], music[n:]
            lines = [(s, spoken[scene]) for scene, s, _ in part if spoken.get(scene) is not None]
            voice = voice_track(lines, n)
            mix = music * (MUSIC_LEVEL * duck(voice))[:, None] + voice[:, None]
            mux.stdin.write((limit(mix) * 32767).astype("<i2").tobytes())
            print(f"mixed section {name}: {n / SR / 60:.1f} min", flush=True)
            assembler.progress(k + 1, len(parts), "Mixing the soundtrack")
    mux.stdin.close()
    if mux.wait() != 0:
        sys.exit("ffmpeg failed to write the film with sound")
    print(f"FILM: {out_path}", flush=True)


if __name__ == "__main__":
    try:
        main()
    finally:
        assembler.progress(0, None, "")
