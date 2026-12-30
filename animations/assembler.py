#!/usr/bin/env python3
"""Render every scene in manifest.yaml (in parallel) and concatenate into one film.

Usage:
    python3 assembler.py [--quality l|m|h|k] [--jobs N] [--only REGEX] [--render-only] [--list]

Each scene renders into its own --media_dir, so parallel manim processes never
collide on partial-movie or TeX caches. The directory name carries a fingerprint
of everything the scene is drawn from (its own file, the shared library, the
ledger, the manifest and the computed data), so an unchanged scene is reused
and a changed one is never served stale. The per-scene mp4s are concatenated in
manifest order into animations/out/planet9_film.mp4.

A scene that fails to render fails the build: the film is not written and the
exit status is non-zero. Needs manim and ffmpeg on PATH.
"""
import argparse
import glob
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from p9_manim import manifest  # noqa: E402

REPO = os.path.dirname(HERE)
OUT = os.path.join(HERE, "out")
# One work tree per checkout: worktrees must not reuse each other's renders.
WORK = os.path.join("/tmp/p9film", os.path.basename(REPO))
QMAP = {"l": "480p15", "m": "720p30", "h": "1080p60", "k": "2160p60"}
ENV = {**os.environ, "PYTHONPATH": HERE}
SHARED_INPUTS = ("p9_manim/*.py", "ledger/*.yaml", "manifest.yaml", "scenes/companions.py",
                 "data/anim.json", "../figures/space_strategy.json")


def progress(done, total, label):
    """Show ``done/total`` as a live bar in the Agent Portal when this runs
    under one (``agent-portal`` on PATH); otherwise do nothing. ``total`` of
    None removes the bar."""
    if not shutil.which("agent-portal"):
        return
    args = ["--done"] if total is None else [f"{done}/{total}", "--label", label]
    try:
        subprocess.run(["agent-portal", "progress", "--id", "p9-film", *args],
                       capture_output=True, timeout=10)
    except (OSError, subprocess.TimeoutExpired):
        pass


def _digest(paths):
    h = hashlib.sha256()
    for p in sorted(paths):
        h.update(p.encode())
        with open(p, "rb") as fh:
            h.update(fh.read())
    return h.hexdigest()


def shared_fingerprint():
    paths = []
    for pattern in SHARED_INPUTS:
        found = glob.glob(os.path.join(HERE, pattern))
        if not found:
            sys.exit(f"missing film input: {pattern}")
        paths += found
    return _digest(paths)


def media_dir(entry, shared):
    inputs = [os.path.join(HERE, entry["file"])]
    if entry.get("timeline") and os.path.exists(manifest.CHAPTER_TIMES):
        inputs.append(manifest.CHAPTER_TIMES)
    own = _digest(inputs)
    tag = hashlib.sha256((shared + own).encode()).hexdigest()[:12]
    return os.path.join(WORK, f"{entry['scene']}-{tag}")


def scene_mp4(entry, shared, qdir):
    stem = os.path.splitext(os.path.basename(entry["file"]))[0]
    return os.path.join(media_dir(entry, shared), "videos", stem, qdir, entry["scene"] + ".mp4")


def render(idx, entry, shared, quality, qdir):
    target = scene_mp4(entry, shared, qdir)
    if os.path.exists(target):
        return idx, True, ""
    r = subprocess.run(
        ["manim", "render", f"-q{quality}", "--media_dir", media_dir(entry, shared),
         os.path.join(HERE, entry["file"]), entry["scene"]],
        cwd=HERE, env=ENV, capture_output=True, text=True,
    )
    ok = r.returncode == 0 and os.path.exists(target)
    return idx, ok, (r.stderr[-1500:] if not ok else "")


def render_all(todo, entries, shared, quality, qdir, jobs):
    """Render ``entries[k]`` for each k in ``todo``; exits if any scene fails."""
    failed = []
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        futs = [ex.submit(render, k, entries[k], shared, quality, qdir) for k in todo]
        for done, fut in enumerate(as_completed(futs), start=1):
            idx, ok, err = fut.result()
            print(f"[{done}/{len(todo)}] {'ok' if ok else 'FAIL'}: {entries[idx]['scene']}",
                  flush=True)
            progress(done, len(todo), f"Rendering {qdir}")
            if not ok:
                failed.append(idx)
                print(f"    {err}", file=sys.stderr, flush=True)
    if failed:
        names = [entries[k]["scene"] for k in sorted(failed)]
        sys.exit(f"\n{len(failed)} of {len(todo)} scenes failed to render: {names}")


def clip_seconds(path):
    out = subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration",
                          "-of", "csv=p=0", path], check=True, capture_output=True, text=True)
    return float(out.stdout)


def timeline(entries, shared, qdir):
    """``[(scene, start, duration)]`` in seconds for the rendered clips."""
    clips = [scene_mp4(e, shared, qdir) for e in entries]
    missing = [p for p in clips if not os.path.exists(p)]
    if missing:
        sys.exit(f"{len(missing)} clips are not rendered at this quality; run the assembler "
                 f"first. First: {missing[0]}")
    with ThreadPoolExecutor(max_workers=16) as ex:
        durations = list(ex.map(clip_seconds, clips))
    out, start = [], 0.0
    for entry, duration in zip(entries, durations):
        out.append((entry["scene"], start, duration))
        start += duration
    return out


def measured_chapters(entries, shared, qdir):
    """What ``manifest.CHAPTER_TIMES`` should hold for the clips on disk:
    where each chapter starts and how long the film runs, to the hundredth of
    a second."""
    scenes = timeline(entries, shared, qdir)
    start_of = {scene: start for scene, start, _ in scenes}
    return {"starts": {c["scene"]: round(start_of[c["scene"]], 2) for c in manifest.chapters()},
            "total": round(scenes[-1][1] + scenes[-1][2], 2)}


def settle_chapters(timed, entries, shared, quality, qdir, jobs):
    """Render the scenes that print the film's own timestamps. They are part
    of the film they time, so render them, measure every clip, and if the
    measurement differs from what they were drawn with, write it down and
    render them again. Their length must not depend on the times they show,
    so the second measurement agrees with the first."""
    for _ in range(3):
        render_all(timed, entries, shared, quality, qdir, jobs)
        measured = measured_chapters(entries, shared, qdir)
        drawn = None
        if os.path.exists(manifest.CHAPTER_TIMES):
            with open(manifest.CHAPTER_TIMES) as fh:
                drawn = json.load(fh)
        if drawn == measured:
            return
        with open(manifest.CHAPTER_TIMES, "w") as fh:
            json.dump(measured, fh, indent=1)
    sys.exit("chapter times do not settle: a scene marked `timeline` changes length with "
             "the times it shows")


def chapter_metadata(path):
    """Write the chapter list as an ffmpeg metadata file, so players can jump."""
    with open(manifest.CHAPTER_TIMES) as fh:
        times = json.load(fh)
    marks = [(times["starts"][c["scene"]], c["title"]) for c in manifest.chapters()]
    ends = [start for start, _ in marks[1:]] + [times["total"]]
    with open(path, "w") as fh:
        fh.write(";FFMETADATA1\n")
        for (start, title), end in zip(marks, ends):
            escaped = re.sub(r"([=;#\\\n])", r"\\\1", title)
            fh.write(f"[CHAPTER]\nTIMEBASE=1/100\nSTART={round(start * 100)}\n"
                     f"END={round(end * 100)}\ntitle={escaped}\n")


def concat(mp4s, out_path):
    # ffmpeg stops at the first missing clip and still exits 0, so check here.
    # A clip goes missing when its inputs were edited while the render ran.
    missing = [p for p in mp4s if not os.path.exists(p)]
    if missing:
        sys.exit(f"{len(missing)} clips are missing (inputs changed during the render?); "
                 f"run again to render them. First: {missing[0]}")
    listfile = os.path.join(OUT, "_concat.txt")
    with open(listfile, "w") as fh:
        for p in mp4s:
            fh.write(f"file '{p}'\n")
    marks = os.path.join(OUT, "_chapters.txt")
    chapter_metadata(marks)
    subprocess.run(["ffmpeg", "-y", "-f", "concat", "-safe", "0", "-i", listfile, "-i", marks,
                    "-map", "0", "-map_chapters", "1", "-c", "copy", out_path],
                   check=True, capture_output=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quality", default="l", choices=list(QMAP))
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--only", default=None,
                    help="render only scenes whose class name matches this regex (implies --render-only)")
    ap.add_argument("--render-only", action="store_true")
    ap.add_argument("--list", action="store_true", help="print the running order and exit")
    args = ap.parse_args()

    entries = manifest.running_order()
    if args.list:
        for k, e in enumerate(entries):
            print(f"{k:4d}  {e['scene']:44s} {e['file']}")
        return
    todo = list(range(len(entries)))
    if args.only:
        todo = [k for k in todo if re.search(args.only, entries[k]["scene"])]
        if not todo:
            sys.exit(f"--only {args.only!r} matches no scene")

    os.makedirs(OUT, exist_ok=True)
    qdir = QMAP[args.quality]
    shared = shared_fingerprint()
    print(f"{len(todo)} of {len(entries)} scenes, {args.jobs} parallel jobs, work dir {WORK}",
          flush=True)

    timed = [k for k in todo if entries[k].get("timeline")]
    if args.render_only or args.only:
        # No join, so no promise that every clip exists to be measured: the
        # timestamp scenes are drawn with the times of the last full build.
        render_all(todo, entries, shared, args.quality, qdir, args.jobs)
        print(f"\nrendered {len(todo)}/{len(todo)}", flush=True)
        return
    render_all([k for k in todo if k not in timed], entries, shared, args.quality, qdir,
               args.jobs)
    settle_chapters(timed, entries, shared, args.quality, qdir, args.jobs)
    print(f"\nrendered {len(todo)}/{len(todo)}", flush=True)

    name = "planet9_film.mp4" if args.quality == "l" else f"planet9_film_{qdir}.mp4"
    out_path = os.path.join(OUT, name)
    concat([scene_mp4(e, shared, qdir) for e in entries], out_path)
    print(f"FILM: {out_path}  ({len(entries)} scenes)", flush=True)


if __name__ == "__main__":
    try:
        main()
    finally:
        progress(0, None, "")
