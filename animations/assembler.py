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
import os
import re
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
    own = _digest([os.path.join(HERE, entry["file"])])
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
    subprocess.run(["ffmpeg", "-y", "-f", "concat", "-safe", "0", "-i", listfile,
                    "-c", "copy", out_path], check=True, capture_output=True)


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

    failed = []
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futs = [ex.submit(render, k, entries[k], shared, args.quality, qdir) for k in todo]
        for done, fut in enumerate(as_completed(futs), start=1):
            idx, ok, err = fut.result()
            print(f"[{done}/{len(todo)}] {'ok' if ok else 'FAIL'}: {entries[idx]['scene']}",
                  flush=True)
            if not ok:
                failed.append(idx)
                print(f"    {err}", file=sys.stderr, flush=True)

    if failed:
        names = [entries[k]["scene"] for k in sorted(failed)]
        sys.exit(f"\n{len(failed)} of {len(todo)} scenes failed to render: {names}")
    print(f"\nrendered {len(todo)}/{len(todo)}", flush=True)
    if args.render_only or args.only:
        return

    name = "planet9_film.mp4" if args.quality == "l" else f"planet9_film_{qdir}.mp4"
    out_path = os.path.join(OUT, name)
    concat([scene_mp4(e, shared, qdir) for e in entries], out_path)
    print(f"FILM: {out_path}  ({len(entries)} scenes)", flush=True)


if __name__ == "__main__":
    main()
