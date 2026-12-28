#!/usr/bin/env python3
"""Write what a YouTube upload of the film needs besides the video itself:
captions cut to the narration, a description with chapter timestamps, a title
and tags.

Usage (from animations/, after the assembler and soundtrack.py have run at the
same quality):
    python3 tools/youtube.py [--quality h]

Writes out/youtube/: captions.srt, description.txt, title.txt, tags.txt and
thumbnail.png (scenes/frame/thumbnail.py at 1280x720). The captions use the timings soundtrack.py uses: each line starts half a second
into its scene and lasts as long as the cached speech (it is synthesised again
only if the cache is missing). Each line is split into cues of at most two
42-character lines, timed in proportion to their length.
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)

import assembler  # noqa: E402
from p9_audio import narration  # noqa: E402
from p9_manim import ledger, manifest  # noqa: E402

LINE = 42  # characters per caption line
REPO_URL = "https://github.com/OrbitalCommons/planet9"
TITLE = "The Whole Sky: every Planet9 paper, recomputed, and where to point a telescope"
TAGS = ["Planet Nine", "Planet 9", "Planet9", "astronomy", "solar system", "Kuiper belt",
        "trans-Neptunian objects", "orbital mechanics", "celestial mechanics",
        "Konstantin Batygin", "Mike Brown", "space telescope", "Vera Rubin Observatory",
        "manim", "science explainer", "reproducibility"]


def youtube_clock(seconds):
    """``m:ss`` under an hour, ``h:mm:ss`` above: the forms YouTube turns into
    chapter links."""
    s = int(seconds)
    if s < 3600:
        return f"{s // 60}:{s % 60:02d}"
    return f"{s // 3600}:{s // 60 % 60:02d}:{s % 60:02d}"


def srt_clock(seconds):
    ms = int(round(seconds * 1000))
    return f"{ms // 3600000:02d}:{ms // 60000 % 60:02d}:{ms // 1000 % 60:02d},{ms % 1000:03d}"


def wrap(text, width):
    """Greedy word wrap into lines of at most ``width`` characters."""
    lines, cur = [], ""
    for word in text.split():
        if cur and len(cur) + 1 + len(word) > width:
            lines.append(cur)
            cur = word
        else:
            cur = f"{cur} {word}" if cur else word
    return lines + [cur] if cur else lines


def typeset(text):
    """A narration line as it should read: the narrator says "Planet Nine" and
    spells acronyms out letter by letter ("Z T F", "2014 S R 349") so the
    speech model reads them; captions write them as the film does."""
    text = text.replace("Planet Nine", "Planet9")
    text = re.sub(r"\b[A-Z](?: [A-Z])+\b", lambda m: m.group(0).replace(" ", ""), text)
    return re.sub(r"\b((?:19|20)\d\d) ([A-Z]{2}) (\d+)\b", r"\1 \2\3", text)


def cues(text):
    """A spoken line as caption cues: sentence by sentence, each cue at most
    two lines."""
    out = []
    for sentence in re.split(r"(?<=[.!?:])\s+", text.strip()):
        rows = wrap(sentence, LINE)
        out += ["\n".join(rows[k:k + 2]) for k in range(0, len(rows), 2)]
    return out


def captions(scenes, voice, cache):
    """``[(start, end, text)]`` for every narrated scene."""
    said, data, words = narration.lines(), narration.anim_data(), narration.lexicon()
    out = []
    for scene, start, duration in scenes:
        text = said.get(scene, "")
        if not text:
            continue
        job = (scene, narration.spoken(text, data, words), duration, voice, cache)
        _, audio, _, _ = narration.speak(job)
        t0 = start + narration.LEAD_IN
        length = len(audio) / narration.VOICE_SR
        parts = cues(typeset(narration.fill(text, data)))
        weights = [len(p) + 8 for p in parts]  # a little time for the pause between cues
        total = sum(weights)
        for part, w in zip(parts, weights):
            t1 = t0 + length * w / total
            out.append((t0, t1, part))
            t0 = t1
    return out


def description(scenes, data):
    starts = {s: t for s, t, _ in scenes}
    entries = ledger.entries()
    verdicts = [ledger.agreement(e) for e in entries]
    within = sum(1 for v in verdicts if v is not None and v[1])
    outside = sum(1 for v in verdicts if v is not None and not v[1])
    remaining = data["preface"]["finale"]["hiding"]["remaining"]
    with open(os.path.join(HERE, "..", "figures", "space_strategy.json")) as fh:
        plan = json.load(fh)
    scope = plan["telescope"]["name"]
    chapter_lines = [f"{youtube_clock(starts[c['scene']])} {c['title']}"
                     for c in manifest.chapters()]
    jumps = [f"{youtube_clock(starts[c['scene']])} {c['shortcut'][0].upper()}{c['shortcut'][1:]}"
             for c in manifest.chapters() if c["shortcut"]]
    return f"""\
Somewhere past Neptune there may be a planet several times the mass of Earth that nobody has \
seen. This film works through all {len(entries)} papers on Planet9 since 2016, recomputes each \
one's headline number in open-source code, and ends with an observing plan: where, when and \
for how long {scope}, a space telescope open to the community, should look.

Short on time?
{chr(10).join(jumps)}

Chapters
{chr(10).join(chapter_lines)}

What is in it
- A primer on orbits, resonance and how a distant planet is detected.
- Every paper as a claim, the physics behind it, and what it added, with our reproduced \
number set against the published one: {within} agree within tolerance, {outside} do not, and \
the rest have no single number to compare.
- What the searches have ruled out so far, and where the planet can still hide: about \
{remaining:.0%} of the predicted orbits survive the ground surveys in our model.
- The observing plan, and the estimated odds that it finds the planet: the reference plan, \
about {plan["reference_hours"]:,.0f} hours on {scope}, covers about {plan["reference_captured"]:.0%} \
of the predicted orbits, a chance of about that much of a find. It leaves Rubin the sky Rubin \
will cover and takes the rest.

Every number on screen is computed by the Rust code in the repository; the film only draws \
it. Our models are reduced versions of the papers' and our numbers are not theirs; the \
papers belong to their authors, and any error in a reproduction is ours.

Code, data and the film's source: {REPO_URL}

Planet9 was proposed by Konstantin Batygin and Michael E. Brown (Caltech) in 2016.
Animated with Manim Community. Narration is a synthetic voice (Kokoro, run locally); the \
music is synthesised in code.
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quality", default="h", choices=list(assembler.QMAP))
    ap.add_argument("--voice", default=narration.VOICE)
    args = ap.parse_args()

    qdir = assembler.QMAP[args.quality]
    scenes = assembler.timeline(manifest.running_order(), assembler.shared_fingerprint(), qdir)
    out = os.path.join(assembler.OUT, "youtube")
    os.makedirs(out, exist_ok=True)

    cache = os.path.join(assembler.WORK, "voice")
    with open(os.path.join(out, "captions.srt"), "w") as fh:
        for k, (t0, t1, text) in enumerate(captions(scenes, args.voice, cache), start=1):
            fh.write(f"{k}\n{srt_clock(t0)} --> {srt_clock(t1)}\n{text}\n\n")
    text = description(scenes, narration.anim_data())
    if len(text) > 5000:
        sys.exit(f"description is {len(text)} characters; YouTube allows 5000")
    with open(os.path.join(out, "description.txt"), "w") as fh:
        fh.write(text)
    if len(TITLE) > 100:
        sys.exit(f"title is {len(TITLE)} characters; YouTube allows 100")
    with open(os.path.join(out, "title.txt"), "w") as fh:
        fh.write(TITLE + "\n")
    if len(",".join(TAGS)) > 500:
        sys.exit("tags exceed YouTube's 500 characters")
    with open(os.path.join(out, "tags.txt"), "w") as fh:
        fh.write(", ".join(TAGS) + "\n")

    media = tempfile.mkdtemp(prefix="p9thumb_")
    subprocess.run(["manim", "render", "-s", "-r", "1280,720", "--format", "png",
                    "--media_dir", media, "scenes/frame/thumbnail.py", "Thumbnail"],
                   cwd=HERE, env=assembler.ENV, check=True, capture_output=True)
    still = os.path.join(media, "images", "thumbnail")
    shutil.copy(os.path.join(still, os.listdir(still)[0]), os.path.join(out, "thumbnail.png"))
    shutil.rmtree(media)
    print(f"wrote {out}: captions.srt, description.txt ({len(text)} chars), title.txt, tags.txt, "
          "thumbnail.png")


if __name__ == "__main__":
    main()
