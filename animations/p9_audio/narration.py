"""The narrator: reads ``narration/*.yaml``, fills in computed numbers and
speaks each line with Kokoro (a small local speech model; no network at build
time). ``narration/README.md`` is the spec for the files this reads.
"""
import glob
import hashlib
import json
import logging
import os
import re

import numpy as np
import yaml

_HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NARRATION = os.path.join(_HERE, "narration")
MODEL_DIR = os.environ.get("P9_KOKORO_DIR", os.path.expanduser("~/.cache/p9-kokoro"))
MODEL_FILES = ("kokoro-v1.0.onnx", "voices-v1.0.bin")
MODEL_URL = "https://github.com/thewh1teagle/kokoro-onnx/releases/download/model-files-v1.0/"
VOICE = "bm_george"
VOICE_SR = 24000
LEAD_IN = 0.5  # seconds of picture before the narrator starts
LEAD_OUT = 0.3  # seconds of picture left after the narrator stops
MAX_SPEED = 1.25
THREADS = 4  # per speech worker
_PLACEHOLDER = re.compile(r"\{([^{}|]+)\|([^{}]*)\}")


def lines():
    """``{scene: text}`` from every file in ``narration/``."""
    out = {}
    for path in sorted(glob.glob(os.path.join(NARRATION, "[0-9]*.yaml"))):
        with open(path) as fh:
            for entry in yaml.safe_load(fh) or []:
                if entry["scene"] in out:
                    raise ValueError(f"{os.path.basename(path)}: {entry['scene']} is narrated twice")
                out[entry["scene"]] = " ".join((entry.get("say") or "").split())
    return out


def lexicon():
    with open(os.path.join(NARRATION, "lexicon.yaml")) as fh:
        return {str(k): str(v) for k, v in (yaml.safe_load(fh) or {}).items()}


def anim_data():
    with open(os.path.join(_HERE, "data", "anim.json")) as fh:
        return json.load(fh)


def _lookup(data, path):
    node = data
    for part in path.strip().split("."):
        node = node[int(part)] if isinstance(node, list) else node[part]
    return node


def fill(text, data):
    """Replace every ``{dotted.path|format}`` with the value from ``data``."""
    return _PLACEHOLDER.sub(lambda m: format(_lookup(data, m.group(1)), m.group(2)), text)


def budget(duration):
    """The most words a scene of ``duration`` seconds can hold."""
    return max(0, int(2.5 * (duration - 2)))


def word_count(text):
    return len(_PLACEHOLDER.sub("x x", text).split())


def problems(scenes, durations):
    """Everything wrong with the narration files, as ``(fatal, over)``: lists
    of messages. ``fatal`` covers a scene with no entry, an entry for a scene
    the film does not play and a placeholder that does not resolve; ``over``
    lists lines past their word budget, which may still fit when spoken."""
    said, data = lines(), anim_data()
    fatal = [f"{s}: no narration entry" for s in scenes if s not in said]
    fatal += [f"{s}: narrated but not in the running order" for s in said if s not in scenes]
    over = []
    for scene, duration in zip(scenes, durations):
        text = said.get(scene, "")
        if "{" in _PLACEHOLDER.sub("", text) or "}" in _PLACEHOLDER.sub("", text):
            fatal.append(f"{scene}: stray brace; placeholders are {{path|format}}")
        try:
            fill(text, data)
        except (KeyError, IndexError, TypeError, ValueError) as err:
            fatal.append(f"{scene}: placeholder does not resolve ({err!r})")
        if word_count(text) > budget(duration):
            over.append(f"{scene}: {word_count(text)} words, budget {budget(duration)}")
    return fatal, over


def spoken(text, data, words):
    """The line as handed to the synthesiser: numbers filled in, lexicon
    spellings substituted for whole words."""
    text = fill(text, data)
    for word, sound in sorted(words.items(), key=lambda kv: -len(kv[0])):
        text = re.sub(rf"(?<![\w-]){re.escape(word)}(?![\w-])", sound, text)
    return text


_KOKORO = None


def _kokoro():
    global _KOKORO
    if _KOKORO is None:
        import onnxruntime
        from kokoro_onnx import Kokoro
        # The phonemizer warns on every hyphenated word; none of it is actionable.
        logging.getLogger("phonemizer").setLevel(logging.ERROR)
        paths = [os.path.join(MODEL_DIR, f) for f in MODEL_FILES]
        missing = [p for p in paths if not os.path.exists(p)]
        if missing:
            raise SystemExit(f"speech model missing: {missing}\nrun `make voice-model` "
                             f"(downloads {', '.join(MODEL_FILES)} from {MODEL_URL})")
        # A few threads per worker: several workers each taking every core is
        # far slower than the same workers sharing them.
        options = onnxruntime.SessionOptions()
        options.intra_op_num_threads = THREADS
        session = onnxruntime.InferenceSession(paths[0], options,
                                               providers=["CPUExecutionProvider"])
        _KOKORO = Kokoro.from_session(session, paths[1])
    return _KOKORO


def _synthesise(text, voice, speed, cache):
    import soundfile as sf
    tag = hashlib.sha256(f"{voice}|{speed:.3f}|{text}".encode()).hexdigest()[:20]
    path = os.path.join(cache, tag + ".flac")
    if os.path.exists(path):
        return sf.read(path, dtype="float32")[0]
    lang = "en-gb" if voice.startswith("b") else "en-us"
    audio, sr = _kokoro().create(text, voice=voice, speed=speed, lang=lang)
    if sr != VOICE_SR:
        raise ValueError(f"Kokoro returned {sr} Hz, expected {VOICE_SR}")
    os.makedirs(cache, exist_ok=True)
    sf.write(path + ".part.flac", audio, sr)
    os.replace(path + ".part.flac", path)
    return np.asarray(audio, dtype=np.float32)


def speak(job):
    """Speak one line so that it fits its scene. ``job`` is ``(scene, text,
    duration, voice, cache dir)``; returns ``(scene, audio at VOICE_SR or None,
    speed used, seconds over)``. A line that runs long is spoken again, faster,
    up to ``MAX_SPEED``; ``seconds over`` is positive if it still does not fit."""
    scene, text, duration, voice, cache = job
    if not text:
        return scene, None, 1.0, 0.0
    room = duration - LEAD_IN - LEAD_OUT
    audio = _synthesise(text, voice, 1.0, cache)
    speed = 1.0
    if len(audio) / VOICE_SR > room:
        speed = min(MAX_SPEED, round(len(audio) / VOICE_SR / room * 1.03, 2))
        audio = _synthesise(text, voice, speed, cache)
    return scene, audio, speed, len(audio) / VOICE_SR - room
