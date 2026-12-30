# Render targets for the Planet Nine manim film. `make` alone prints this list.
#
#   make data                      regenerate data/anim.json from the Rust crates
#   make list                      print the film's running order
#   make film                      render every scene and join them: out/planet9_film.mp4
#   make film ONLY='Scorecard|Roadmap'   render the scenes matching a regex
#   make sound                     add score and narration: out/planet9_film_sound.mp4
#   make sound VOICE=bf_emma       narrate in another Kokoro voice
#   make youtube Q=h               captions, description, title, tags, thumbnail: out/youtube/
#   make narration-check           validate narration/*.yaml against the running order
#   make voice-model               download the speech model to ~/.cache/p9-kokoro (once)
#   make sheet FILE=scenes/frame/scorecard.py SCENE=Scorecard   contact sheet of one scene
#   make scene FILE=scenes/preface/preface_a_foundations.py SCENE=P01Ellipse
#   make file  FILE=scenes/preface/preface_a_foundations.py     all scenes in a file
#   make clean                     remove rendered media and the assembled film
#
# Q=l (480p15, default) | m (720p30) | h (1080p60) | k (4k).  JOBS=4 parallel renders.
# manim is looked up on PATH; a virtualenv at ~/.cache/p9-manim-env is used if present.

Q ?= l
JOBS ?= 4
FRAMES ?= 12
ROOT := $(CURDIR)
REPO := $(abspath $(CURDIR)/..)
# One cargo target directory per worktree: a shared one lets worktrees overwrite
# each other's p9-anim-data binary.
CARGO_TARGET_DIR ?= $(HOME)/.cache/p9-target-$(notdir $(REPO))
RUN  := PATH=$(HOME)/.cache/p9-manim-env/bin:$(HOME)/.local/bin:$$PATH PYTHONPATH=$(ROOT)
MANIM := $(RUN) manim render -q$(Q)

VOICE ?= bm_george
KOKORO_DIR ?= $(HOME)/.cache/p9-kokoro
KOKORO_URL := https://github.com/thewh1teagle/kokoro-onnx/releases/download/model-files-v1.0

.PHONY: help data list film sound youtube narration-check voice-model sheet scene file clean

help:
	@sed -n '1,/^$$/p' Makefile | sed 's/^# \{0,1\}//'

data:
	cd $(REPO) && CARGO_TARGET_DIR=$(CARGO_TARGET_DIR) cargo run --release -p p9-anim-data

list:
	@$(RUN) python3 assembler.py --list

film:
	$(RUN) python3 assembler.py --quality $(Q) --jobs $(JOBS) $(if $(ONLY),--only '$(ONLY)' --render-only)

sound:
	$(RUN) P9_KOKORO_DIR=$(KOKORO_DIR) python3 soundtrack.py --quality $(Q) --voice $(VOICE)

youtube:
	$(RUN) P9_KOKORO_DIR=$(KOKORO_DIR) python3 tools/youtube.py --quality $(Q) --voice $(VOICE)

narration-check:
	$(RUN) python3 soundtrack.py --quality $(Q) --check

voice-model:
	mkdir -p $(KOKORO_DIR)
	curl -fL -o $(KOKORO_DIR)/kokoro-v1.0.onnx $(KOKORO_URL)/kokoro-v1.0.onnx
	curl -fL -o $(KOKORO_DIR)/voices-v1.0.bin $(KOKORO_URL)/voices-v1.0.bin

sheet:
	$(RUN) timeout 1500 python3 tools/contact_sheet.py $(FILE) $(SCENE) --frames $(FRAMES) --out /tmp/$(SCENE).png

scene:
	$(MANIM) $(FILE) $(SCENE)

file:
	$(MANIM) -a $(FILE)

clean:
	rm -rf $(ROOT)/media $(ROOT)/out /tmp/p9film/$(notdir $(REPO))
