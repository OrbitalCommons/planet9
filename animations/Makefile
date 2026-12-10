# Render targets for the Planet Nine manim film. `make` alone prints this list.
#
#   make data                      regenerate data/anim.json from the Rust crates
#   make list                      print the film's running order
#   make film                      render every scene and join them: out/planet9_film.mp4
#   make film ONLY='Scorecard|Roadmap'   render the scenes matching a regex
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

.PHONY: help data list film sheet scene file clean

help:
	@sed -n '1,/^$$/p' Makefile | sed 's/^# \{0,1\}//'

data:
	cd $(REPO) && CARGO_TARGET_DIR=$(CARGO_TARGET_DIR) cargo run --release -p p9-anim-data

list:
	@$(RUN) python3 assembler.py --list

film:
	$(RUN) python3 assembler.py --quality $(Q) --jobs $(JOBS) $(if $(ONLY),--only '$(ONLY)' --render-only)

sheet:
	$(RUN) timeout 1500 python3 tools/contact_sheet.py $(FILE) $(SCENE) --frames $(FRAMES) --out /tmp/$(SCENE).png

scene:
	$(MANIM) $(FILE) $(SCENE)

file:
	$(MANIM) -a $(FILE)

clean:
	rm -rf $(ROOT)/media $(ROOT)/out /tmp/p9film/$(notdir $(REPO))
