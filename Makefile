# Planet Nine workspace. `make` alone prints these directions.
#
#   make check      cargo fmt --check, clippy and the test suite
#   make test       cargo test --workspace --release
#   make fmt        cargo fmt --all
#   make clippy     cargo clippy --workspace --all-targets -- -D warnings
#   make anim-data  recompute every number the film shows: animations/data/anim.json
#   make film       render the film (see animations/Makefile for single scenes)
#
# One paper, one crate: `cargo run --release -p p9-2021-ztf` reproduces that paper.
# The film's own targets and their options: `make -C animations`.

.PHONY: help check test fmt clippy anim-data film

help:
	@sed -n '1,/^$$/p' Makefile | sed 's/^# \{0,1\}//'

check:
	cargo fmt --all -- --check
	$(MAKE) clippy
	$(MAKE) test

test:
	cargo test --workspace --release

fmt:
	cargo fmt --all

clippy:
	cargo clippy --workspace --all-targets -- -D warnings

anim-data:
	$(MAKE) -C animations data

film:
	$(MAKE) -C animations film
