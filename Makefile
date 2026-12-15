# ARA 919 — Biologia Computacional
.PHONY: build test demo grafico serve assets check clean

build:
	cargo build --release

test:
	cargo test

demo: build
	./bin/ara919 demo

grafico: build
	./bin/ara919 grafico assets/grafico.svg

serve: build
	./bin/ara919 serve

assets:
	python3 tools/make_assets.py

check: test grafico
	./bin/ara919 grafico /tmp/grafico-919.svg
	diff assets/grafico.svg /tmp/grafico-919.svg

clean:
	cargo clean
