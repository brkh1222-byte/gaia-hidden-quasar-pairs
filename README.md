# gaia-hidden-quasar-pairs

A search for quasars that look like one object in Gaia but are really two, too close to separate: dual quasars, lensed quasars, and quasars with a star in front.

🌐 **Project page:** https://brkh1222-byte.github.io/gaia-hidden-quasar-pairs/

## Idea

Gaia sees a close pair as one blended dot at its brightness-weighted centre. When one of the two objects changes brightness, the dot shifts along the line joining them. Gaia DR4 (2 Dec 2026) publishes the position at every visit for the first time, so the shift can be tested directly against the brightness at the same visit ("varstrometry", Shen et al. 2019; Hwang et al. 2020).

## Status (18 Dec 2026): method test in progress, no search results yet

- Stage 0, setup and novelty check: done. The same per-visit test has been applied to blazars and nuclear flares; no hidden-pair search with it was found (`notes/novelty_check_2026-12-18.md`).
- Stage 1, test on known doubles: in progress. Benchmark of 163 systems with high-resolution imaging in `data/benchmark/`.
- Stage 2, pre-registration of the search rules: not started. The blind search will not be run before it.
- Stages 3 to 5, blind search, image checks, paper: not started.

## Layout

```
src/varstro.py        fit of the astrometric model with and without a brightness-linked shift; nulls; simulator
src/dr4io.py          reader for Gaia DR4 epoch astrometry
src/reused/           code copied from gaia-dr4-periodic-quasars (not yet adapted)
scripts/              downloads, site data builder
tests/                pytest suite
data/benchmark/       known doubles and singles, every row with its source
notes/                data format, novelty check, decisions log
results/              result tables (sensitivity_prelim.csv is a simulation, not Gaia data)
docs/                 project web page (GitHub Pages)
```

Raw Gaia data are not in the repository; the scripts download them from the ESA Gaia archive.

## Run

```
uv venv --python 3.11 .venv && uv pip install --python .venv/bin/python -r requirements.txt pyarrow
.venv/bin/python -m pytest tests
```

## Use of AI tools

The code, notes and web page were written with an AI assistant (Claude, Anthropic) under the direction of the author.

## Data credit

ESA Gaia DR4 (Gaia Collaboration). Benchmark sources are listed in `data/benchmark/README.md`.
