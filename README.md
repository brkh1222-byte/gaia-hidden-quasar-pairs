# gaia-hidden-quasar-pairs

A search for quasars that look like one object in Gaia but are really two, too close to separate: dual quasars, lensed quasars, and quasars with a star in front.

🌐 **Project page:** https://brkh1222-byte.github.io/gaia-hidden-quasar-pairs/

## Idea

Gaia sees a close pair as one blended dot at its brightness-weighted centre. When one of the two objects changes brightness, the dot shifts along the line joining them. Gaia DR4 (2 Dec 2026) publishes the position at every visit for the first time, so the shift can be tested directly against the brightness at the same visit ("varstrometry", Shen et al. 2019; Hwang et al. 2020).

## Status (21 Dec 2026): one candidate, two points 0.12 arcsec apart

- Stage 0, setup and novelty check: done. The same per-visit test has been applied to blazars and nuclear flares; no hidden-pair search with it was found (`notes/novelty_check_2026-12-18.md`).
- Stage 1, test on known doubles: run on 19 Dec, gate not met as written. The position shift test flags 6 of 147 known-pair sources against 3 of 295 control sources (found later to be galaxies, not quasars; see `notes/decisions.md`). Gaia DR4 already resolves or double-peak flags almost every known pair (all are 0.18 arcsec or wider), so the benchmark does not cover truly hidden pairs. Signals injected into the real control data are recovered (75% at a 20 mas shift, 98% at 50 mas). A refit of 45 stars with published Gaia DR4 shift solutions reproduces the catalogue vectors (median amplitude ratio 1.03, median direction difference 1.3 degrees). Details in `notes/decisions.md`, tables in `results/stage1/`. No pre-registration exists yet.
- Stage 1b, revised test: rules fixed in `notes/stage1b_gate.md` before any of its data were downloaded; written after the first gate failed, and said so there. Planning also showed that the original search of about 3,000 random quasars would be expected to find only 0.1 to 0.2 real pairs, so the revised search was aimed at quasars with noisy Gaia positions. **Suspended on 19 Dec before any data were downloaded:** 399 of the 400 noisy sources drawn are galaxies, not quasars (an early estimate of genuine ones was also too high; see the census). Not run, so neither passed nor failed.
- Census of noisy quasars, replacing Stage 1b: rules in `notes/census_rules.md`, pushed before any of its data were downloaded. Of 2,569,093 candidates, 8 remain after brightness, noise and type checks and after leaving out the areas around the Magellanic Clouds, and 5 of those have no Gaia neighbour (one of the 5 turned out to be a star, V0544 Pav). **Run once on 20 Dec:** one source, Gaia DR4 2343526055836615168, was flagged, and 0 of 296 ordinary quasars. It passes the checks fixed in advance, but follow-up shows the flag comes from brightness that depends on Gaia's scan direction, not from a varying quasar. It may be a close pair or an extended object; a spectrum and a sharper image are needed. Full result: `notes/census_results.md`.
- Scan-direction search of 452,722 quasar candidates: rules in `notes/scan_rules.md`, public before the data were downloaded; run once on 20 Dec. 56 sources flagged against 24 expected by chance, so the signal is real, but it mostly marks doubles that Gaia or ground images already separate. For hidden, verified quasars it finds 6 against 4 by chance: no excess. Result: `notes/scan_results.md`.
- Image test of the flagged census source: rules in `notes/image_rules.md`, public before the fit; run once on 21 Dec. Gaia DR4 2343526055836615168 is two compact points 118 mas apart, with 39% of the light in the fainter one. Its Gaia spectrum looks like a quasar near redshift 2.57. It is a **candidate**: it could be two quasars, a lensed quasar, or a quasar with a star in front, and needs spectra of both points. Result: `notes/image_results.md`.
- Blind epoch-image search of 23,491 quasar candidates: rules in `notes/pair_rules.md`, public before the download; run once, 23-25 Dec. 122 clean pairs against 1 with shuffled scan angles, so the method works; 65 hidden candidates, no more than chance stars can explain. Result in `notes/pair_results.md`.
- Paper: `paper/main.tex`, AI-drafted, read and approved by the author on 2 Jan 2027. The search above replaced Stages 2 to 5 of the first plan.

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
