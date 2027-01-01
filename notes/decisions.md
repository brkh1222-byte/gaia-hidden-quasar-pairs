# Decisions and findings log

## 2026-12-18 — Stage 0 findings
- Epoch astrometry is available by DataLink (`EPOCH_ASTROMETRY`) and, for G < 16 only, in bulk
  (Golden_sample). Same columns in both. One row per FoV transit with per-CCD lists.
- `g_mag` in the epoch-astrometry file is one constant value per source, NOT a per-transit
  magnitude. Per-transit flux must come from `EPOCH_PHOTOMETRY`, joined on `transit_id`
  (80 of 80 transits matched for the control star).
- Reader check on control star Gaia DR4 3119477181361693696 (G = 12.4, not a quasar):
  5-parameter refit gives parallax 0.8825 mas vs 0.8832 +/- 0.0073 in gaia_source; chi2 49.2
  for 73 dof; VIM term not significant (p = 0.76). ref_epoch = 2017.5.
- Novelty check: partial overlap (see notes/novelty_check_2026-12-18.md). Per-epoch 1/F
  regression already applied to blazars (Kadlec 2026, Zenodo) and nuclear transients
  (arXiv:2612.10806); no dual/lensed quasar search found.

## 2026-12-19 — Stage 1 outcome: gate NOT met as written
Data: 246 of 262 benchmark sources have epoch astrometry (the other 16 are faint sources with
no 5-parameter solution, so DR4 publishes no epochs for them); 191 have >= 25 usable transits.
295 of 295 control quasars (random CRF4, |b| > 20, G-matched) fitted.

Thresholds were set at the 99th percentile of the controls, then applied to the benchmark
(`scripts/stage1_gate.py`, tables in `results/stage1/`).

| Sample | n | shift test (dchi2) | permutation p <= 0.01 | excess scatter (uwe0) | double-peak fraction |
|---|---|---|---|---|---|
| Control quasars | 295 | 3 | 7 | 3 | 3 |
| Known singles (Hubble) | 41 | 1 | 2 | 1 | 2 |
| Known pairs, all fitted sources | 147 | 6 | 5 | 4 | 124 |
| Known pairs, Gaia lists 1 source | 19 | 1 | 1 | 1 | 5 |
| Known pairs, sep < 0.4 arcsec | 21 | 4 | 3 | 2 | 20 |

- Gate (>= 30% of known pairs at <= 1% false alarms): shift test finds 6/147 = 4%. NOT MET.
- Direction test is uninformative: only 3 flagged sources have a published PA.
- Reason, as far as the data show: 128 of 147 fitted pair sources belong to systems that Gaia
  DR4 already lists as two or more sources, and 124 of 147 have a non-zero double-peak
  fraction. Known pairs are almost all >= 0.2 arcsec, where Gaia resolves or half-resolves them
  and the blended-photocentre model does not apply. 14 of the 19 "Gaia lists 1 source" rows are
  wide pairs (4-12 arcsec) whose companion is simply outside the 3 arcsec match radius.
- Only one benchmark source is a close pair that Gaia lists as a single source:
  J091826.08+351243.1 (0.18 arcsec, candidate star superposition). dchi2 = 1550, shift
  63 +/- 7 mas at PA 82.7 deg; Hubble PA 260.3 deg, i.e. 2.4 deg from the same axis (opposite
  sense, which the PA convention allows). uwe0 = 6.4. One object is not a validation.
- The benchmark is partly circular for the double-peak statistic: many "extra" systems were
  selected by Gaia multi-peak in the first place.
- Formal chi2 p-values are not usable: control dchi2 99th percentile is 46 (9.2 expected for
  2 dof). Permutation p <= 0.01 flags 7/295 controls (2.4%), also above nominal. Thresholds
  must come from control quasars, as arXiv:2612.07042 warned.
- Unexplained and not interpreted: over all 114 pair sources with a PA, fitted (mostly
  noise) directions fall within 30 deg of the published axis less often than chance (28 vs 38).

Injection into real data (`scripts/stage1_inject.py`): shift L*(Fbar/F_i) added to the real
astrometry of the 295 controls with their real light curves, random direction, same threshold.
Recovered: L = 2 mas 2%, 5 mas 10%, 10 mas 30%, 20 mas 75%, 50 mas 98%, 100 mas 100%.
Median direction error of recovered signals 1-4 deg at L >= 10. By brightness at L = 20 mas:
G < 18.5 98%, 18.5-19.5 88%, 19.5-20.2 60%, fainter 36%. Caveat: assumes ideal linear blending.

Positive control on DR4 VIM stars (45 random VIMF solutions, `data/vim_controls.csv`): epoch
all 45 refitted (`scripts/stage1_vim_check.py`, `results/stage1/vim_check.csv`). Our shift vector
agrees with the catalogue for 45 of 45: median amplitude ratio 1.03, median direction
difference 1.3 deg (largest 12.8 deg), same sign in every case, correlation 0.999 (RA) and
1.000 (Dec). Two amplitudes are low (ratios 0.50 and 0.75). This validates the reader, the
sign convention and the fit on real sub-resolution blends, for bright stars (G 11-15) only;
it says nothing about faint-quasar systematics.

Decision needed from the author: stop, or adopt a revised Stage 1 gate that tests the
sub-0.2 arcsec regime (injection recovery plus agreement with DR4 VIM solutions) before any
pre-registration. No pre-registration has been drafted because the gate was not met.

## 2026-12-19 — Gate revised and approved by the author
Rules in `notes/stage1b_gate.md`, approved before any Stage 1b epoch data were downloaded. Planning
showed the original search of ~3,000 random quasars would be expected to find ~0.1-0.2 real pairs, so
the search population is now noisy (RUWE > 1.4) quasars. `scripts/stage1b_test.py dev` reproduces the
planning numbers on the old controls with new random draws: recovery 43% (planning 41%), 1 of 295
controls flagged, 5.9 expected finds. Interpretation fixed in the script before the run: mark 2 counts
flagged sources out of those fitted and stays at 4 even if a few of the 400 have no usable data.

## 2026-12-19 — Stage 1b suspended before any data: the noisy sample is galaxies
- Set N (RUWE > 1.4, redshift_qsoc > 1, CRF4): 399 of 400 are DSC galaxies; 374 have redshift_qsoc
  4.00-4.15, a false pile-up. My cuts trusted redshift_qsoc without a class or redshift-quality cut.
  Set Q (RUWE <= 1.4) is fine: 296 of 300 are DSC quasars.
- Download stopped with 0 files received. No Stage 1b statistic exists. The gate was neither passed nor failed.
- Genuine noisy quasars (`scripts/stage1b_population_check.py`; DSC quasar > 0.5, z > 1, 15 < G < 19.5,
  |b| > 20, |parallax/error| < 5, RUWE > 1.4): none among the ~9,000 such CRF4 quasars sampled; outside
  CRF4 about 50 with ipd_frac_multi_peak <= 2 (3 sampled) and about 300 with any value (19 sampled).
  So the approved test, which needs 400, cannot be run on genuine quasars.
- Consequence for Stage 1: the old controls were also mixed. 270 of 295 are DSC quasars; the 3 flagged by
  the shift test are all DSC galaxies, and they are also the top 3 in the new statistic. On the 270 the
  99th percentile of dchi2 is 16.4, not 46, so the Stage 1 threshold was set too high by the galaxies. Among the 270, the largest
  value of the new statistic is 15.1 (threshold 35), so 0 of 270 are flagged.
- Any new version needs the author's approval.

## 2026-12-19 — Census of noisy quasars replaces Stage 1b
Rules in `notes/census_rules.md`, approved by the author in advance of the text. Full search of all 2,569,093
candidates: 316 pass the Gaia cuts, 14 pass an independent type check, 8 remain away from the Magellanic
Clouds, 5 of them without a Gaia neighbour. The earlier figures (~3,700, then ~300) were wrong: mostly
galaxies, then mostly stars.

## 2026-12-19 — Census waiting on the Gaia archive
- Epoch astrometry received for all 8 census sources and all 300 of Set Q. Epoch photometry: 0 of 308. The
  DataLink service returns HTTP 500 for every photometry request, including a source whose photometry was
  downloaded for Stage 1, so the fault is on the server side.
- `scripts/census_run.py` has not been run and no statistic has been computed for any census or Set Q source.
- **Correction 20 Dec:** the next two lines are wrong. `g_mag` in the astrometry files is one constant value per source (see
  the 18 Dec entry), so it could not have replaced the photometry.
- The epoch astrometry files also carry a G magnitude per transit. It is not used instead: the rules fix the
  Stage 1b test, which uses the epoch photometry fluxes, and no change is allowed after data arrive.
- Project page corrected: the Stage 1 comparison sources were called ordinary quasars, but 25 of 295 are not.

## 2026-12-19 — Photometry route changed, before the census test is run
DataLink still returns HTTP 500 for all epoch photometry. The same DR4 product (epoch_photometry) is also in
ESA's bulk repository, so `scripts/fetch_phot_bulk.py` reads it from there. Check on 8 sources already held
from DataLink: every transit and every column used is identical (8 of 8). Only the download route changes;
the rules, source list and `scripts/census_run.py` are untouched. The script was rehearsed on old Stage 1
controls standing in for the census sources, to catch crashes; no census statistic has been computed.

## 2026-12-20 — Census run once; one source flagged, by a scan-angle effect
- The bulk route was not needed in the end: it failed overnight when the connection dropped, with 0 files written, and DataLink
  recovered in the morning. All 308 photometry files used in the census came from DataLink.
- Result in `notes/census_results.md`. 1 of 8 flagged (2343526055836615168, 49.5), 0 of 296 ordinary quasars. It passes
  the fixed checks, but an exploratory test shows the flag comes from brightness that follows Gaia's scan direction, so
  no brightness-linked shift is claimed.
- 6430756164669198336 is the star V0544 Pav, so 4 possible hidden pairs, not 5.
- The Stage 1 example J0918+3512 has the same scan-angle problem.
- Next step needs the author's decision.

## 2026-12-20 — Scan-direction search: rules fixed before download
The author asked for both a write-up and a scan-direction search. No earlier search of this kind was found (closest: SQUAB, Wu et al. 2022, arXiv:2203.03197, shape
amplitude in EDR3; Gaia DR4 GravLens, separate detections). Rules in `notes/scan_rules.md`, thresholds chosen on a random 5% only.

## 2026-12-20 — Where the scan-direction search and the paper stand
- Search data (95% set) downloading with `scripts/scan_pull.py search` (resumable; rerun the same command if it stopped). When it prints
  DONE, run `scripts/scan_search.py search` ONCE, then look up hidden candidates by hand as the rules say.
- No search result has been looked at. The paper is not written; only Figure 1 exists (`paper/fig_scan.py`).

## 2026-12-20 — Scan-direction search run once
Result in `notes/scan_results.md`: 56 flagged against 24 by chance (mark 1 met), hidden candidates not worse in images (mark 2 not met),
6 hidden verified quasars against 4 by chance. No hidden pair claimed.

## 2026-12-20 — Paper drafted
`paper/main.tex`, AI-drafted and marked as not yet reviewed by the author. Reports both searches, the failed first gate and the errors found.

## 2026-12-20 — Novelty re-check and NED
- New and relevant: Marquart 2026 (doi:10.5281/zenodo.25374000) measures pairs of G < 13 stars at 40-250 mas from the scan-angle dependent shape of the DR4
  epoch images. Same effect, stars only. Now cited. No quasar search of either kind found. Repeat before submission.
- NED gives no redshift or companion for 2343526055836615168. SIMBAD is still down.
- Headline numbers in the paper re-derived from the result files; all agree.
- Idea, not done: fit the epoch images of 2343526055836615168 the same way to measure a separation.

## 2026-12-21 — Epoch-image test run once: two points
- Started at the author's word after a pause. Controls passed and were pushed first (1e42dce); then the target was run once.
- 2343526055836615168 meets every fixed condition for "two point sources": 118 mas, share 0.39. `notes/image_results.md`.
- Exploratory: simulated pairs recovered; Gaia spectrum matches quasars at redshift 2.57; a star as the second point is not excluded. Wording stays "candidate".
- The paper's statement "we find no hidden quasar pair" was changed to fit. SIMBAD still down (page unavailable).

## 2026-12-21 — Blind epoch-image search: rules fixed before download
- The author chose to run the image fit blind on many quasars. Rules in `notes/pair_rules.md`, approved by the author on a summary and pushed (23d2c42)
  before any image of a search source was downloaded. Source list `data/pair_sets.csv`: Set H 9,991, Set R 15,000; 1,500 calibration, 23,491 search.
- New chance control: every source is also fitted with its scan angles shuffled. Rehearsal on the old controls: 8 of 11 doubles are clean pairs with
  real angles, 0 with shuffled; 0 of 148 ordinary quasars and 0 of 19 galaxies either way.
- Measured: DataLink gives about 3 s per source with 6 requests at a time; the bulk repository has no epoch images for faint sources.
- SIMBAD still down (CDS "page unavailable", all mirrors).
- Order: `pull calib` and `fit calib`, then `report calib` fixes the threshold and is pushed; then `pull search`, `fit search`, `report search` ONCE.

## 2026-12-21 — Calibration done; main download restarted once
- Calibration: T = 100, 4 clean pairs in Set H, 0 in Set R, 0 with shuffled angles; 2 of the 4 removed as low-redshift galaxies (`notes/pair_calibration.md`).
- The main download stopped after 760 search sources on a reply from the archive that was cut short (my downloader did not expect a broken line). Fixed
  in `scripts/pair_search.py`: a cut-short reply is asked for again, and a source missing from a reply is asked for alone before "no data" is recorded.
  All 2,260 files already on disk were checked and are complete. Only the download changed; the fit, the rules and the lists are untouched.

## 2026-12-23 — Search moved to a second computer
- The computer slept with its lid closed for about 22 hours on 21-22 Dec. Requests that failed across the sleep were skipped (792 sources) and the fit,
  which took parts in order, waited at part 9 for them. Fixed: the fit takes any part whose images are all on disk. No statistic was read.
- The author then asked for the search to run on another computer. All jobs here were stopped with 8,228 of 23,491 search images on disk and 1,600 sources
  fitted (8 parts, not read). `run_search.sh` runs download, fit, report (once), automatic checks and the completeness test there, and sends the results back.
- Added to the repository for that: the point profile `data/image_lsf.npz` (sha256 350aeed8bbd63c97..., unchanged since the one-source test), and the first
  computer's fit of part 1 (`results/pairs/check_first_computer_part1.csv`). The second computer refits everything and must reproduce part 1
  (`pair_search.py compare`, differences only) before it goes on, because the threshold was fixed here.
- Also added before the search report exists: worker count setting, the completeness step named in the rules (`pair_search.py inject`; 200 sources, each with
  all 24 combinations, seeds fixed), tested on one calibration source. `src/imgfit.py`, the rules, the lists and the threshold are untouched.

## 2026-12-26 — Blind epoch-image search finished: Mark 1 met, Mark 2 not met
- Run on the second computer, 23-25 Dec. 122 clean pairs against 1 with shuffled angles; 65 hidden candidates. `notes/pair_results.md`.
- Chance-star expectation as written: 315, so no evidence for hidden pairs beyond chance stars. The formula over-counts; a direct estimate, labelled
  exploratory, also shows no excess. Its open choices were committed (1bdac8e) before the checked list was read.
- A gap in the rules: Set H was selected from 476,567 quasars by a number that a chance star can raise, so its chance rate is not that of a random sample.
- Hand checks: 15 of 65 have a noted doubt, 9 of them galaxies with false Gaia redshifts near 4-6. SIMBAD still down.
- The automatic checks failed twice on archive errors and were rerun with patient retries; queries and rules unchanged.
- `paper/`, README and the web page are not updated yet: left to the author.

## 2026-12-30 — Paper rewritten, blind search added
- At the author's request `paper/main.tex` follows the shorter, plainer style of the author's own revisions. New title. The blind search is now in it
  (Sec. 3.5, 3.6, Fig. 3 from `paper/fig_blind.py`). The census table and the scan-search figure were cut; they remain in `notes/` and `paper/fig2.pdf`.
- New exploratory numbers, from the tables in `results/pairs/`: 23 of the 45 pairs with a second Gaia entry have a Gaia separation, median absolute
  difference 2.7 mas. 2447877169671787904 (SDSS J0002-0343) is the only one of the 65 with a share above 0.3; chance stars 0.24 among 23,299 fitted,
  scaled to 4.9 among 476,567. Four of the six hidden sources of the scan-direction search are clean pairs in the blind search.
- Novelty check repeated 30 Dec (arXiv listing and web search): no blind search of quasars in DR4 epoch images found. New and now cited: Marquart
  arXiv:2612.32202 (stars, G < 13), Tao arXiv:2612.44364 (one known pair, 0.458 arcsec). Also added: Hernandez, Cooper, Ziegler.
- SIMBAD still down (CDS 404, Harvard 503). The author's review is still open; the "not yet reviewed" line stays until then.

## 2027-01-02 — Author's review
- The author confirmed having read the paper in full and approved it for Zenodo (10.5281/zenodo.25487739). The "not yet reviewed" line was removed; nothing else in the text changed.
