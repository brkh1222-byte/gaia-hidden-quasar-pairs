# Stage 1b: revised method gate (approved by the author 19 Dec 2026, before any Stage 1b data were downloaded)

> **SUSPENDED 19 Dec 2026, not run.** Set N is not a quasar sample: Gaia classifies 399 of its 400
> sources as galaxies, most with a false redshift near 4.06. Found from catalogue values after the lists
> were pushed; the download was stopped with no files received, and no test statistic was computed.
> The size (~3,700) and yield (6-12 finds) below are therefore wrong. See `notes/decisions.md`.
> The text below is unchanged from the approved version.

## Why there is a second gate
The Stage 1 gate (find >= 30% of known pairs at <= 1% false alarms) was not met: 6 of 147. Nearly all
known pairs are >= 0.2 arcsec, where Gaia already separates them, so the test did not reach the hidden
regime. This gate was written AFTER seeing that result. Any paper must report the first gate, its
failure and this change. If Stage 1b fails, the project stops; there is no third gate.

## Change to the search itself
The planned blind search of ~3,000 random z > 1 quasars is not viable, whatever the method's quality:
- Double quasars are ~6.2e-4 of luminous quasars at 0.3-3 arcsec (Shen et al. 2023, arXiv:2208.04979).
  Nothing is measured below 0.3 arcsec. Extrapolating to 0.05-0.2 arcsec gives 0.9e-4 (flat) to
  1.9e-4 (power law): 0.3-0.6 pairs in 3,000 quasars, about 0.1-0.2 of them detectable, against ~30
  false alarms at a 1% rate.
- Detectable injected pairs almost always show excess scatter. So search the noisy quasars instead.

New search population: Gaia-CRF4, G < 19.5, redshift_qsoc > 1, |b| > 20 deg, RUWE > 1.4,
ipd_frac_multi_peak <= 2. Estimated size ~3,700 (52 objects in a random 40,000, so +/- 14%).

| Planning estimate | Value |
|---|---|
| Quasars in the parent population (before the RUWE cut) | ~243,000 |
| Hidden pairs at 0.05-0.2 arcsec in it (extrapolated) | 23-46 |
| Average detection efficiency (all injection cells, scatter > 1.4) | 28% |
| Pairs expected to be found, after setting 400 quasars aside | about 6-12 |
| False alarms at a 1% rate | about 33 |

So even a pass means most candidates are false, and image checks (Stage 4) are essential.

## Frozen test
- Statistic: `dchi2_jit` from `varstro.fit_linear(..., robust="huber")` (gain from the brightness-linked
  shift, with extra noise allowed and outliers down-weighted). >= 25 usable transits.
- Flagged if the statistic > 35. Chosen on the 295 old controls, where it flags 1.
- The old controls and the benchmark are development data only and cannot count towards a pass.
- A split-half direction check was tried and dropped: no false alarm removed, ~1/5 of recoveries lost.

## Fresh data (no epoch data downloaded yet)
- Set N: 400 random quasars from the new search population. Permanently removed from the search.
- Set Q: 300 random quasars with the same cuts but RUWE <= 1.4, as hosts for injected pairs.
- Random draw with a fixed seed, excluding every source already used; lists saved before download.
  If fewer than 90% yield a fit, stop and investigate before looking at any statistic.

## Pass marks (all three needed)
1. Recovery: inject pairs at 100, 150 and 200 mas with companions 10% and 30% as bright, both
   components varying, into Set Q. >= 30% flagged with fit scatter > 1.4. (Development: 41%.)
2. False alarms: <= 4 of 400 flagged in Set N. Real pairs in Set N count against us.
3. Yield: pair numbers recomputed with the flat extrapolation and the Set Q efficiency over all
   cells (50-200 mas; 10%, 30%, 100%) give >= 3 expected finds. (Development: about 6.)

Reported without a pass mark: 50 mas, equal-brightness pairs, direction error, and the 45 stars.

## Known weak points
- Mark 2 is the likely failure. Among the old controls only 13 have RUWE > 1.4 and 1 of them is
  flagged (95% range roughly 0.2% to 36%). If the true rate is 0.5% / 1% / 2%, the chance of passing
  is 95% / 63% / 10%. A pass with 4 flagged still allows a true rate up to 2.3% (one-sided 95%).
- Equal-brightness pairs are mostly missed (16% found).
- Injection assumes ideal linear blending and independent, similar variability in both components.
- RUWE is Gaia's value; the scatter in the injections is our own fit's. They are similar, not equal.
- The yield rests on an extrapolation below 0.3 arcsec. It could be wrong by several times.
- CRF4 was selected for well-behaved astrometry and may already exclude some real pairs.

## Order of work after approval
Commit this file and the test script -> draw lists -> download -> run once -> report, pass or fail.
Planning code: `scripts/stage1b_dev.py`, `scripts/stage1b_design.py`; tables in `results/stage1b_dev/`.
