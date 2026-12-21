# Blind epoch-image search for close quasar pairs: rules (fixed 21 Dec 2026, before any epoch image of these sources was downloaded)

Approval: the author read a summary of these rules and the rehearsal result and approved them on 21 Dec ("approved, push and start the
calibration download"). Source list: `data/pair_sets.csv`, drawn once.
Origin: the epoch-image test of one source (`notes/image_results.md`) found two points 118 mas apart. The same fit is now run blind on many
quasars. That source, the benchmark sources and the 327 template and control sources are "seen before" and left out of every count.

## Question
How many Gaia DR4 quasars that Gaia lists as one source are two compact points 0.06-0.5 arcsec apart?

## Who is searched (`scripts/pair_search.py lists`, from catalogue tables already on disk)
Same cuts as the scan-direction search (`notes/scan_rules.md`): DSC quasar probability > 0.9, redshift_qsoc > 1, variability class AGN or
none, 15 < G < 20, |b| > 20 deg, |parallax/error| <= 5, proper motion <= 10 mas/yr, away from the Magellanic Clouds. 476,567 sources.
- **Set H (hinted):** every source with `ipd_gof_harmonic_amplitude` > 0.2 (image fit quality depends on scan direction). 9,991 sources.
- **Set R (random):** 15,000 drawn at random (seed 20261221) from all the others. It measures how common pairs are, and what Set H misses.
- **Calibration:** a random 500 of Set H and 1,000 of Set R are downloaded and fitted first. They fix the threshold and are reported
  separately, outside every count. The other 23,491 are the search.

## Fit (`src/imgfit.py`, unchanged since the one-source test)
Point, pair and blur models, as in `notes/image_rules.md`. The point profile is the one built on 21 Dec and is not rebuilt.
A source needs at least 30 usable visits; the rest are reported as not fitted.

## Chance control: shuffled scan angles
Every source is fitted a second time with its scan angles shuffled among its visits (fixed seed per source). A real pair is wider along one sky
direction, so shuffling destroys it. Noise and errors of the point profile survive shuffling. Shuffled fits that pass the flag measure chance.
This control does not cover real structure on the sky that is not a pair (a neighbour's light, a host galaxy, a jet); the checks below do.

Rehearsal on the old controls, no new data (`results/pairs/rehearsal.csv`): the real-angle statistics reproduce the stored control run exactly.

| Old controls | Number | Clean pair, real angles | Clean pair, shuffled | Median statistic, real / shuffled |
|---|---|---|---|---|
| Ordinary quasars | 148 | 0 | 0 | 4.0 / 2.7 (largest 72 / 68) |
| Known doubles | 11 | 8 | 0 | 6,776 / 152 |
| Galaxies | 19 fitted of 20 | 0 | 0 | 3,349 / 3,250 |

The three doubles that are not clean pairs: J1453+0529 and J0607-0648 (reduced chi-squared 5.7 and 2.2) and J2208-3529 (halves 56 mas apart).

## Flag: "clean pair", all of these
1. Statistic (pair against point) above the threshold T.
2. The pair fits better than the blur by more than 100.
3. Fits to the first and second half of the visits agree within 40 mas in separation and 15 degrees in direction (modulo 180 if the share is above 0.4).
4. Share of light at least 0.03, separation 60-500 mas, reduced chi-squared of the pair fit below 2.

T is the larger of 100 and twice the largest shuffled-angle statistic, among calibration sources, that meets conditions 2-4. It is fixed by
`pair_search.py report calib` and pushed before the search set is fitted. Nothing else may change after the calibration is seen.
Sources with a blur statistic above T that prefer the blur by more than 100 are counted as "extended" and not followed up.

## Checks on every clean pair
1. Gaia neighbour within 2 arcsec: counted separately as "Gaia already lists a neighbour".
2. `ipd_frac_multi_peak` > 0: kept, but marked "Gaia saw two peaks", since the multi-peak method (Mannucci et al. 2022) could select it.
3. Type: Milliquas spectroscopic quasar with z > 0.9, or CatWISE W1-W2 > 0.6. Failing this removes the source.
4. By hand: Legacy Surveys images, Gaia lens table, NED, SIMBAD if it is up, and a literature search by name. Any reason for doubt is reported.
Sources passing 1 and 3 are "hidden candidates".
5. Chance star: for each hidden candidate, the expected number of searched sources with an unrelated star at least as bright as the fitted
   second point within the fitted separation. Star density from Gaia counts around 300 random searched sources (Legacy Surveys counts for
   second points fainter than G = 20.5; "not estimated" where there is no coverage).

## What counts as success
- **Mark 1, the method works blind:** clean pairs with real angles outnumber clean pairs with shuffled angles, one-sided binomial p < 0.01.
- **Mark 2, hidden pairs beyond chance stars:** the number of hidden candidates exceeds the summed chance-star expectation, Poisson p < 0.01.
- Reported whatever it is: the share of Set R that are hidden candidates, with a 95% interval, or an upper limit if there are none.
- Completeness, after the search: second points added to 200 random unflagged Set R sources at 60, 90, 120, 180, 250, 350 mas and shares
  0.03, 0.1, 0.2, 0.4 (random direction), refitted from scratch with the same flag.

## What may be claimed
- "Candidate close pair (two point sources)", never "discovery" or "confirmed". Gaia cannot tell two quasars from a lensed quasar or a
  quasar with a star in front; that needs separate spectra.
- If neither mark is met, that is the result, with the upper limit.
- The search report runs once. Every flagged source is published, real and shuffled. Anything extra is labelled exploratory.

## Known limits, stated in advance
- The false alarm rate of the fit was measured on 148 ordinary quasars only (largest statistic 72). The shuffled control replaces that
  small sample; if shuffled fits pass in numbers, the search fails Mark 1 and is reported so.
- Set H was chosen with a Gaia number made from the same images, so its pair rate does not apply to quasars in general. Set R's does.
- Three of 11 known doubles are not clean pairs under this flag (table above), so real pairs can be missed. The flag is not loosened for them.
- Cost: about 3 s per source to download and 3-6 s to fit on this computer, so roughly two days for 25,000 sources.

## Addition, 21 Dec 2026 (after the calibration download began, before any fit result of a new source was read)
From the novelty check (`notes/novelty_check_2026-12-21.md`). Check 1 is widened, which can only remove candidates: a clean pair also counts as
"Gaia already lists a neighbour" if Gaia DR4 has a second entry for it within 2 arcsec in `all_source_astrometry`, `gaia_source_environment`,
`grav_lens_component`, `optical_pair` or `nss_resolved_pair`. Nothing else is changed.
