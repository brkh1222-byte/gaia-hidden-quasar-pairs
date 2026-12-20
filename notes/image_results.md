# Epoch-image test of Gaia DR4 2343526055836615168: result (run once, 21 Dec 2026)

Rules: `notes/image_rules.md`, pushed before the fit (commit 17ba85c); the author had not reviewed them. Control results pushed before the target was run
(commit 1e42dce). Files: `results/images/`. Not peer reviewed.

## 1. Controls
| Objects | Number | Outcome |
|---|---|---|
| Ordinary quasars | 148 | highest statistic 72.0 (limit 100); none flagged |
| Known doubles, 0.18-0.32 arcsec | 11 | all "pair"; lowest statistic 2,493 |
| Galaxies | 20 | all "extended"; smallest margin 2,394 |

Two of the 11 doubles (J1453+0529, J0607-0648) have a reduced chi-squared above 2, so the strict "clean pair" label can miss real pairs.
Fitted and published separations differ by 12 mas in the median; the worst case is J2208-3529 (466 against 290 mas).

## 2. Result under the fixed rules: a clean pair, meaning "two point sources"
| Quantity | Value | Rule |
|---|---|---|
| Statistic, pair against point | 9,662 | > 100 and > 72 |
| Pair against extended | better by 2,330 | > 100 |
| Reduced chi-squared, point / pair | 2.86 / 1.01 | < 2 |
| Separation | 118.2 +/- 0.5 mas | 60-500 |
| Direction of the fainter point | 117.1 +/- 0.4 deg (north through east) | |
| Its share of the light | 0.393 +/- 0.003 (0.47 mag fainter) | >= 0.03 |
| First against second half of the visits | 0.2 mas and 0.5 deg apart | < 40 mas, < 15 deg |

64 visits used. Errors come from resampling visits and leave out errors of the point profile.
- Motion of one point relative to the other: east -0.1 +/- 0.6, north -0.5 +/- 0.7 mas per year. None seen.
- With both points fitted, the share of brightness variance that follows the scan direction drops from 79% to 5%. The pair explains the census flag.

## 3. Exploratory checks, chosen after seeing the result
`scripts/image_explore.py`, `scripts/image_context.py`.
- **Simulated pairs.** A second point (118 mas, share 0.39) added to the real data of 24 ordinary quasars comes back at 118.1 mas (scatter 0.2) and
  share 0.390 (scatter 0.003), always as a pair.
- **Size.** If both points may be blurred, the best size is 10 mas, and 15 mas fits worse by 85. Both are compact. Sizes near 10 mas may be a small
  error of the profile.
- **Direction seen elsewhere.** Gaia's catalogue gives 116.3 deg for the scan-angle pattern of the image fit, from the same images. The centre in the Legacy Surveys images
  is offset toward 120-125 deg (`notes/census_results.md`).
- **It contains a quasar.** Gaia gives redshift 2.57, with a warning flag, and some of its sub-classifiers say "star". The stacked
  Gaia spectrum (68 bins) matches 8 quasars at that redshift (chi-squared 57), not 6 quasars at 0.97, Gaia's second choice (156), nor 8 stars of
  similar colour (238). The bumps are where Lyman alpha, C IV and C III] should be. This is not a proper spectroscopic redshift.
- **A star as the second point is not excluded.** Mixing 39% star light into the quasar template fits worse (94 against 57), but
  only 8 stars of one colour range were tried. Field stars alone would give a chance neighbour within 0.2 arcsec for 1.4 in 100,000 sources, which is
  about 6 in the 452,722 sources of the scan-direction search. About 10% of field sources of similar brightness have proper motions below 2 mas per year.

## 4. What this supports
- The source is two compact points 0.12 arcsec apart, at least one of them a quasar. **Candidate** quasar pair, not a confirmed one.
- It can be two quasars (about 0.95 kpc apart if both are at redshift 2.57), one quasar seen twice through a gravitational lens, or a quasar and a star.
- Next: separate spectra of the two points (Hubble or adaptive optics), or at least one ordinary spectrum for the redshift.
- The scan-direction effect did point to this object, though not through the test it was found with. The brightness-shift flag itself remains false.
