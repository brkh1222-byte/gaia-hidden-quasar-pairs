# Census of noisy quasars: results (run once, 20 Dec 2026)

Rules: `notes/census_rules.md`, pushed 19 Dec before any of these data were downloaded. Test: `scripts/census_run.py`,
unchanged since that push. Tables: `results/census/`. Not peer reviewed.

## 1. Result under the fixed rules

| Gaia DR4 source | Name | Group | Statistic (flag > 35) | Flagged | Half-to-half direction difference | Reach (mas) |
|---|---|---|---|---|---|---|
| 322056271561143680 | LAMOST J0131+3624 | A | 0.3 | no | 69 deg | 20 |
| 5174409201871203584 | SDSS J0246-0825, known lens | A | 4.1 | no | 161 deg | 5 |
| 6287286424275245568 | CTS M15.16 | A | 7.0 | no | 20 deg | 20 |
| 2343526055836615168 | (none) | B | **49.5** | **yes** | 47 deg | see note |
| 2447877169671787904 | SDSS J0002-0343 | B | 1.9 | no | 73 deg | 30 |
| 5016964286439068160 | 2QZ J0127-3037 | B | 27.1 | no | 18 deg | 20 |
| 6113903576706294912 | (Gaia name only) | B | 0.7 | no | 153 deg | 75 |
| 6430756164669198336 | V0544 Pav, **a star, see below** | B | 3.3 | no | 152 deg | not meaningful |

Reach: smallest shift (separation times light share) recovered at least 80% of the time. It has no meaning for a
source that is already flagged.

Ordinary quasars: 0 of 296 flagged (95% upper limit 1.0%), largest statistic 13.0. Injected pairs recovered: 39%
(100-200 mas, flux ratio 0.1-0.3).

Checks on the flagged source, in the fixed order:
1. Gaia lens-component table: one component, the source itself. No companion.
2. Images: Legacy Surveys DR10 shows no separate companion. A two-point fit gave 0.57 arcsec, but the same fit
   "finds" a second point at 0.4-0.6 arcsec beside all 11 ordinary stars tested nearby, so it is an error of the
   survey's point model and is not used. Separations below about 1 arcsec are not excluded by these images.
   Pan-STARRS and SkyMapper images were not examined; they are shallower and no sharper.
3. Literature: no entry in Milliquas, VSX, 2MASS or NVSS, no HST or JWST observation, nothing in a web search. SIMBAD was
   unavailable. NED (checked after the first write-up) lists only a UV-to-visible counterpart, WISEA J003935.48-263238.4, without a redshift. No spectrum is known; quasar type rests on Gaia's classifier and the WISE colour (1.03).
4. Direction in the two halves: 47 deg apart, inside the 60 deg limit.

Under the rules as written the source therefore keeps the label "candidate hidden pair". Section 2 shows that the
reason it was flagged is not the one the test was built for, so **we do not claim a brightness-linked shift in it.**

## 2. Exploratory follow-up (decided after seeing the data)

`scripts/census_followup.py`, `scripts/census_image_check.py`.

- **The flag is caused by Gaia's scan direction.** 81% of the variance of this source's per-visit brightness (beyond a slow trend in time) follows
  the scan angle, with a 0.26 mag amplitude (faint when scanning along position angle 116 deg). The highest share among
  the 296 ordinary quasars is 26%. Removing that part drops the statistic from 49.5 to 0.1; keeping only that part gives 96.9.
- This is a known Gaia effect: fixed pairs closer than about 0.5 arcsec, and extended sources, give scan-angle
  dependent brightness and positions (Holl et al. 2023, A&A 674, A25, arXiv:2212.11971). So the source is probably not a single
  point: a close pair, or an extended or elongated object. These data do not say which, and give no separation.
- The images give a weak hint the same way. The image centre is offset from the Gaia position toward position angle 120-125
  deg in all four bands, close to the 116 deg axis. Compared with 22 ordinary quasars nearby, the size is unusual in i
  (31 mas, others at most 11) and slightly in z (14 mas, others at most 11), but not in r (35 mas, one other also 35) or
  g (62 mas, one other 63; atmospheric refraction shifts blue objects there). This comparison was chosen after seeing the target.
- Two other Group B sources also show more scan-angle dependence than any ordinary quasar: 6113903576706294912 (51%) and
  2447877169671787904 (41%). They were not flagged.
- 5016964286439068160 is below the threshold (27.1). With the scan-angle part removed it is 33.1, still below. Not a candidate.

## 3. Errors found

- **6430756164669198336 is not a quasar.** It is V0544 Pav, an R Coronae Borealis star (VSX), ranging over G = 12.5-20.5.
  Gaia's own variability class in our source list said "RCB" and was overlooked. Group B holds 4 possible hidden pairs, not 5.
- **The shift test does not guard against scan-angle dependent brightness.** None of the 296 ordinary quasars trips it, but
  noisy sources are the ones likely to have this problem, and the false alarm rate for them was never measured.
- **Stage 1 success J0918+3512 (0.18 arcsec) is affected too.** 97% of its brightness variance follows scan angle, and its statistic
  drops from 123.9 to 23.4 when that is removed. It remains a real double, but it is not evidence that the
  brightness-shift method works on quasars. The check on 45 DR4 stellar solutions is not changed by this.

## 4. What this supports

- No hidden quasar pair has been found by the brightness-shift method.
- Gaia DR4 holds very few bright enough, genuine quasars with noisy positions and no listed neighbour: 4 after these cuts.
- One source, 2343526055836615168, probably has structure that Gaia blends. A spectrum and a sharper image (Hubble or
  adaptive optics) would be needed to say what it is.

**Update, 21 Dec 2026:** the epoch images show that 2343526055836615168 is two points 118 mas apart. See `notes/image_results.md`.
