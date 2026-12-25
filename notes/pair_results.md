# Blind epoch-image search: result (25-26 Dec 2026)

Rules: `notes/pair_rules.md`, fixed before any image of a search source was downloaded. The search report ran once. Not peer reviewed; written with an AI assistant.

## Result
| Mark | Outcome |
|---|---|
| 1. The method works blind | **met**: 122 clean pairs with real scan angles, 1 with shuffled (p = 1.2e-35) |
| 2. Hidden pairs beyond chance stars | **not met**: 65 hidden candidates; expectation as defined in the rules 315 (p = 1.0) |

The fit finds real structure on the sky. The search gives **no evidence for hidden quasar pairs beyond quasars with an unrelated star in front**.
The 65 are candidate close pairs (two point sources), nothing more.

## Counts
| | Set H (hinted) | Set R (random) | All |
|---|---|---|---|
| Listed | | | 23,491 |
| Fitted (192 have too few visits) | 9,307 | 13,992 | 23,299 |
| Clean pair, real / shuffled angles | 118 / 1 | 4 / 0 | 122 / 1 |
| Extended | 53 | 9 | 62 |
| Second Gaia entry within 2 arcsec | 42 | 3 | 45 |
| Single in Gaia, fails the type check | | | 12 |
| **Hidden candidates** | **64** | **1** | **65** |

Share of Set R that are hidden candidates: 1 of 13,992 = 0.007%, 95% interval 0.0002% to 0.04%. Set H's share does not apply to quasars in general.

## Completeness (share of added second points recovered)
| Separation (mas) | share 0.03 | 0.10 | 0.20 | 0.40 |
|---|---|---|---|---|
| 60 | 0.00 | 0.18 | 0.47 | 0.40 |
| 90 | 0.07 | 0.95 | 1.00 | 1.00 |
| 120 | 0.26 | 1.00 | 1.00 | 1.00 |
| 180 | 0.46 | 1.00 | 1.00 | 1.00 |
| 250 | 0.36 | 1.00 | 1.00 | 1.00 |
| 350 | 0.28 | 1.00 | 1.00 | 0.99 |

## Chance stars (`scripts/pair_chance.py`, committed before the checked list was read)
300 random searched fields: 5,395 Gaia sources per square degree to G = 20.5; 8,273 survey point sources to r = 22 (271 fields have coverage).
- **As written:** 315. The rule adds up, over candidates, the chance stars expected among all searched sources. The same chance star is counted
  many times, so this is far too high as a count. It is the test that was fixed, and it is not met.
- **Exploratory, a direct count** (star density, flag limits and measured completeness): Set R should yield 5.9 chance stars. It has 4 clean pairs, 3
  already in Gaia, and 1 hidden candidate. No excess.
- **Exploratory, Set H:** it was picked from 476,567 quasars by odd image fits, which a chance star can cause. If every flaggable chance star of the
  parent sample fell in Set H there would be 192; if Set H were like Set R, 4. The 64 lie between, so no excess can be claimed. The rules did not foresee this.

## Hand checks (`results/pairs/hand_checks.csv`)
15 of the 65 have a noted doubt:
- 9 are galaxies in the Legacy Surveys images; Gaia gives them redshifts of 3.9 to 5.9. One is in NED at redshift 0.247. The WISE colour does not remove such sources.
- 3 may be galaxies or are otherwise unlike a point: 4804876194319083648, 1173356477965076224, 5179220561675125504.
- 3901013344919952384: redshift 0.65 in NED. 6176314772972166912: also passes with shuffled angles.
- 2603344471706536960: listed with two components in a 2023 Gaia lens table, so not new.

The other 50 (49 in Set H, 1 in Set R) have no noted doubt; 19 have a published redshift (not all spectroscopic).
Removing the 15 after seeing the images is exploratory; it does not change either mark.

Smallest separations with a published quasar redshift (a star this close is least likely, but the choice was made after seeing the list):

| Gaia DR4 source | Name | z | G | Separation (mas) | Share |
|---|---|---|---|---|---|
| 2626374700527307136 | 3C 446 | 1.40 | 18.5 | 63 | 0.09 |
| 3886235496326362368 | SDSS J104620.30+154631.1 | 1.07 | 18.6 | 90 | 0.07 |
| 2447877169671787904 | SDSS J000252.60-034345.1 | 1.39 | 19.4 | 93 | 0.35 |
| 38360311425840256 | PKS 0353+12 | 1.62 | 18.4 | 100 | 0.07 |
| 766279825543072512 | FBQS J114130.1+381351 | 1.02 | 17.4 | 101 | 0.04 |

3C 446 is a strongly variable blazar, close to the 60 mas limit where the fit is weakest; treat it with extra care.

## Not done or incomplete
- SIMBAD was down. The Sloan DR16 spectra query timed out. Two published pair catalogues (J/A+A/680/A53, J/ApJS/274/2) are not in the mirror used.
- Name searches covered 16 candidates with quasar names and found no earlier report as a close pair. A web search can miss names inside tables.
- NED has no entry within 3 arcsec for 6168020538289619840 and 6202632958172828288.
- No spectra of the separate points exist. Two quasars, a lensed quasar and a quasar with a star in front cannot be told apart here.

## How it was run
Second computer (Apple M3); its fits of the first 200 sources equal the first computer's exactly. The automatic checks failed twice on Gaia archive
errors (503). They were then run through a wrapper that waits, retries and keeps each answer; `scripts/pair_checks.py`, its queries and the rules were unchanged.
