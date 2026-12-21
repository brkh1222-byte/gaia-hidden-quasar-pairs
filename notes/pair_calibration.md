# Blind epoch-image search: calibration (21 Dec 2026)

Rules: `notes/pair_rules.md`. The 1,500 calibration sources fix the threshold and stay outside every count of the search. Tables: `results/pairs/calib.csv`,
`thresholds.json`, `checks_calib.csv`. Not peer reviewed.

## Threshold
1,494 of 1,500 fitted (6 have fewer than 30 usable visits). No shuffled-angle fit meets conditions 2-4, so **T = 100**, the lower bound in the rules.
Pushed (b1c83ec) before any search source was fitted.

| | Set H (hinted) | Set R (random) |
|---|---|---|
| Fitted | 494 | 1,000 |
| Statistic above 100, real / shuffled angles | 32 / 17 | 8 / 4 |
| ... and pair better than blur by 100, real / shuffled | 26 / 8 | 3 / 0 |
| Clean pair, real / shuffled | **4 / 0** | **0 / 0** |

Most sources that pass the first two conditions fail the others: 15 of the 25 have a fitted separation above 500 mas, where a wider neighbour is the likely cause.

## The four clean pairs (calibration only; they count for nothing in the search)
| Gaia DR4 source | G | Separation (mas) | Share | Automatic checks | Outcome |
|---|---|---|---|---|---|
| 1169498021081385472 | 19.1 | 120 | 0.12 | SDSS J1530+1207, AGN at z = 0.20; a galaxy in the Legacy Surveys; two components in Gaia's lens table | removed: low-redshift galaxy |
| 1403777114004483328 | 19.1 | 129 | 0.06 | SDSS J1559+5125, quasar at z = 0.24; a galaxy in the Legacy Surveys | removed: low-redshift galaxy |
| 2637727810919207296 | 19.2 | 451 | 0.04 | WISE colour 1.41, no spectrum, a point in the Legacy Surveys, single in every Gaia table | hidden candidate |
| 6559789278728734976 | 19.3 | 193 | 0.08 | WISE colour 1.07, no spectrum, a point in the Legacy Surveys, single in every Gaia table | hidden candidate |

- Two of the four are nearby active galaxies to which Gaia gave a false redshift above 1. A bright nucleus in a host galaxy can fit as "two points" better
  than as one blur. The type check removes them, as designed.
- The two that remain have not been checked by hand and have no chance-star estimate yet.
- Near miss, for the record: 2876570633012282112 (SDSS J0018+3610, z = 2.32, one of the four left from the scan-direction search) has statistic 2,123,
  separation 89 mas and share 0.06, but its two halves differ by 17.6 degrees in direction (limit 15). It is not a clean pair under the rules.
