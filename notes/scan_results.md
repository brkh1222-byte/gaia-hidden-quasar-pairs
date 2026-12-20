# Scan-direction search: results (run once, 20 Dec 2026)

Rules: `notes/scan_rules.md`, public before the search data were downloaded; script unchanged since. Tables: `results/scan_search/`.

## Under the fixed rules
452,722 quasar candidates passed the cuts. 56 new sources are flagged; 24 have the opposite sign, which measures chance.

| | Flagged (negative) | Chance (positive) |
|---|---|---|
| All | 56 | 24 |
| Gaia already lists a neighbour within 2 arcsec | 29 | 10 |
| No neighbour | 27 | 14 |
| No neighbour and type verified as quasar | **6** | **4** |

- **Mark 1, is the signal real: met.** 56 against 24, one-sided binomial p = 0.0002 (needed < 0.01).
- **Mark 2, do the hidden candidates look blended in images: not met.** Median `rchisq_r` 3.6 (5 sources with images) against 8.0 for
  matched quasars, p = 0.77.
- Secondary: across all flagged sources with images, 10 of 32 are two objects in the Legacy Surveys, against 4 of 267 matched quasars
  (p = 4e-8), and 29 of 56 have a Gaia neighbour against 1 of 285. Weaker tier: 18 negative, 13 positive.

So the method does pick out real doubles, but mostly ones Gaia or ground images already separate, and most have no verified quasar.
For hidden, verified quasars the count (6) is not above chance (4; one-sided p = 0.38 for 6 of 10).

Caveat found afterwards: the opposite-sign group is not pure chance. 10 of its 24 have a Gaia neighbour (1 of 285 ordinary quasars do), and two of
its 4 hidden verified members are catalogued as extended. It therefore overstates the chance level, and a small number of real hidden pairs among the
6 is not ruled out.

## Hand check of the 6
| Gaia DR4 source | Note | Outcome |
|---|---|---|
| 72072437445357824 | WISE colour only, no spectrum; nothing seen in images | remains |
| 81281710616540160 | 6 usable G transits; 241 mJy NVSS radio source, CRATES J0238+1533 in NED, so probably a blazar; VSX lists it as a suspected variable star ("CV:") | dropped |
| 2447877169671787904 | SDSS J0002-0343, z = 1.39; a census source, already noted there for its scan-angle dependence | remains, not new |
| 2876570633012282112 | SDSS J0018+3610, z = 2.32, G = 17.5; outside the image survey | remains |
| 3788189501857105664 | Red (BP-RP = 1.9), no spectrum; Gaia redshift 4.5 unconfirmed | remains |
| 4804876194319083648 | In the glare of a bright star | dropped |

Gaia's lens table lists no extra component for any of them. SIMBAD was unavailable. NED has a redshift only for J0018+3610 (z = 2.316) among the five checked there (2447877169671787904 was not).

The four that remain meet the rules' wording for "candidate close pair". Since chance alone gives about as many, we do not single out any of
them as likely. The flag needs at least a minimum number of transits; the rules did not set one, which let in the 6-transit source.
