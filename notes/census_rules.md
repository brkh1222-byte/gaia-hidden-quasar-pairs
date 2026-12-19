# Census of noisy quasars: rules (fixed 19 Dec 2026, before any epoch data for these sources were downloaded)

Approval: the author approved the census rules in advance, before this text existed, and has not yet
reviewed it. Earlier estimates given to the author (~300 objects) were wrong; the checked number is 8.

## Who is in
All Gaia DR4 quasar candidates (2,569,093 with DSC quasar probability > 0.5 and redshift_qsoc > 1) with
|b| > 20 deg, RUWE > 1.4, 15 < G < 20, |parallax/error| < 5 and proper motion < 10 mas/yr: 316 sources.
Each was then checked independently. Kept if classified as a quasar in Milliquas, or CatWISE W1-W2 > 0.6
(and no Milliquas redshift < 0.9): 14. Six of those lie near the Magellanic Clouds, where red stars pass the
colour test, and are dropped (12 deg from the LMC, 6 deg from the SMC). **8 remain** (`data/census_list.csv`).
- Group A, 3 sources: Gaia lists a second source within 3 arcsec. Not hidden pairs. One is the known lens
  SDSS J0246-0825. Reported only.
- Group B, 5 sources: no Gaia neighbour within 3 arcsec. The only possible hidden pairs.
  Two of them (2343526055836615168, 6430756164669198336) have no spectrum in Milliquas, and the Gaia redshift of
  6.06 for the second is probably false.

## Test
- Unchanged from `notes/stage1b_gate.md`: robust `dchi2_jit` > 35, >= 25 usable transits. One run.
- Comparison: Set Q of Stage 1b, limited to DSC quasars (296 ordinary quasars, list pushed earlier). It gives
  the false alarm rate for ordinary quasars and the share of injected pairs recovered. No pass mark: with 5
  sources there is nothing to gate. The false alarm rate for noisy single quasars cannot be measured.

## Checks on anything flagged in Group B
In this order: (1) Gaia lens-component table, (2) public survey images (Legacy Surveys, Pan-STARRS or SkyMapper)
for a companion, host galaxy or nearby star, (3) literature search by name, (4) same shift direction in the
first and second half of the visits. A visible companion wider than 0.3 arcsec, or a half-to-half direction difference above
60 deg, removes the candidate status.

## What may be claimed
- Flagged and surviving the checks: "candidate hidden pair", never "discovery" or "confirmed".
- Not flagged: "no brightness-linked shift found", with the size of shift that would have been found.
- Results for all 8 are published whatever they are. No cut or threshold changes after the data arrive;
  anything extra is labelled exploratory.
