# Scan-direction search for hidden quasar pairs: rules (fixed 20 Dec 2026, before the search data were downloaded)

Approval: the author asked for this search on 20 Dec ("go do 1,2") and has not yet reviewed this text.
Origin: the idea comes from the census (`notes/census_results.md`), where the one flagged source turned out to have brightness that
follows Gaia's scan direction. That source and all benchmark sources are marked "seen before" and left out of every count.

## Idea
Gaia reads each object mostly along its scan direction. For two objects closer than about 0.5 arcsec, a scan along the line
joining them gives a worse point-source fit and a fainter brightness than a scan across it (Holl et al. 2023). Gaia DR4 publishes
both effects: `ipd_gof_harmonic_amplitude` (how much the fit quality depends on scan direction) and `phot_g_corr_ipd` (correlation of the
G brightness with that pattern). A pair should give a large amplitude and a **negative** correlation.

## Who is searched
Gaia DR4 quasar candidates with DSC quasar probability > 0.9, redshift_qsoc > 1, variability class AGN or none, 15 < G < 20,
|b| > 20 deg, |parallax/error| <= 5, proper motion <= 10 mas/yr, more than 12 deg from the LMC and 6 deg from the SMC.
A random 5% (seed 20261220; 23,845 after cuts) was used to choose the thresholds. The search uses the other 95%, not looked at.

## Flag
Amplitude > 0.4 and correlation < -0.5. In the calibration 5%: 3 sources. The same amplitude with correlation > +0.5 measures chance
matches, since chance gives both signs equally: 0 in the calibration set. Correlation sign and axis agreement are not independent, so axis
agreement is not used as evidence.

## Checks on every flagged source (scripts/scan_search.py, automatic)
1. Gaia neighbour within 2 arcsec: then it is already resolved by Gaia, not hidden. Counted separately.
2. Type: Milliquas spectroscopic quasar with z > 0.9, or CatWISE W1-W2 > 0.6. Blended stars can imitate a quasar in Gaia, so failing
   this removes the source.
3. Images: Legacy Surveys catalogue (DR10, else DR9) for each flagged source and 5 ordinary quasars matched in brightness, colour and position.
Sources passing 1 and 2 are "hidden candidates". Their survey images and published names are then looked up by hand and any reason
to doubt them is reported.

## What counts as success
- The signal is real if flagged (negative) outnumber chance (positive) with one-sided binomial p < 0.01.
- It marks blended or extended objects if hidden candidates have a larger `rchisq_r` (worse point fit) than their matched quasars, one-sided
  Mann-Whitney p < 0.01. The other image numbers are secondary.
- The weaker tier (amplitude 0.3-0.4) is counted only, with no follow-up.

## What may be claimed
- "Candidate close pair", never "discovery" or "confirmed". The method cannot tell a pair from an elongated host galaxy or jet, or
  a quasar pair from a quasar with a star in front. It gives no separation.
- The share of hidden pairs found is unknown: nearly all known pairs are already split by Gaia. Of the five benchmark pairs closer than 0.8 arcsec
  that Gaia lists as one source, one meets the flag.
- The search runs once. No threshold changes afterwards. All flagged sources are published. Extras are labelled exploratory.
