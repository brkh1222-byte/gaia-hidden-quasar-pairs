# Epoch-image test of Gaia DR4 2343526055836615168: rules

Written and pushed before the model was fitted to this source. The author asked for the test but has not reviewed this text.
Seen beforehand: that 73 visits exist, and the raw numbers of three of them, printed to learn the file format. Nothing was fitted.

## Question
Is the flagged census source two points, one extended object, or neither?

## Method (`src/imgfit.py`, `scripts/image_lsf.py`, `scripts/image_test.py`)
- Data: along-scan profiles (12 samples, 8 detectors per visit). Idea from Marquart (2026, doi:10.5281/zenodo.25374000), who used brighter stars.
- The profile of a single point is measured on 148 ordinary quasars. The outer wings come from Marquart's star library.
- Three models: a point; a pair (offset east, offset north, share of light); an elliptical Gaussian blur (two widths, angle). The last two
  have three parameters each. Every visit has a free position and brightness, so only the image shape counts.
- Statistic: improvement in chi-squared of the pair over the point, scaled by the reduced chi-squared. One detector reading cannot dominate.

## Checks before the target is run
- The other 148 ordinary quasars give the false alarm level. 11 known doubles (0.18-0.32 arcsec) and 20 galaxies test the classification.
- A first look at 11 doubles, 6 galaxies and 15 ordinary quasars was used to check the code. The limits below were chosen after that look.
  Lowest double 2,491; highest ordinary quasar 35; every galaxy prefers the blur by more than 3,000.

## Decision
1. **Not a point** if the pair or the blur statistic is above 100 and above every ordinary quasar.
2. **Pair preferred** if the pair fits better than the blur by more than 100; **extended preferred** if worse by more than 100; otherwise undecided.
3. For a pair, all of these must hold, or it is reported as "not a clean pair":
   - fits to the first and second half of the visits agree within 40 mas in separation and 15 degrees in direction (modulo 180 if the share is above 0.4);
   - the fitted share of light is at least 0.03 and the separation 60-500 mas;
   - the reduced chi-squared of the pair fit is below 2.

Reported whatever they show: separation, direction and share with bootstrap errors (visits resampled); motion of one point relative to the other;
whether the total brightness still follows the scan direction when both points are fitted.

## Wording
A clean pair is "two point sources", nothing more. These data cannot say whether it is two quasars, a lensed quasar, or a quasar and a star.
Published whatever the result. One run; later analysis is marked exploratory.
