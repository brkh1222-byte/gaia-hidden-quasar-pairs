# Decisions and findings log

## 2026-12-18 — Stage 0 findings
- Epoch astrometry is available by DataLink (`EPOCH_ASTROMETRY`) and, for G < 16 only, in bulk
  (Golden_sample). Same columns in both. One row per FoV transit with per-CCD lists.
- `g_mag` in the epoch-astrometry file is one constant value per source, NOT a per-transit
  magnitude. Per-transit flux must come from `EPOCH_PHOTOMETRY`, joined on `transit_id`
  (80 of 80 transits matched for the control star).
- Reader check on control star Gaia DR4 3119477181361693696 (G = 12.4, not a quasar):
  5-parameter refit gives parallax 0.8825 mas vs 0.8832 +/- 0.0073 in gaia_source; chi2 49.2
  for 73 dof; VIM term not significant (p = 0.76). ref_epoch = 2017.5.
- Novelty check: partial overlap (see notes/novelty_check_2026-12-18.md). Per-epoch 1/F
  regression already applied to blazars (Kadlec 2026, Zenodo) and nuclear transients
  (arXiv:2612.10806); no dual/lensed quasar search found.
