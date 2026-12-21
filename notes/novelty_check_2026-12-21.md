# Novelty check, 21 Dec 2026 (before the blind epoch-image search)

Made by a search agent; items were opened unless marked "description only". Not exhaustive: the arXiv search covers submissions to 18 Dec, and
talks or work in review cannot be seen.

## Is anyone running the same search? None found.
| Work | What it does | Overlap |
|---|---|---|
| Hogg & Landa, GitHub davidwhogg/GaiaRLD (created 11 Dec) | Richardson-Lucy combination of DR4 epoch images; a stub, no target stated | Partly: same data, general method |
| Marquart, doi:10.5281/zenodo.25374000 (revised 21 Dec) | Now 423,161 stars with G < 13; quasars not mentioned; says a calibrated profile only comes with DR5 | Same method, stars only |
| Sharma, zenodo.org/records/25208012 (14 Dec, description only) | DR4 epoch astrometry and photometry with Euclid images, lensed or dual quasars at 0.3-2.0 arcsec | Partly: same goal, no epoch images |
| Myung, zenodo.org/records/24754070 (4 Dec, description only) | One known 0.97 arcsec pair with DR4 scan-angle numbers | Minor |
| Cooper, Belokurov & Koposov, arXiv:2611.38152 (27 Nov) | DR3 with DECaLS, 436 candidates at 0.18-1.5 arcsec | None; to cite |

## Gaia DR4 2343526055836615168: no earlier report found
- NED: a WISE entry only, no redshift or class.
- Gaia DR4: one component in `grav_lens_component` (70 observations); no second source in `gaia_source_environment`; not in `optical_pair` or
  `nss_resolved_pair`; no residual image; a Gaia-CRF4 source.
- VizieR (CfA mirror): single in the 2023 Gaia lens table; not in Milliquas v7.2 or v8, nor in GraL. Not in the Cambridge lens database or the Cooper catalogue.
- Not reachable: SIMBAD (CDS and Harvard), VizieR at CDS and four other mirrors. ADS was not queried.

## Points for the framing
- Gaia's own position (Hernandez et al., arXiv:2612.03167, section 5.2; DR4 documentation 4.5.2.2): epoch images are meant for doubles below about
  0.5 arcsec, but quantitative use needs one's own profile calibration and is not supported. It says to consult `gaia_source_environment`, `residual_image`
  and `grav_lens_combination` first. To be quoted in the paper.
- DR4 merges sources within 120 mas as duplicates, so the 118 mas candidate lies below the catalogue's own limit.
- Ziegler et al. (arXiv:2612.17811): DR4 recovers 50% of equal pairs of stars at 0.18 arcsec and lists a few below 0.15. Above about 0.2 arcsec many pairs
  are already separate DR4 entries, so "listed as single" is strongest below that.
- No calibrated point profile is public for G 15-20 (model: Rowell et al., arXiv:2602.20906); this project built its own from 148 quasars.
