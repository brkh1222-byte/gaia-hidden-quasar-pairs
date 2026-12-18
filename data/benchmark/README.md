# Benchmark: quasars with known high-resolution imaging outcomes

Built 2026-12-18 by `build_benchmark.py` (standard library only; run as
`python -I build_benchmark.py`). Everything in `raw/` is an untrusted download
that is only read as text, never executed.

Rule followed: no value is invented. Every row names its paper and table.
Missing values are empty. Anything computed here sits in a column whose name
contains `derived` (flux ratios from magnitudes, PA wrapped to 0-360, PA from
two published positions) or is labelled in `coord_source` / `coord_note`.

## Files

| File | Rows | Content |
|---|---|---|
| `chen2022_hst.csv` | 84 | All 84 VODKA HST targets of Chen et al. 2022: 45 multiple, 39 single |
| `extra_doubles.csv` | 79 | Other systems with resolved follow-up (62 sub-arcsecond or unresolved-negative rows, 17 wide Gaia-resolved pairs) |
| `build_benchmark.py` | | Rebuilds both CSVs from `raw/` |
| `raw/dl/` | | Original arXiv downloads (`*.src`) |
| `raw/src_<arXiv id>/` | | Each tarball extracted into its own directory |
| `raw/vizier/chen2022_vizier_cfa.tsv` | | VizieR J/ApJ/925/162, table2 + table3 (CfA mirror; the CDS Strasbourg host returned a 404 page) |

## Sources

| Short name | Reference | Tables used |
|---|---|---|
| Chen+2022 | Chen et al. 2022, ApJ 925, 162, arXiv:2108.01672 | Table 2 (84 targets), Table 3 (45 multiples), read from VizieR J/ApJ/925/162 and cross-checked against the arXiv LaTeX (names, multiple flag, G, excess noise, separation, PA and class all agree) |
| Chen+2024 | arXiv:2409.16351 (latest version, source dated June 2025), Gemini/GMOS + HST/STIS spectroscopy | Table 2 (27 targets, 25 of them in Chen+2022) |
| Gross+2024 | arXiv:2409.16363, HST F160W + VLA | Table 1 (20 targets, 18 in Chen+2022), GALFIT Summary table (F160W PSF flux ratios, 9 targets) |
| ERIS | arXiv:2610.27086 | Table 1 (sample, 34 targets), results table (14 dual/lensed), appendix table (18 AGN+star) |
| Scialpi+2024 | arXiv:2305.11850 (VLT/MUSE) | Table 1, two-AGN table, AGN+star table |
| Mannucci+2023 | arXiv:2305.07396 (LBT, Keck/OSIRIS, VLT/ERIS) | summary, LBT, results and comparison tables |
| Ciurlo+2023 | arXiv:2301.03091 (Keck/OSIRIS) | observations and results tables |
| 2603.03042 | arXiv:2603.03042, "Search for quasar pairs with Gaia astrometric data. IV" | Table 1 (17 dual quasars) |

Not used:

- **arXiv:2508.19494 (Euclid Q1 machine-learning search)**: contributes 0 rows. The
  published paper lists candidates only as figures; it has no table of confirmed
  systems with separation and PA. Candidate tables exist only as commented-out
  LaTeX in the source, which is unpublished material and was not used.
- **Mannucci et al. 2022 (arXiv:2203.11234, Nature Astronomy)**: the arXiv
  submission is PDF-only and no PDF text extractor is installed, so no rows were
  taken from it. The file is saved as `raw/src_2203.11234/2203.11234.pdf`.
- The 5 photometric dual-quasar candidates and 143 projected pairs of
  arXiv:2603.03042 are not confirmed physical pairs and were left out.

## `chen2022_hst.csv` columns

| Column | Meaning | Source |
|---|---|---|
| `name`, `short_name` | Full Gaia DR2-based name `Jhhmmss.ss+ddmmss.s`; 4+4 digit short form | Chen+2022 Table 2 |
| `ra_deg`, `dec_deg`, `coord_source` | Degrees decoded from the name (precision about 0.15 arcsec in RA, 0.1 arcsec in Dec). Identical to VizieR `_RA`/`_DE`. The paper has no separate coordinate columns. When Gaia DR2 has two sources the name is the brighter one. | derived from name |
| `ra_deg_chen2024`, `dec_deg_chen2024` | Degrees as published for 25 targets; all agree with the name within 1 arcsec | Chen+2024 Table 2 |
| `z`, `z_is_photometric` | Redshift from Table 2; 1 = photometric (dagger) | Chen+2022 Table 2 |
| `gaia_g_1`, `gaia_g_2` | Gaia DR2 G; second value when DR2 has two sources | Chen+2022 Table 2 |
| `dr2_astrometric_excess_noise_mas_1`, `_2` | Gaia DR2 `astrometric_excess_noise` in mas, same order as G | Chen+2022 Table 2 |
| `n_gaia_dr2_sources` | 1 or 2 (how many G values are listed) | Chen+2022 Table 2 |
| `target_category` | 1 SDSS single, 2 WISE+PS1 single, 3 WISE-only single, 4 SDSS multiple, 5 WISE+PS1 multiple, 6 WISE-only multiple ("single/multiple" = number of Gaia matches) | Chen+2022 Table 2 |
| `hst_outcome` | `multiple` (star flag in Table 2, listed in Table 3) or `single` | Chen+2022 Table 2 |
| `n_hst_components` | Number of F475W magnitudes listed (2, 3 or 4) | Chen+2022 Table 3 |
| `sep_arcsec` | Angular separation | Chen+2022 Table 3 |
| `pa_deg_east_of_north` | Position angle, see convention below | Chen+2022 Table 3 |
| `f475w_mag_1..4`, `f814w_mag_1..4` | HST ST magnitudes per source, in the paper's order | Chen+2022 Table 3 |
| `flux_ratio_f475w_2over1_derived`, `flux_ratio_f814w_2over1_derived` | 10^(-0.4 (m2 - m1)) from the two columns above. Values above 1 mean the second-listed source is brighter in that band. | derived |
| `chen2022_class`, `chen2022_class_spectroscopic` | Best-effort class from HST colours; 1 = bold in the paper (spectroscopically supported) | Chen+2022 Table 3 |
| `chen2024_spec_class`, `chen2024_confirmed`, `chen2024_sep_arcsec` | Spectroscopic class, 1 = bold (confirmed), separation as listed there | Chen+2024 Table 2 |
| `gross2024_class`, `gross2024_z` | Final class (D dual, S single (>=1) quasar, L lensed, star = quasar+star, X inconclusive/not active), redshift listed there | Gross+2024 Table 1 |
| `gross2024_f160w_psf_flux_ratio_1over2` | F160W PSF flux ratio f1/f2 with error | Gross+2024 GALFIT Summary table |
| `updated_class`, `updated_class_source` | One normalised label, see below | rule in this README |
| `source`, `notes` | Tables the row draws on; per-row inconsistencies | |

### `updated_class` rule

1. Chen+2024 confirmed (bold) class, refined to `dual` or `lensed` when Gross+2024 is more specific than "dual/lensed".
2. Otherwise Gross+2024.
3. Otherwise unconfirmed Chen+2024.
4. Otherwise Chen+2022: `single` for HST singles; `candidate_*` when based on HST colours only.

Counts (84 rows): single 39, candidate_star_superposition 13, star_superposition 12,
single_quasar_in_pair 6, quasar_plus_unknown 4, dual 3, lensed 3, inconclusive 2,
star_star 1, candidate_dual_or_lensed 1.

`single_quasar_in_pair` (Gross class S) and `quasar_plus_unknown` are HST-resolved
doubles in which only one quasar is established; the companion is not classified.
For a test of "is the source double on the sky", use `hst_outcome`, not the class.

Counts by original Chen+2022 class (45 multiples): quasar+star 23, dual/lensed quasar 13,
dual quasar 3, quasar+stars 3, triple quasar 1, dual/lensed quasar+star 1, quad lens 1.

Six multiples have `sep_arcsec` below 0.4 (all with one Gaia DR2 source):
J0536+5038 (0.32), J0607-0648 (0.25), J0753+4247 (0.33), J0904+3332 (0.30),
J0918+3512 (0.18), J1613-2644 (0.28). J0748+1910 is exactly 0.40. None of the six
is a confirmed dual or lens.

## `extra_doubles.csv` columns

| Column | Meaning |
|---|---|
| `system` | Name as published |
| `ra_deg`, `dec_deg`, `coord_note` | Degrees; converted from the published sexagesimal value unless the note says "as published" |
| `z` | Redshift from the source table |
| `gaia_g_a`, `gaia_g_b`, `gaia_ipd_frac_multi_peak` | Gaia values as printed in the source table |
| `sep_arcsec` | Published separation (see notes for quads) |
| `pa_deg_published`, `pa_convention` | PA exactly as printed, and its convention |
| `pa_deg_east_of_north_0_360_derived` | Published PA wrapped to 0-360; for 2603.03042 computed from the A and B positions |
| `flux_ratio_b_over_a`, `flux_ratio_note` | Secondary/primary flux ratio and how it was obtained (always derived from published fluxes or magnitudes; band given in the note) |
| `class_published`, `class_norm` | Class text from the paper; normalised label (dual, lensed, dual_or_lensed, candidate_dual, star_superposition, candidate_star_superposition, inconclusive, single) |
| `sub_arcsec` | 1 if separation < 1 arcsec, 0 if not, empty if no separation |
| `instrument`, `source_paper`, `source_table`, `notes` | |

Rows by source: ERIS 34, 2603.03042 17, Scialpi+2024 12, Mannucci+2023 9,
Ciurlo+2023 5 (4 systems; the triple J1608+2716 has two rows), Gross/Chen 2024 2.
By class: dual 34 (17 of them wide), star_superposition 26, lensed 11, inconclusive 3,
candidate_star_superposition 2, single 1, candidate_dual 1, dual_or_lensed 1.
Published PA exists for 33 rows (32 ERIS + J1327+1036). 17 rows have separation below 0.4.

## Position-angle conventions

- **Chen+2022**: "Position Angle between the two brightest sources in degree east of
  north", range 0-360. The paper does not say from which source to which, nor in
  which band "brightest" is ranked (in several pairs the F475W and F814W order
  differs). Gross+2024 reprints the same numbers as "between the primary and
  secondary source in degrees East of North", so brighter to fainter is the likely
  direction, but treat a 180 degree flip as possible until checked on the images.
- **ERIS (2610.27086)**: "measured clockwise from North toward East, calculated from
  the primary component A to the secondary B", column header "N→E", range -180 to
  180. The word "clockwise" matches their figures, which have west to the right; on
  the sky this is the standard North-through-East angle. Negative values are wrapped
  into `pa_deg_east_of_north_0_360_derived`.
- **2603.03042**: no PA published. The derived column is A to B, East of North,
  from the two published positions. A is the paper's label and is not always the
  brighter component.
- **Scialpi+2024, Mannucci+2023, Chen+2024**: no PA published.
- **Ciurlo+2023**: the observing-setup table has a "PA" column that is not defined
  and may be the instrument angle. It is quoted in `notes` only and is not used as a pair PA.

## Known inconsistencies between papers

- **J1649+0812**: Gross+2024 class D (dual quasar); the later revision of Chen+2024
  says quasar (z=1.391) + star, confirmed, and describes the earlier dual claim as a
  cautionary case. `updated_class` = star_superposition.
- **J0241+7801**: Chen+2024 "likely quasar+quasar" (unconfirmed); Gross+2024 S. Chen+2022 colour class was quasar+star.
- **J0841+4825, J1648+4155**: Chen+2024 "dual/lensed" (confirmed); Gross+2024 D. **J0348-4015**: Chen+2024 "dual/lensed"; Gross+2024 L.
- **Chen+2022 class as quoted by Chen+2024** differs from the Chen+2022 table for
  J0749+2255 and J0841+4825 (dual quasar vs dual/lensed), J1711-1611 (dual/lensed
  quasar+star vs dual/lensed) and J1732-1335 (quasar+star vs dual/lensed quasar+star).
- **J1937-1821**: target category 5 in Chen+2022, 2 in Chen+2024.
- **J2218-3322** (quad lens): Chen+2022 Table 2 photo-z 0.35, Table 3 fiducial z 2.0,
  Chen+2024 spectroscopic z 2.512. No separation or PA in Chen+2022; Chen+2024 lists 0.49 arcsec.
- **Redshifts**: Gross+2024 and Chen+2024 replace several photometric redshifts
  (for example J0348-4015 2.4 to 2.633, J0536+5038 1.8 to 1.855, J2050-2947 1.75 to
  1.580). J0841+4825 is 2.949 (Chen+2022, Gross+2024) vs 2.940 (Chen+2024);
  J1732-1335 is 0.292 vs 0.295 (Gross+2024). The `z` column keeps the Chen+2022 value.
- **Magnitudes**: Chen+2022 gives ST magnitudes; Gross+2024 reprints the same
  photometry as AB magnitudes, so the numbers differ by a constant per band. Only the Chen+2022 values are stored.
- **J0322-5515**: two Gaia DR2 sources but one HST source; the second DR2 source is absent in EDR3 (Chen+2022 note).
- **J1314-4912**: the Chen+2022 LaTeX prints the flux standard deviation as "27.617.6" (missing slash); that column is not carried here.
- **J1318-0136**: separation 0.27 (Mannucci+2023) vs 0.30 (ERIS paper). It appears in both source blocks of `extra_doubles.csv`.
- **J0812+2007**: 0.54 (LBT) vs 0.61 (Keck/OSIRIS) within Mannucci+2023.
- **J0007+0053**: AGN+star, 0.78 arcsec in Scialpi+2024; class S, 0.79 arcsec, PA 301.2, z 0.316 (vs 0.318) in Gross+2024.
- **J2301-1906**: "AGN+Unclass." in the ERIS sample table, "Dual AGN cand." in its results table.
- **ERIS quads**: for J0459-0413 and J0602-3852 the "separation" is the radius of the circle enclosing the four images; for J1453+0529 it is the Einstein-ring radius (the footnote misprints the name as J1463+0529).
- **Chen+2024 statistics**: the text quotes both 25 and 27 followed-up targets; the table has 27, of which J1225+4831 and J1327+1036 are not in the Chen+2022 HST sample.

## Caveats for use as a Gaia DR4 test set

- Gaia G and excess noise are DR2 values copied from the papers, not re-queried.
- Coordinates decoded from names are good to about 0.15 arcsec; cross-match to Gaia with a radius of 1 arcsec or more.
- "Single" in HST means no second core at the WFC3 resolution and depth of a short snapshot; it is not proof of no companion.
