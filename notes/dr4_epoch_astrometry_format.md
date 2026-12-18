# Gaia DR4 epoch astrometry: format, model, access, caveats

Compiled 2026-12-18 from the official DR4 documentation (release 1.0, generated 2026-11-30), the ESA archive help pages, the DR4 known-issues page, arXiv:2612.03167 (Hernandez et al., astrometric solution), arXiv:2612.04623 (astrometric binary processing), the ESA `gaia-supdate` package and the ESA DR4 tutorial notebooks.

Status labels used below:

- **[DOC]** quoted or paraphrased from an official source, URL given.
- **[CODE]** read from the official ESA `gaiasupdate` source code.
- **[TESTED]** checked by me against the live archive on 2026-12-18 (18 Gaia-CRF4 quasars, G = 17 to 20).
- **[INFERRED]** my reading, not stated in the sources.
- **[NOT FOUND]** looked for, not in the sources read.

Service status on 2026-12-18 (about 18:40 local): every documentation page requested returned HTTP 200. The TAP sync endpoint and the DataLink endpoint both returned HTTP 200; the 503 reported earlier in the day did not recur. DataLink was slow: 18 sources of `EPOCH_ASTROMETRY` took about 2.5 minutes in one anonymous call.

Base URL for documentation sections: `https://gea.esac.esa.int/archive/documentation/GDR4/` (abbreviated `GDR4/` below).

---

## 0. The five things code must get right

1. **One row is one FoV transit; the measurements inside it are per CCD.** Array columns have 10 elements: index 0 = SM, indices 1 to 9 = AF1 to AF9. There is no per-transit AL value in the table; you bin it yourself.
2. **`centroid_pos_al` is an absolute along-scan position (mas) relative to a fixed tangent point `(ra0, dec0)`, not a residual.** `(ra0, dec0)` equals the source's ASA position at J2017.5, so for a well-behaved source the values are effectively residuals from that fixed point plus proper motion and parallax.
3. **Time is integer nanoseconds of TCB since J2010.0 = JD 2455197.5 = 2010-01-01T00:00:00 TCB, at Gaia.** Add `obs_time_bary_corr` (ns) to get barycentric time. Reference epoch is J2017.5 = JD 2457936.875 TCB, exactly 7.5 Julian years later.
4. **Use AF only, and only CCDs with `used_by_agis_al = true`, to reproduce the catalogue.** SM errors are badly underestimated.
5. **The catalogue fit is 6-parameter (5 astrometric + pseudocolour with a Gaussian prior of 0.085 um^-1), weighted with `centroid_pos_error_al^2 + agis_source_excess_noise^2`.** With that, my refit matched `gaia_source` to about 0.01 uas in position and to the last printed digit in parallax, proper motion and their errors [TESTED].

---

## 1. `epoch_astrometry` columns

Source: data model section 25.3.1, `GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html` [DOC]. Column list confirmed against a live download (37 columns) [TESTED].

> "The table epoch_astrometry contains one row per source_id-transit_id matching pair. ... The fields corresponding to per-CCD data contain arrays with ten elements in every row. The ten entries are ordered and contain the single entry of the SM CCD followed by the nine entries of the AF1 to AF9 CCDs. For transits in row 4 there is no AF9 CCD and the tenth element will be null in such cases."

> "this table is not available through the main archive TAP interface."

Level key: S = per source (repeated on every row), T = per FoV transit (scalar), C = per CCD (array of 10).

| Column | Type, unit | Level | Meaning |
|---|---|---|---|
| `solution_id` | long | T | Processing provenance id. |
| `source_id` | long | S | Copied from `all_source_astrometry`. |
| `transit_id` | long | T | Unique FoV-transit id. Encodes OBMT, FoV, CCD row, AF1 AC pixel (decoding below). |
| `ra0`, `dec0` | double, deg | S | Tangent point of the local plane; "the celestial reference point from which the local plane coordinates centroid_pos_al and centroid_pos_ac are counted". Same for all transits of a source. |
| `agis_source_excess_noise` | float, mas | S | **Unscaled** AGIS source excess noise. Not the same number as `gaia_source.astrometric_excess_noise`, which is rescaled. |
| `obs_time_tcb` | long[10], ns | C | "TCB moments of the observation events at Gaia expressed in units of nanoseconds since J2010.0 (TCB)." Centre of exposure for that CCD. |
| `obs_time_bary_corr` | float, ns | T | "Barycentric correction ... in the sense of TCB(barycentric)-TCB(at Gaia), calculated for the obsTime of the AF4 CCD". Up to about +-370 s. |
| `scan_pos_angle` | double[10], deg | C | Position angle theta of the scan (convention below). |
| `zeta` | float, deg | T | AC field angle of the reference point (AF4). Only needed to move data to another reference point. |
| `parallax_factor_al` | float, dimensionless | T | f_w = dw/d(parallax), computed at AF4 time. |
| `parallax_factor_ac` | float, dimensionless | T | f_z = dz/d(parallax). |
| `colour_factor_al` | float[10], mas um | C | C_w = dw/d(nu_eff). Includes PSF/LSF colour dependence only. |
| `colour_factor_ac` | float[10] | C | "This field will be empty in DR4." |
| `nu_eff_used_in_astrometry` | float, um^-1 | S | Effective wavenumber assumed in IPD and AGIS. Default 1.43 if no BP/RP. |
| `nu_eff_error` | float, um^-1 | S | Its standard error. Not used as the prior width (0.085 was used). Not the same quantity as `all_source_photometry.nu_eff_error`. |
| `centroid_pos_al` | double[10], mas | C | **AL local plane coordinate w of the image centroid.** The measurement. |
| `centroid_pos_ac` | double[10], mas | C | Observed AC coordinate. "In DR4 this field and its associated error centroid_pos_error_ac will not be available." |
| `calculated_pos_ac` | double[10], mas | C | z computed from the fitted source model and attitude. "This is not based on a real measurement". Never fit to it. |
| `centroid_pos_error_al` | float[10], mas | C | sqrt(sigma_IPD^2 + excess_cal^2). Does not include source excess noise. |
| `centroid_pos_error_ac` | float[10], mas | C | "This field is not available in DR4." |
| `used_by_agis_al` | bool[10] | C | "whether the CCD transit was used in AL by AGIS-DR4". This is the outlier/rejection flag. |
| `used_by_agis_ac` | bool[10] | C | "For DR4 this will always be 'false'." |
| `transit_acq_flags` | short, bit field | T | On-board acquisition: 1D or 2D AF windows, truncation, BP/RP window presence. |
| `transit_proc_flags` | short, bit field | T | IPD strategy (bits 0-3), bias mode, colour used, cosmetics, attitude problems. |
| `ccd_proc_flags` | short[10], bit field | C | IPD result per CCD (bits 0-3; 0 = success), plus cosmic, saturation, odd background, non-target source masked, etc. |
| `multipeak` | bool | T | "the transit is considered as a multi-peak observation, i.e. as having more than one astronomical light source within its CCD windows." |
| `blended` | bool | T | "a different source has been matched to the same peak as the present source". |
| `ipd_error_al` | float[10], mas | C | Centroiding error alone (photon noise). NaN if IPD failed. |
| `ipd_error_ac` | float[10], mas | C | NaN for 1D windows. |
| `g_mag` | float, mag | T | G used in IPD (usually the mean G). NaN for about 4000 sources. |
| `g_class` | byte | T | Window class: 0 (G<11.5, 2D), 1 (11.5-13, 2D), 2 (13-16, 1D), 3 (G>16, small 1D). |
| `gates` | byte[10] | C | Gate per CCD. |
| `source_dist_to_last_ci` | float[10], pixel | C | Distance to last charge injection. |
| `ac_rate` | float, pix/s | T | Mean AC rate over the transit. |
| `sub_pixel_coord` | float[10], pixel | C | AL sub-pixel phase. |
| `mu` | float[10], pixel | C | AC pixel coordinate of the window centre. |

The last seven are "only needed in order to re-apply or re-determine the AGIS calibrations".

### Across-scan data

There is none usable in DR4. `centroid_pos_ac`, `centroid_pos_error_ac` and `colour_factor_ac` are empty and `used_by_agis_ac` is always false. Faint sources (G > 13) have 1D windows anyway. `calculated_pos_ac` is a model prediction. The fit is one-dimensional, along scan.

### Scan angle convention

Section 4.5.1.2, `GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html`, Eq. 4.142, and arXiv:2612.03167 Eq. 48 [DOC]:

```
w =  a sin(theta) + d cos(theta)
z = -a cos(theta) + d sin(theta)
```

with `a` pointing local East (increasing RA, a ~ delta_alpha cos(dec)) and `d` local North. So theta is the position angle of the AL direction measured from North through East: theta = 0 means +w points North, theta = 90 deg means +w points East.

> "The sine and cosine of theta are the derivatives of the along-scan local plane coordinate w with respect to right ascension and declination, respectively."

> "+w is the local direction of increasing field coordinate eta; +z is the local direction of increasing field coordinate zeta" (loosely, +w is the direction the FoV moves on the sky, and the Sun is at z > 0).

theta = atan2(q0'z, -p0'z), where z is the spin axis (paper Eq. 49). Values in the live data are in degrees and span -180 to +180 (observed -179.93 to +179.97) [TESTED]. theta changes by about 5e-6 deg across the CCDs of one transit; the parallax factor is treated as constant over a transit.

### Reference point

> "this reference point is chosen as the mean position (alpha_0, delta_0) at the reference epoch J2017.5, taken from the standard astrometric-parameters solution for the given Gaia source." (section 4.5.1.2)

The local plane is a gnomonic projection, valid to uas accuracy within about 1 arcmin of the tangent point. The LPCs are Gaia-centric geometric positions already corrected for aberration, gravitational light bending, the attitude, the geometric calibration and "all known systematic biases of the astrometric image centroids that depend on the magnitude and colour of the observed light sources".

For a pair of sources each with its own row set, the reference points differ. `gaiasupdate` has a `change_reference_position` module for merging them; the error of the transformation is "marginal (< 1 muas) for shifts less than about 5 arcsec".

### Rejected and outlier observations

- `used_by_agis_al[k]` is the definitive record of what AGIS used. AGIS secondary solutions end with hard 0/1 weights: an observation is rejected if its downweight factor was < 0.2, "a threshold of ... 4.83 on the absolute value of the normalised residual" (paper section 3.6.2).
- SM (index 0) is never used: `used_by_agis_al[0]` was false in all 1567 transit rows of my 18-quasar download [TESTED].
- The table keeps everything for which LPCs could be made, including transits with failed IPD (many nulls) and periods AGIS excluded up front (for example EPSL).
- Known issue in the data model: about 16.4 million `centroid_pos_al` values lie outside the window range, 208 transits exceed 1e9 mas. "simply ignore the very few records where centroid_pos_al is unreasonably large." A few records have `used_by_agis_al` true with no `centroid_pos_al`.
- `ccd_proc_flags & 0x000F == 0` is IPD success; the NSS pipeline's strict filter accepted `ccd_proc_flags` values 0 and 8192 only.

### `transit_id` decoding [DOC]

```
OBMT [ns]  = 204800 * ((transit_id >> 17) & 0x000003FFFFFFFFFF)
FoV        = 1 + ((transit_id >> 15) & 0x03)     # 1 preceding, 2 following
CCD row    = (transit_id >> 12) & 0x07           # 1..7
AF1 AC pix = transit_id & 0x0FFF
```

---

## 2. Model equation for a 5-parameter (really 6-parameter) refit

### Exact form

arXiv:2612.03167 Appendix D.1, Eq. 75 [DOC]:

```
w(t_B) = [ s*a_ep + c*d_ep + tau*(s*pmra + c*pmdec) + f_w(t)*parallax ]
         / [ 1 + tau*mu_r + f_r(t)*parallax ]
         - C_w * dnu_eff
```

- s = sin(theta), c = cos(theta), theta = `scan_pos_angle` (deg).
- tau = t_B - t_ep, with t_B = t + Delta_t = `obs_time_tcb` + `obs_time_bary_corr`.
- t_ep: "for Gaia DR4 is J2017.5 = JD 2457 936.875 (TCB) = 2017 July 2, 09:00:00 (TCB)" (paper section 3.1).
- a_ep, d_ep: offsets (mas) of the source at t_ep from (ra0, dec0) in RA* and Dec. "in the fitting they should come out very close to zero".
- f_w = `parallax_factor_al`. f_r = -Delta_t / 499.004783836156 s (radial parallax factor).
- mu_r = v_r * parallax / A_u, radial proper motion; "set to 0 if v_r is not known".
- C_w = `colour_factor_al`; dnu_eff = pseudocolour - `nu_eff_used_in_astrometry`.

> "For a distant source, the denominator may be set to 1" and the model is then linear.

### Linear form to implement (quasars: denominator = 1)

```
w_k = sin(th_k)*da + cos(th_k)*dd + f_w*plx
      + tau_k*sin(th_k)*pmra + tau_k*cos(th_k)*pmdec
      - colour_factor_al_k * dnu

tau_k [Julian yr] = (obs_time_tcb_k + obs_time_bary_corr) / (365.25 * 86400e9) - 7.5
```

Units: `da`, `dd`, `w` in mas; `plx` in mas; `pmra` (= mu_alpha*), `pmdec` in mas/yr; `dnu` in um^-1.

Time conversion as in `gaiasupdate` [CODE] (`src/gaiasupdate/epoch_astrometry.py`, `set_relative_time`; `constants.py` has `TCB_REFERENCE_EPOCH = Time('2010-01-01T00:00:00', scale='tcb')` and `DR4_REFERENCE_EPOCH = Time('2017.5', format='jyear', scale='tcb')`).

### Weights, selection and prior

Data model, `agis_source_excess_noise` and `centroid_pos_error_al` entries [DOC]:

> "if a user wants to reproduce the released AGIS solution for a given source they should use weights derived from quadratically adding agis_source_excess_noise and centroid_pos_error_al"

```
sigma_tot^2 = sigma_IPD^2 + excess_source^2 + excess_cal^2
            = centroid_pos_error_al^2 + agis_source_excess_noise^2
```

> "The separate agis_source_excess_noise item is needed to enable external users to change the source model, whence excess^2_source from the normal AGIS solution becomes irrelevant, while the other two components of sigma^2_tot remain valid."

So for an alternative model (pair, VIM, orbit): use `centroid_pos_error_al` alone and fit your own jitter.

Recipe that reproduces the catalogue [CODE + TESTED]:

1. Explode the 10-element arrays; keep CCDs with `used_by_agis_al == true` (this drops SM).
2. Drop rows with null `obs_time_bary_corr` or `scan_pos_angle`.
3. Build the 6-column design matrix above.
4. Add a Gaussian prior on `dnu` with sigma = 0.085 um^-1, centred on 0 (add 1/0.085^2 to the normal-matrix diagonal).
5. Weighted least squares, no further outlier rejection.

`gaiasupdate` multiplies `colourFactorAl` by -1e3 and uses a prior of 0.085e-3 nm^-1 internally; that is the same thing as the minus sign and 0.085 um^-1 above.

DR4 has no pure 5-parameter solutions: "Gaia DR4 contains no five-parameter solutions, because the pseudocolour is now always estimated along with the five astrometric parameters" (section 4.6.1). A plain 5-parameter fit will be close to, but not identical with, `gaia_source`.

Expected agreement: "differences of the order of 1 muas (with larger ones in rare cases) should be expected" (paper D.1). The validation team reports the same exercise succeeded (section 19.4.4).

My check [TESTED], 18 CRF4 quasars, example at G = 18.02 (`source_id` 3815153409620017664): refit parallax -0.15398 +- 0.09282 mas against catalogue -0.15398 +- 0.09282; pmra -0.01178 +- 0.06194 against -0.01179 +- 0.06194; number of CCD observations used 781 = `astrometric_n_good_obs_al` 781; da, dd within 0.01 uas of zero; dnu equal to `pseudocolour - nu_eff_used_in_astrometry` to 1e-5. All 18 behaved the same. Script: `/private/tmp/claude-501/s/743170906197/scratchpad/bin/analyse.py` (scratch, may be cleaned up; pure Python, no numpy).

### Official tool

`gaiasupdate`, `pip install gaiasupdate`, https://github.com/esa/gaia-supdate , docs https://esa.github.io/gaia-supdate/ , landing page https://www.cosmos.esa.int/web/gaia/gaia-source-update .

```python
from gaiasupdate.epoch_astrometry import GaiaEpochAstrometryArchive
res = GaiaEpochAstrometryArchive.supdate(df, source_id)   # df = DATAMODEL_GAIA table as pandas
# res['parameters'] = [da*, dd, plx, pmra, pmdec, dnu]; also 'parameters_formal_uncertainty', 'residuals'
```

Tutorial notebooks: https://github.com/esa/gaia-jupyter-notebooks/tree/main/data-release-4-tutorials (`Gaia-DR4_Epoch_Astrometry.ipynb`, `Gaia-DR4-prerelease_analyse_epoch_astrometry.ipynb`).

---

## 3. DataLink access

Sources: https://www.cosmos.esa.int/web/gaia-users/archive/datalink-products , https://www.cosmos.esa.int/web/gaia-users/archive/programmatic-access (Command line access: DataLink), https://www.cosmos.esa.int/web/gaia-users/archive/collaborate (user quotas), `GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_DataLink.html` (section 23.1.2) [DOC].

### Python

```python
from astroquery.gaia import Gaia
# Gaia.login(user=..., password=...)      # optional, raises the batch limit
dl = Gaia.load_data(ids=source_ids,
                    data_release='Gaia DR4',            # default
                    retrieval_type='EPOCH_ASTROMETRY',
                    data_structure='DATAMODEL_GAIA',    # default is 'DATAMODEL_STANDARD'
                    linking_parameter='SOURCE_ID',      # default; or 'TRANSIT_ID'
                    format='votable',                   # default; 'votable_plain', 'fits', 'csv', 'ecsv'
                    dump_to_file=False)
# Result keys (from the ESA notebook):
#   several sources: 'EPOCH_ASTROMETRY_DATAMODEL_GAIA.xml'
#   one source:      'EPOCH_ASTROMETRY_Gaia_DR4_<source_id>_DATAMODEL_GAIA.xml'
df = dl[key][0].to_table().to_pandas()
```

### curl [TESTED, anonymous, HTTP 200]

```
https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID=<id1>,<id2>,...&RELEASE=Gaia+DR4&FORMAT=ECSV&DATA_STRUCTURE=DATAMODEL_GAIA
```

| Parameter | Values | Default |
|---|---|---|
| `RETRIEVAL_TYPE` | `EPOCH_ASTROMETRY` (also `EPOCH_ASTROMETRY_BRIGHT`, `EPOCH_ASTROMETRY_CROWDED_FIELD`, `EPOCH_PHOTOMETRY`, `EPOCH_PHOTOMETRY_CCD`, `EPOCH_IMAGE`, `ALL`, ...) | mandatory on the command line |
| `ID` | source_id, designation (`Gaia+DR4+<id>`), comma list, `id1-id2` range, `job:<job_id>.column`, `user_<name>.<table>.column` | mandatory |
| `RELEASE` | `Gaia+DR4`, `Gaia+DR3`, `Gaia+DR2` | `Gaia+DR4` |
| `LINKING_PARAMETER` | `SOURCE_ID`, `TRANSIT_ID`, `IMAGE_ID` | `SOURCE_ID` |
| `FORMAT` | `VOTABLE`, `VOTABLE_PLAIN`, `FITS`, `CSV`, `ECSV` | `VOTABLE` |
| `DATA_STRUCTURE` | `DATAMODEL_STANDARD`, `DATAMODEL_GAIA` | `DATAMODEL_STANDARD` |

Login for curl: `curl -c cookies.txt -X POST -d username=... -d password=... -L "https://gea.esac.esa.int/data-server/login"`, then `-b cookies.txt`. Product discovery: `https://gea.esac.esa.int/data-server/datalink/links?ID=Gaia+DR4+<source_id>`.

Data structures: `DATAMODEL_GAIA` gives one file for all requested sources, one row per transit, as in section 1. `DATAMODEL_STANDARD` gives one file per source with constant fields moved into metadata; "If no suitable IVOA data model is available for a given product, the DATAMODEL_GAIA structure is used instead". Epoch astrometry is not among the products listed with an IVOA model, so the columns should be the same [INFERRED, not downloaded in that structure].

In ECSV the array columns are JSON-style strings (`"[v0,v1,...,v9]"`, with `null` for missing); in plain VOTable they are whitespace-separated [TESTED].

### Limits

Gaia archive user quotas table [DOC]:

| Item | Anonymous | Authenticated |
|---|---|---|
| Maximum number of sources per query for DataLink | 50 | 5000 |
| Rows returned per TAP query | 50 000 | unlimited |
| Asynchronous query time-out | 1 min | 120 min |
| Synchronous query time-out | 60 s | 60 s |
| Active queries | 100 (shared pool of all anonymous users) | 5 |

> "it is not possible to search for and retrieve the DataLink products associated to more than 5000 sources in one and the same call for registered users (50 sources for anonymous users ...). However, it is possible to overcome this limit programmatically using a sequential download"

The chunking tutorials are `tutorial_datalink_large_samples.ipynb` and `tutorial_datalink_download.ipynb` in the ESA notebooks repository.

Rate limits (requests per minute, daily volume): **[NOT FOUND]** in the pages read. Throughput I saw: 18 sources, 1567 transits, 3.5 MB of plain VOTable in about 150 s anonymous.

### Coverage: faint sources and quasar candidates

> "epoch_astrometry: This table provides the epoch astrometry for all sources treated in the main astrometric processing, in other words: for all sources in the huge all_source_astrometry table." (section 4.5.1.3)

> "The number of epoch astrometry records generated was 129 625 750 708 for 2 793 008 451 sources." (arXiv:2612.03167 section 5.1.3)

There is no magnitude cut. The flag is `gaiadr4.all_source_flags.has_epoch_astrometry`; `in_qso_candidates` is in the same table.

[TESTED] A TAP query for `in_qso_candidates = 'true'` sources with G > 19.5 returned sources from G = 20.1 to 21.1, all with `has_epoch_astrometry = true`. Epoch astrometry downloaded and refitted correctly for CRF4 quasars at G = 17, 18, 19 and 20. I did not count the fraction of `qso_candidates` lacking epoch astrometry; sources that exist only through the source-environment or crowded-field pipelines would not be in `all_source_astrometry` [INFERRED].

Transits in "AGIS gaps" (no final attitude) are absent: `epoch_image` has about 128 million more records than `epoch_astrometry`.

---

## 4. Joining an astrometric transit to its photometry

Join on **(`source_id`, `transit_id`)**.

`epoch_photometry` (DataLink, `RETRIEVAL_TYPE=EPOCH_PHOTOMETRY`, section 25.12.1, `GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html`) is one row per FoV transit and carries `transit_id` with the same definition and bit layout as in `epoch_astrometry` [DOC]. The documentation does not contain a sentence saying "join these two on transit_id"; the shared key is what makes it work [INFERRED], and it does [TESTED]: for 18 quasars, every photometry `transit_id` was present in the astrometry table. Astrometry has a few more transits than photometry (for example 110 against 108, 80 against 75), so use a left join from astrometry and expect some missing fluxes.

Key `epoch_photometry` columns: `g_obs_time` (double, "Barycentric JD in TCB - 2 455 197.5 (day)", averaged over about 9 CCDs), `g_flux`, `g_flux_error` (e-/s), `g_flux_over_error`, `g_mag`, `g_n_obs`, `bp_*`, `rp_*`, `transit_acq_flags`, `transit_proc_flags`, `phot_ccd_proc_flags`.

Time scales agree: (`obs_time_tcb` + `obs_time_bary_corr`) / 86400e9 days is on the same zero point as `g_obs_time`.

CCD-level G fluxes are in `epoch_photometry_ccd` (`EPOCH_PHOTOMETRY_CCD`), also linked by `source_id` and `transit_id`. `vari_epoch_flags` (`EPOCH_FLAGS_VARI`) and `nss_epoch_flags` are further per-epoch DataLink products.

Known issue [DOC, https://www.cosmos.esa.int/web/gaia/dr4-known-issues ]: "The error of the epoch photometry needs to be renormalized. The coefficients needed to renormalize the errors are published as auxliary data". Apply this before using `g_flux_error` in a VIM-type fit.

---

## 5. Known issues and precision

### Per-CCD and per-transit AL precision against G

**[NOT FOUND] as numbers in the documentation.** The only official presentation is a figure: arXiv:2612.03167 Fig. 20 (Appendix A.1), "Precision of along-scan astrometric measurements as a function of magnitude", showing the RSE of post-fit residuals and the median formal DIPD precision. No table.

Values measured by me from the live data [TESTED]: median `centroid_pos_error_al` over AF CCDs with `used_by_agis_al`, for 3 to 5 high-latitude CRF4 quasars per bin. "Per FoV transit" is the inverse-variance combination of the used AF CCDs in a transit (about 9), ignoring any within-transit correlation.

| G | per AF CCD (mas) | per FoV transit (mas) | sources |
|---|---|---|---|
| 17.0 | 0.55 - 0.57 | 0.19 - 0.20 | 3 |
| 18.0 | 0.96 - 1.09 | 0.32 - 0.37 | 5 |
| 19.0 | 1.77 - 2.08 | 0.61 - 0.70 | 5 |
| 20.0 | 3.70 - 4.40 | 1.19 - 1.49 | 5 |

For these sources the normalised residuals of the 6p fit had RSE between 0.95 and 1.03 and chi2/n between 0.91 and 1.13, so the AF errors look honest for isolated point-like quasars. Small sample; treat as indicative.

Official source-level context, section 4.6.1 Table 4.7 [DOC] (six-parameter solutions, median, at G* = 17 / 18 / 19 / 20): parallax uncertainty 0.0503 / 0.089 / 0.171 / 0.372 mas; pmra uncertainty 0.0268 / 0.048 / 0.096 / 0.216 mas/yr; mean FoV transits used 80.2 / 79.0 / 74.3 / 64.1; mean good AL observations 701 / 690 / 649 / 559; fraction flagged `unreliable_astrometry` 1.7 / 3.0 / 5.7 / 16.0 %.

### Error underestimation and renormalisation

- AF, per CCD: Fig. 4.17 text says the SM uncertainties are "clearly underestimated, while for AF this is not the case" (section 4.5.1.4) [DOC].
- SM: "the uncertainty (using this error model) is underestimated by a large factor, especially for G <~ 11" and "it is ... strongly recommended not to use SM centroids whenever this can be avoided". No calibration excess noise exists for SM.
- Source-level formal errors: "the formal uncertainties of the astrometric parameters in Gaia DR4 are generally underestimated by a moderate factor, usually in the range 1.05 to 1.3. This is most directly seen from the distribution of quasar parallaxes" (arXiv:2612.03167 section 7.4). One stated cause: correlated calibration and source excess noise is propagated as if uncorrelated.
- Calibration excess noise: "generally between 50 and 100 muas for G=6 to 16 mag ... and much higher for brighter and fainter sources, especially in some CCDs"; binned by time (60 days), FoV, CCD and 1-mag bins.
- Within-transit scatter: the NSS pipeline rescales per-transit errors by a "transit unit-weight error" (TUWE) only when TUWE > 1.1; about 2.5 % of sources, median factor 1.15, "mostly from blue stars and around G ~ 11.5" (section 11.1.3.2).
- ExoPlanetLab (arXiv:2611.13770, pre-release data, bright stars) found chi2/dof of 1.4 to 9.9 with formal errors, the excess coming from "a few per cent of outliers, up to 46 sigma" already present within a transit, and uses a Student-t likelihood per CCD with a fitted error scale. Not an official DPAC statement.

### Colour- and magnitude-dependent systematics

- LPCs are already corrected for the calibrated magnitude and colour dependence. What is left for the user is the chromatic term through `colour_factor_al` and the pseudocolour. `colour_factor_al` "includes the colour dependence of the PSF/LSF model only, while it ignores the colour dependence of the AGIS calibration".
- NSS processing did not model chromaticity at all ("chromaticity (not yet handled in NSS processing)").
- For a variable-colour object (a quasar), a single mean nu_eff is assumed per source; `transit_proc_flags` bit 8 says whether an epoch colour was used in IPD.
- Parallax bias: median -46 uas for CRF4 sources, "a complicated function of many factors, including the magnitude, colour, and position of the source, as well as its local environment on the sky"; `gaia_source.tentative_parallax_bias` gives the recipe. "systematic errors appear to increase rapidly for fainter sources" beyond G* = 20.
- Large-scale systematics for quasars (paper Table 12): parallax RMS 7 to 8 uas, proper motion 3 to 4 uas/yr on scales above 1 deg.

### Extended and double sources: scan-angle-dependent effects

- Mechanism [DOC, section 11.2.4.1]: "Because Gaia obtains one-dimensional along-scan centroids, the projected position w(t) of an asymmetric source, such as a partially resolved binary, depends systematically on the scan angle psi. Coupling with the scanning law may imprint periodic variations into w(t) associated with the 63-day precession and 1-year orbital cycles".
- DPAC test model (section 11.2.4.1; arXiv:2612.04623 Eqs. 14-15):

```
w(t) = c0 + da sin(psi) + dd cos(psi) + plx f_w(t) + pmra dt sin(psi) + pmdec dt cos(psi)
       + c3 cos(3 psi) + s3 sin(3 psi)
F(t) = F0 + c2 cos(2 psi) + s2 sin(2 psi)
```

  The significances of (c3, s3) and (c2, s2) are `SA_ASTRO_3PSI` and `SA_PHOTO_2PSI`. Solutions with either >= 10 were rejected (>= 5 for orbits with P < 1 yr). Other vetoes: `ipd_gof_harmonic_amplitude` < 2, `ipd_frac_multi_peak` < 10, fewer than 6 multi-peak and fewer than 6 blended transits.
- Per-source statistics are published in TAP table `gaiadr4.spurious_signal` (data model 25.1.2, method in section 15.19): `astro_scanangle_ampl35`, `astro_scanangle_ampl3`, `astro_scanangle_ampl5`, their `_over_error` and `_sig` versions, `astro_scanangle_red_chi2`, `astro_scanangle_f2`, and photometric counterparts `phot_g_scanangle_ampl24` etc. The NSS paper recommends rejecting short-period orbits with `astro_scanangle_ampl35_over_error` > 5. For a hidden-pair search these same columns are a direct signal of elongation, not only a veto [INFERRED].
- Known issue [DOC]: "Some sources classified as quasars or galaxies have systematically large negative parallaxes after correction for the tentative parallax bias ... typically by 100 or more microarcsec" when selected on `astrometric_gof_al`, (BP+RP)/G flux ratio, `sea_env_flag` or `host_galaxy_detected`. "The underlying property seems to be the presence of significant flux from the host galaxy, but the mechanism by which the parallaxes become biased is not understood."
- Known issue [DOC]: variables with dominant periods at scan-law frequencies; an excess of 16.2 % among sources classed variable, and "A low false alarm probability therefore offers no protection against scanning-law related and scan-angle-dependent signals." AGN are named as a class where the scan-law peak can dominate.
- "Proximity bias": parallax bias up to about 13 uas for sources within about 1 arcsec of another, smaller beyond 2 arcsec (paper section 7.5).
- Resolution: minimum separation between two catalogue sources is 0.12 arcsec; many more pairs at 0.15 to 0.6 arcsec than in DR3 (paper section 7.2). Sources within 120 mas are treated as duplicates.
- A quantitative formula for the AL centroid bias of an unresolved pair as a function of separation, flux ratio and scan angle: **[NOT FOUND]**.

---

## 6. VIM solutions and `nss_vim_fl`

Sources: section 11.2.4.4 (`GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html`), data model 25.10.14 (`.../sec_dm_non--single_stars/ssec_dm_nss_vim_fl.html`), arXiv:2612.04623 section 2.5.3 and Appendix B [DOC].

### Models

VIMF, fixed configuration (Eq. 11.11):

```
w(t) = da sin(psi) + dd cos(psi) + plx f_w(t) + pmra dt sin(psi) + pmdec dt cos(psi)
       + sin(psi) (Fbar/F(t) - 1) D_alpha*  +  cos(psi) (Fbar/F(t) - 1) D_delta
```

> "D_alpha* and D_delta are the coordinates of the variable star with respect to the position of the photocentre when the flux F is equal to the reference flux Fbar"

VIML, linear relative motion (Eq. 11.13): replace D_alpha* by (D_alpha* + Ddot_alpha* dt) and D_delta by (D_delta + Ddot_delta dt).

dt = (t_B - t_0)/365.25, years from J2017.5 (Eq. 11.6). F(t) is the G flux of that transit; Fbar is `ref_flux_g`.

Other VIM types live elsewhere: VIMA2 and VIMA4 (accelerated) in `nss_acceleration_astro`, VIMO (orbital) in `nss_two_body_orbit`.

Sign convention trap: the equations call (D_alpha*, D_delta) the position of the variable relative to the reference photocentre, while the data model for `vim_d_ra` says "measured from the variable component" and "The right ascension of the variable component is therefore: ra - vim_d_ra". These read as opposite signs. Check on a known case before interpreting direction [INFERRED from the two quoted texts].

### Processing details

- Input is per-transit binned AL data: AF only, `blended` false, per-transit 3-sigma MAD clipping needing at least 5 CCDs, weighted mean, `obs_time_tcb > 154999999999813535` (drops data before 2014-11-29), `ccd_proc_flags` in {0, 8192} (section 11.1.3.1).
- Variability trigger: sigma_f > 0.01 and chi2_F > 2. The documentation defines sigma_f = sqrt(sum (Fbar/F_i - 1)^2); the paper has sqrt((1/N) sum ...). The two differ by sqrt(N); the paper's form is the plausible one [discrepancy noted].
- Attempted when transits > 8 and visibility periods >= 8 (VIMF); > 11 and >= 11 (VIML).
- Acceptance, both: gof < 25, parallax/error > 10, parallax error < 0.1 mas, significance > 5, DoF >= 30, **G < 15**. VIMF also sigma_f > 0.08; VIML also sigma_f > 0.05 and a position-uncertainty cut < 1.0.
- Reason for the magnitude limit (paper): the flux-uncertainty term "produces spurious VIMF solutions with unrealistically large separations for faint sources. As a consequence, we had to filter out all VIM solutions fainter than G>15."
- Published counts (paper Table 1): VIMF 2 841, VIML 934, VIMO 200, VIMA2 38, VIMA4 89.

### Which sources were processed

Input list of 118 530 288 sources (section 11.2.2): distance-limited (parallax + 2 sigma > 2 mas, parallax > 3 sigma), magnitude-limited (G < 16.5, parallax > 0.1 mas, F2 > 0), AGIS accelerations (G < 18, parallax > 0.5 mas, parallax/error > 20), a special list (ruwe > 1.15, 16.5 < G < 19, parallax + 2 sigma < 2 mas), and black-hole candidates.

### Quasars

**[NOT FOUND]** There is no statement in chapter 11 or in arXiv:2612.04623 that quasars were included or explicitly removed; the words quasar, QSO and AGN do not appear in either with respect to VIM. **[INFERRED]** Quasars are excluded in practice: the input lists require significant positive parallax in almost every branch, and a published VIM needs parallax/error > 10 and G < 15. The one branch without a parallax floor (ruwe > 1.15, 16.5 < G < 19) could admit quasars to the processing, but they cannot pass the VIM acceptance cuts. Section 4.5.1.1 does list "the variability-induced mover (VIM) effect in quasars due to an offset of the quasar from the photocentre of the host galaxy's central star cluster" as an intended user application of epoch astrometry, which implies DPAC did not do it.

### `nss_vim_fl` columns [DOC]

`solution_id`, `source_id`, `solution_type` (VIMF or VIML), `correlations` (upper triangle, column-major; parameter order ra, dec, parallax, pmra, pmdec, vim_d_ra, vim_d_dec, then derivative_vim_d_ra, derivative_vim_d_dec for VIML), `obj_func_value` (chi2), `gof` (F2), `significance`, `efficiency`, `flags` (bit 0 good solution, bit 1 non-random residuals), `rv_used`, `astrometric_jitter` (mas), `astrometric_n_obs_al`, `astrometric_n_good_obs_al`, `ra`, `dec` (deg; position when total flux equals the reference flux), `parallax` (mas), `pmra`, `pmdec` (mas/yr), each with `_error`, `ref_flux_g` (e-/s; "close to (or is) the median flux"), `vim_d_ra`, `vim_d_dec` (mas) with errors, `derivative_vim_d_ra`, `derivative_vim_d_dec` (mas/yr) with errors, `tuwe`, `tuwe_uncertainty_rescaled`.

Errors in this table are "derived from the variance-covariance matrix of the solution, correcting the measurement uncertainties to obtain the goodness-of-fit F2=0".

---

## 7. Tables relevant to quasars

### `gaiadr4.qso_candidates` (TAP; 25.9.10; chapter 17)

> "This table has been constructed with the intention to be complete rather than pure and, as such, it will contain a large fraction of non-genuine extragalactic sources."

Key columns: `source_id`; `gaia_crf_source` (bool, used to define Gaia-CRF4); variability: `vari_best_class_name`, `vari_best_class_prob`, `fractional_variability_g`, `structure_function_index`, `structure_function_index_scatter`, `qso_variability`, `non_qso_variability`, `vari_agn_membership_score`; classification: `classprob_dsc_combmod_quasar`, `classprob_dsc_combmod_galaxy`, `classlabel_dsc`, `classlabel_dsc_joint` (and `_alpha`, `_supp`, `_allos`, `_spec`, `_spec_supp`), `flags_dsc`, `classlabel_oa`, `classlabel_uca`; redshift: `redshift_qsoc` with `_lower`, `_upper`, `redshiftalt_qsoc`, `redshift_qsoc_prob`, `ccfratio_qsoc`, `zscore_qsoc`, `flags_qsoc`, `gmag_qsoc`; morphology: `n_transits_af`, `angular_coverage_af`, `intensity_quasar`, `intensity_hostgalaxy`, `radius_hostgalaxy` (mas), `n_sersic`, `ellipticity_hostgalaxy`, `posangle_hostgalaxy` (deg), `host_galaxy_detected`, `host_galaxy_flag`, `l2_norm`; `source_selection_flags`.

Purer sample (section 17.5.1), 2 919 816 sources, about 54 % of the table:

```sql
SELECT * FROM gaiadr4.qso_candidates
WHERE (gaia_crf_source='true' OR host_galaxy_flag != 4 OR classlabel_dsc_joint='quasar'
       OR vari_best_class_name='AGN' OR fractional_variability_g IS NOT NULL)
```

`posangle_hostgalaxy` and `ellipticity_hostgalaxy` matter for this project: an elongated host gives the same scan-angle signature as a close pair.

### `gaiadr4.gaia_crf4` (TAP; 25.13.2)

`source_id`, `in_crf4` (bool), `source_category` (short; sub-populations such as lensed quasars, quasars with host traces, sources classed as galaxies; the code values are only in the CRF4 paper, not in the data model) [codes NOT FOUND], `in_crf3`, `in_dr3_astrometric_selection`, `source_id_dr3`, `found_in_catalogue` (bit map). About 1.88 million sources were used for the frame rotator and all are in CRF4.

Known issue: `source_id_dr3` is wrong for 10 119 sources.

### `gaiadr4.vari_agn` (TAP; 25.19.1; section 15.6)

`source_id`, `fractional_variability_g`, `structure_function_index`, `structure_function_index_scatter`, `qso_variability`, `non_qso_variability`, plus light-curve statistics: `beyond1std`, `ratio_mid20` to `ratio_mid80`, `linear_trend`, `max_slope`, `stetson_k`, `stetson_l`, `mean_variance`, `eta_e`, `anderson_darling`, `g_skew`, `half_range_g`, and others.

### `gaiadr4.gaia_source_environment` (TAP; 25.17.1)

Sources found by SEAPipe around a parent source. `source_id`, `parent_source_id`, `designation`, `astrometry_origin` (0 = image segregation, position and flux only; 1 = image parameter analysis), `ref_epoch`, `ra`, `dec`, `parallax`, `pmra`, `pmdec` with errors, `astrometric_n_obs`, `astrometric_dof`, `astrometric_chi2`, `phot_g_mean_mag`, `phot_g_n_obs`, `distance_to_parent_source` (mas), `parent_env_flag` (1 = multiple sources; 3 = extended primary with additional sources), `matched_to_parent` (0 no, 1 yes, 2 yes one of several), `matched`, `astrometric_duplicate_source_id`.

Per-source summary flag: `all_source_flags.sea_env_flag` / `gaia_source.sea_env_flag`: 0 single point source, 1 multiple sources, 2 extended primary, 3 extended with companions. `sea_env_flag = 0` removes about 576 million sources from the high-confidence sample.

Known issues: for secondaries, formal errors on parallax and proper motion are "strongly correlated to those of the Primary ... and effectively underestimated"; 21 584 sources have zero proper motion and parallax; 942 spurious sources; erroneous `matched` values.

### Other tables worth joining

- `gaiadr4.all_source_flags`: `has_epoch_astrometry`, `has_epoch_photometry`, `has_epoch_image`, `in_qso_candidates`, `in_galaxy_candidates`, `lens_num_components`, `non_single_star`, `sea_env_flag`, `has_residual_image`.
- `gaiadr4.spurious_signal`: scan-angle statistics, section 5 above.
- `gaia_source` / `all_source_astrometry`: `astrometric_gof_al` (preferred goodness of fit in DR4, replaces ruwe), `astrometric_excess_noise` (rescaled), `ipd_gof_harmonic_amplitude`, `ipd_frac_multi_peak`, `ipd_frac_odd_win`, `ipd_frac_high_gof` (new; "A high percentage could indicate an extended object, an unresolved but elongated double-star image, or similar"), `unreliable_astrometry`, `pseudocolour`, `nu_eff_used_in_astrometry`, `tentative_parallax_bias`, `astrometry_origin`.
- `epoch_image` (DataLink): the raw window samples per transit, the natural follow-up for a candidate pair.
- `qso_morphology_input_list`, `grav_lens_observation`, `grav_lens_outlier` (TAP, carry `transit_id`).

---

## 8. Open items

| Item | Status |
|---|---|
| Tabulated per-CCD or per-transit AL precision against G | Not in docs (figure only). Numbers in section 5 are my own, from 18 quasars. |
| DataLink request-rate or volume limits | Not found. Only the 50 / 5000 sources-per-call quota is documented. |
| Quasars in the VIM processing | Not stated. Excluded in practice by parallax and G < 15 cuts (inferred). |
| Bias formula for unresolved pairs against scan angle | Not found. Only the cos/sin(3 psi) test model and qualitative statements. |
| `gaia_crf4.source_category` code values | Not in the data model; in the CRF4 paper, not read. |
| `DATAMODEL_STANDARD` layout for epoch astrometry | Not downloaded; inferred same columns, one file per source. |
| Sign of `vim_d_ra` / `vim_d_dec` | Data model and equations read as opposite; unresolved. |
| sigma_f definition | Documentation and paper differ by sqrt(N). |
| Fraction of `qso_candidates` without epoch astrometry | Not counted. |
| Within-transit correlation of AF CCD errors | Not quantified in docs; TUWE is DPAC's workaround. My per-transit numbers assume independence. |
| ExoPlanetLab paper | Used only for error-model hints; it does not document the archive format. |
