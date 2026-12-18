# Novelty check: per-epoch varstrometry of quasars with Gaia DR4 (run 2026-12-18)

**VERDICT: PARTIAL OVERLAP.**

The per-epoch flux-photocentre regression (along-scan residual linear in 1/F, with direction) HAS already been applied to Gaia DR4 epoch astrometry of AGN, but only to blazars (jet/core localisation) and to nuclear transients in galaxies. I found NO paper, preprint, Zenodo record or GitHub repository that uses it as a search for unresolved dual or lensed quasars, and no DR4 VIM (`nss_vim_fl`) solutions applied to quasars. The science goal (finding hidden pairs/lenses, on a large quasar sample, mostly fainter than G = 16) appears open; the method itself is no longer new and must be cited.

Limits of this check: DR4 is 16 days old; arXiv was queried through its API up to listing 2612.29xxx (17 Dec). ADS was not queried directly (no API access); conference talks, ATels, and papers in review are invisible. Absence of a hit is "not found", not "does not exist".

---

## A. Closest hits (full text read unless marked)

### 1. Kadlec 2026, "Localizing Blazar Optical Cores Relative to VLBI with Exact 1/F Gaia DR4 Epoch Varstrometry" -- CLOSEST METHOD OVERLAP
- URL: https://zenodo.org/records/24881271 (DOI 10.5281/zenodo.24881271, uploaded 2026-12-06). Read: the manuscript `.tex` inside the replication zip.
- Status: Zenodo only. Record says "Kadlec (2026, ApJL)" but I found no arXiv entry and no journal record; treat as an unrefereed, self-archived manuscript. Single author (Masaryk University).
- What it did: joins DR4 `EpochAstrometryGoldenSample` transits to `EpochPhotometry`, fits along-scan residuals with the exact two-component 1/F(t) centroid model (plus chromatic and G = 13/16 window-class terms), compares with a linear-in-flux model, and extrapolates 1/F -> 0 to locate the optical core relative to VLBI. Calibrates the sign convention on eight DR4 `nss_vim_fl` binaries and three Cepheids; uses 40 isolated pulsators as null controls.
- Sample: G <= 16.0 only. About 10-15 bright blazars, 45 MOJAVE AGN, and 63 radio-quiet quasars as a control (0/63 at >= 3 sigma).
- Overlap: same statistic and same data products as our project (1/F regression per transit, direction test). Different target and question: jets in blazars, not dual/lensed quasars. It states explicitly that bright lensed quasars (Q2237+0305, RXJ1131-1231) are fainter than G = 16 and so outside the bulk golden sample (reachable via DataLink). Its radio-quiet-quasar null result (0/63) is a relevant prior for us.
- Same author, same day: Cepheid VIM record https://zenodo.org/records/24881199 (description only read).

### 2. Majumdar, Wyrzykowski & Gromadzki 2026, "Optically dark or optically missed? Gaia DR4 constraints on infrared- and radio-selected nuclear transients"
- URL: https://arxiv.org/abs/2612.10806 (7 Dec 2026). Full text read.
- What it did: per-transit along-scan centroids modelled as static position + scan-angle harmonics (host photocentre) + an offset vector multiplied by the fraction of G flux contributed by the flare; linear least squares gives the flare position relative to the quiescent photocentre.
- Sample: 319 IR/radio/coronal-line selected galaxy nuclei; 21 flares, offsets mostly < 25 mas.
- Overlap: same flux-fraction regressor on DR4 epoch astrometry, including the scan-angle harmonic terms we will also need for extended hosts. Target is transients in galaxies, not quasars. No mention of dual AGN or varstrometry.

### 3. Liao et al. 2026, "Probing the optical astrometric stability of ICRF3 AGN with Gaia DR4 epoch astrometry"
- URL: https://arxiv.org/abs/2612.07042 (2 Dec 2026). Full text read.
- What it did: refits along-scan CCD measurements of 3113 ICRF3 S/X AGN with quadratic (acceleration) terms; careful null calibration. Median fitted acceleration 0.157 mas/yr^2, no individual detection secure.
- Overlap: DR4 epoch astrometry of AGN, and it names varying flux ratios of unresolved components (cites Hwang 2020) as a possible cause. It does NOT use epoch photometry and does NOT correlate position with flux; it defers source classification to "further work". Important methodological warning for us: bootstrap and cluster-robust p-values were miscalibrated because of correlations between Gaia observations.

### 4. Wu et al. 2026, "Testing the temporal stability of the optical-radio celestial reference frame tie with Gaia DR4 and VLBI time series"
- URL: https://arxiv.org/abs/2612.04810 (3 Dec 2026). Full text read.
- What it did: 2.00 million along-scan observations of 3112 quasars binned into annual positions, compared with VLBI series; frame orientation/glide stability.
- Overlap: DR4 epoch astrometry on quasars, but global reference-frame work; no flux information used. Shows per-source jitter from bright blazars has to be down-weighted.

### 5. Galluccio et al. 2026, "Gaia DR4: A catalogue of sources around quasars to search for strongly lensed quasars" (GravLens, 2nd generation)
- URL: https://arxiv.org/abs/2612.05683 (3 Dec 2026). Full text read (keyword-targeted).
- What it did: clusters Gaia transit-level detections around 4.6 million quasars/candidates to recover RESOLVED close components; uses photometric time series of the separate components for correlated variability and time delays; 63 high-confidence lens candidates.
- Overlap: same science goal (lensed/close quasar companions) and same parent sample, but it works on components that Gaia detects separately. It says its clustering has a known limitation for unresolved sources. Our unresolved regime (below Gaia's ~0.2 arcsec along-scan resolution) is complementary. We must cross-match our candidates against `grav_lens_component`.

### 6. Plavin 2026, "Gaia Sees Blazars Move: Locating Optical Flares Using Astrometry" -- pre-DR4 forecast
- URL: https://arxiv.org/abs/2603.26662 (27 Mar 2026). Abstract, intro and model section read.
- What it did: DR3 proper motions + DR3 epoch photometry of blazars; in 60 of 74 sources rising flux moves the centroid upstream. Two-component model (constant + variable flux). Has an appendix "Predictions for Gaia DR4" and says DR4 per-epoch astrometry will allow direct tests of the centroid-flux relation.
- Overlap: predicts exactly the per-epoch test, for blazars. Cite as forecast.

## B. DR4 collaboration / pipeline papers checked

- Arenou et al. 2026, "Gaia DR4: Astrometric Binary Processing", https://arxiv.org/abs/2612.04623. Full text read (keyword-targeted). VIM models (VIMF, VIML, VIMA2/4, VIMO) are stellar-binary models. Input list is distance-limited (500 pc) / magnitude-limited / acceleration-selected, 118.5 million sources. Counts: VIMF 2841, VIML 934, VIMO 200. All VIM solutions at the faint end were filtered out (text: "filter out all VIM solutions fainter than G>15"). No mention of quasars/AGN. Conclusion: `nss_vim_fl` contains essentially no quasars and nobody has applied it to AGN in the pipeline.
- Gaia Collaboration (Brown et al.) 2026, "Gaia DR4. Content and Properties", https://arxiv.org/abs/2612.06191. Keyword-targeted read. Five million quasar candidates; "a few thousand" VIM solutions; no quasar varstrometry.
- Hernandez et al. 2026, "Gaia DR4: The astrometric solution", https://arxiv.org/abs/2612.03167. Keyword-targeted read. Lists "variability-induced motion" as an intended use of epoch astrometry in general terms; epoch images recommended for sources more complex than a point source. No quasar application.
- Gaia Collaboration (Klioner et al.) 2026, "Global patterns in the quasar proper motions" (Gaia-CRF4, 2,827,696 quasars), https://arxiv.org/abs/2612.06165. Keyword-targeted read. Proper-motion patterns only; no epoch-level or variability analysis.
- Carnerero et al. 2026, "The second Gaia catalogue of variable AGN" (GLEAN2, 1,966,371 objects), https://arxiv.org/abs/2612.02681. Keyword-targeted read. Photometric variability only; astrometric parameters used as selection cuts. Useful as our variable-quasar parent sample.
- Gaia Collaboration (Raiteri et al.) 2026, "Time delays in lensed quasars", https://arxiv.org/abs/2612.02659. Abstract only. Resolved images of known lenses, light curves only.
- Harrison et al. 2026, "Source environment analysis", https://arxiv.org/abs/2612.03779. Abstract only. Finds close companions from images; a contaminant/cross-check resource (`sea_env_flag`).
- Ducourant et al. 2026, "Surface brightness profiles of galaxies and the host galaxies of quasars", https://arxiv.org/abs/2612.16503. Abstract only. 167,880 quasar hosts at z < 0.4: use to veto extended-host false positives.

## C. Method papers using the same idea on stars (DR4)

- Decin et al. 2026, AGB stars, https://arxiv.org/abs/2612.08306. Abstract read; method detail (epoch photometry used directly as VIM regressor) seen only in a search snippet: unverified.
- Sivkova et al. 2026, `vimbinary` simulations, https://arxiv.org/abs/2611.14690; Decin et al. 2026 (paper II), https://arxiv.org/abs/2608.30641. Abstracts only.

## D. Earlier theory / forecast papers to cite

- Hwang, Shen, Zakamska & Liu 2020 (VODKA methodology, DR2), https://arxiv.org/abs/1908.02292. Full text checked. Explicit forecast: "With future Gaia releases that provide time series of photocenter and light curves, we will be able to refine the selection by computing RMS directly from time series and by cross-correlating photocenter and flux variability." This is the direct statement of our project idea by the VODKA team, so expect them to be working on it.
- Springer & Ofek 2021, "Measuring time delays: II. Using observations of the unresolved flux and astrometry", https://arxiv.org/abs/2101.11024. Abstract read. Formalism for detecting unresolved lensed quasars from combined flux + centre-of-light time series (ground-based), including time delay; claims sensitivity below 0.1 arcsec separation.
- Popovic et al. 2012, photocentre variability from quasar inner structure, https://arxiv.org/abs/1109.3659. Abstract read. Single-quasar astrophysical false-positive channel.
- Uppal et al. 2024, astrometric jitter in Pan-STARRS for offset AGN, https://arxiv.org/abs/2405.11026. Abstract read. Varstrometry adapted to ground-based epoch data.
- Mannucci et al. 2022, Gaia Multi-Peak method, https://arxiv.org/abs/2203.11234. Abstract read. Competing Gaia route to sub-arcsec dual/lensed AGN.
- Laguna-Miralles et al. 2026, QUELLS, https://arxiv.org/abs/2611.38153. Abstract + keyword-targeted read. Unresolved lenses from light-curve echoes only (ZTF + Gaia DR3 G); names Gaia DR4 as follow-up; no astrometry.
- Liao et al. 2025, "Characterizing the astrometric quality of AGNs in Gaia-CRF3", https://arxiv.org/abs/2511.02204. Abstract read. Attributes CRF3 astrometric outliers to dual/lensed quasars.
- Contaldi & Mentasti 2026, https://arxiv.org/abs/2612.00258. Abstract read. Used the June 2026 DR4 pre-release epoch astrometry (12 sources, 3 quasars: these numbers are from a search snippet, unverified) only to calibrate a simulator for a GW forecast.
- Unverified (snippet only, page returned 403): an A&A 2024 paper (DOI 10.1051/0004-6361/202348888) reportedly using epoch-level detections from the Gaia Focused Product Release on 3.8 million quasars to find 8 dual AGN candidates.

## E. Other things found

- GitHub: `slopdealer/space-dealer-dr4-xray-lensed-quasars` (https://github.com/slopdealer/space-dealer-dr4-xray-lensed-quasars, 7 Dec 2026). README read. Audit of resolved pairs in the DR4 `grav_lens_component` table; no epoch astrometry. Not an overlap.
- GitHub repository searches for varstrometry / DR4 quasar epoch astrometry: 0 results.
- Data-access facts picked up (from the Kadlec manuscript, not checked against primary DR4 documentation): bulk-downloadable `EpochAstrometryGoldenSample` is limited to G <= 16.0; fainter sources need DataLink. Wu et al. and Liao et al. did obtain epoch astrometry for ~3100 ICRF3 quasars.

## F. Queries run

arXiv API (export.arxiv.org, sorted by submission date):
`all:varstrometry`; `"epoch astrometry" AND quasar`; `"variability-induced" AND Gaia`; `"Gaia DR4" AND quasar`; `"Gaia DR4" AND "dual AGN"` (0); `"astrometric jitter" AND quasar`; `"Gaia DR4" AND "epoch astrometry"`; `"Gaia DR4" AND AGN`; `"Gaia DR4" AND lensed`; `Gaia AND "dual quasar"`; `Gaia AND photocentre AND quasar` (0); `Gaia AND photocenter AND AGN`; `"Gaia DR4" AND "binary quasar"` (0); `"epoch astrometry" AND AGN`; `Gaia AND "astrometric variability" AND quasar`; `"Gaia DR4" AND "excess noise"`; `Gaia AND "along-scan" AND quasar`; `ti:"Gaia Data Release 4"` (all ~65 titles listed); `au:Kadlec_R AND Gaia` (0); `blazar AND "Gaia DR4"`; `au:Secrest AND au:Lambert`; `Gaia AND "dual AGN" AND epoch` (0); `Gaia AND quasar AND photocenter AND variability`; `"Gaia multi-peak"`; `varstrometry AND epoch`; `"Gaia DR4" AND "astrometric excess noise" AND quasar` (0); `Gaia AND DR4 AND dual AND quasar` (0); `"time-domain astrometry" AND quasar` (0).

Zenodo API: `varstrometry`; `"epoch varstrometry"`; `varstrometry Gaia DR4`; `blazar Gaia DR4 epoch`; `Gaia DR4 quasar epoch astrometry`; `Gaia DR4 dual AGN`; `variability-induced motion quasar Gaia`; `quasar "Gaia DR4" photocentre flux`; `"Gaia DR4" AGN astrometry epoch`; `"Gaia DR4" lensed quasar`.

GitHub repository search: `varstrometry`; `gaia dr4 quasar epoch astrometry`; `gaia dr4 dual agn`; `gaia epoch astrometry varstrometry quasar`; `gaia dr4 variability induced motion`.

Web search: "varstrometry Gaia DR4 epoch astrometry quasars dual AGN"; "Gaia DR4 epoch astrometry quasar photocentre flux correlation variability-induced motion"; "Gaia DR4 variability-induced mover VIM quasars AGN nss_vim_fl"; "arXiv December 2026 Gaia DR4 lensed quasar epoch astrometry along-scan"; forecast query with Springer/Ofek terms; "varstrometry DR4 OR epoch astrometry quasar dual 2026 per-transit photocenter light curve correlation"; "Gaia DR4 quasars epoch astrometry dual OR binary OR lensed quasar candidates photocentre brightness correlation".

Not done: direct ADS full-text search, Gaia DR4 online documentation pages, conference programmes.
