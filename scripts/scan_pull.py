"""Scan-direction search: catalogue values for Gaia DR4 quasar candidates. Chunked by id, resumable, fails rather than skip a chunk.
  scan_pull.py calib    the random 5% set aside for choosing thresholds (written to data/scan_calib.csv)
  scan_pull.py search   the other 95%; only to be run after notes/scan_rules.md is public (data/scan_search.csv)
Parent: DSC quasar probability > 0.9, redshift_qsoc > 1, Gaia variability class AGN or none."""
import sys, time, glob
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.dataset as ds
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "scripts"))
import bench_fetch as B
MODE = sys.argv[1]; assert MODE in ("calib", "search")
if MODE == "search" and not (R / "notes/scan_rules.md").exists(): sys.exit("rules first")
Q = "source_id redshift_qsoc flags_qsoc zscore_qsoc classprob_dsc_combmod_quasar vari_best_class_name gaia_crf_source host_galaxy_detected".split()
q = ds.dataset(glob.glob(str(R / "data/bulk/QsoCandidates/data/**/*.parquet"), recursive=True)).to_table(columns=Q).to_pandas().drop_duplicates("source_id")
q = q[(q.classprob_dsc_combmod_quasar > 0.9) & (q.redshift_qsoc > 1) & (q.vari_best_class_name.isna() | (q.vari_best_class_name == "AGN"))].sort_values("source_id").reset_index(drop=True)
calib = np.random.default_rng(20261220).random(len(q)) < 0.05
q = q[calib if MODE == "calib" else ~calib].reset_index(drop=True)
C = R / f"data/scan_chunks_{MODE}"; C.mkdir(exist_ok=True); N = 2500
COL = ("g.source_id, g.ra, g.dec, g.l, g.b, g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.parallax_over_error, g.pmra, g.pmra_error, g.pmdec, g.pmdec_error, g.ipd_frac_multi_peak, "
       "g.ipd_gof_harmonic_amplitude, g.ipd_gof_harmonic_phase, g.visibility_periods_used, p.phot_g_harmonic_amplitude, p.phot_g_harmonic_phase, "
       "s.phot_g_scanangle_ampl2, s.phot_g_scanangle_ampl2_over_error, s.phot_g_scanangle_sig2, s.phot_g_corr_ipd, s.phot_g_corr_exf, s.phot_g_n_obs_excl_epsl, s.astro_scanangle_ampl35_over_error")
def get(i):
    f = C / f"{i}.csv"
    if f.exists(): return
    s = (f"SELECT {COL} FROM gaiadr4.gaia_source AS g LEFT JOIN gaiadr4.all_source_photometry AS p ON p.source_id=g.source_id LEFT JOIN gaiadr4.spurious_signal AS s ON s.source_id=g.source_id "
         f"WHERE g.phot_g_mean_mag < 20 AND g.source_id IN ({','.join(map(str, q.source_id[i:i + N]))})")
    for k in range(12):
        try:
            t = B.svc.run_sync(s, maxrec=N + 10).to_table().to_pandas(); t.to_csv(str(f) + ".part", index=False); Path(str(f) + ".part").rename(f); break
        except Exception as e: print("retry", i, str(e)[-80:].replace("\n", " "), flush=True); time.sleep(min(15 * (k + 1), 90))
    if i % (N * 20) == 0: print(time.strftime("%H:%M"), i, "of", len(q), flush=True)
starts = list(range(0, len(q), N))
with ThreadPoolExecutor(3) as e: list(e.map(get, starts))
miss = [i for i in starts if not (C / f"{i}.csv").exists()]
if miss: sys.exit(f"{len(miss)} chunks missing; rerun")
d = pd.concat([pd.read_csv(C / f"{i}.csv", dtype={"source_id": "int64"}) for i in starts]).merge(q, on="source_id"); assert d.source_id.is_unique
d.to_csv(R / f"data/scan_{MODE}.csv", index=False); print("DONE", len(q), "candidates,", len(d), "with G < 20")
