"""Census parent list: every Gaia DR4 quasar candidate with DSC quasar probability > 0.5 and
redshift_qsoc > 1 that has RUWE > 1.2 and G < 20. Catalogue values only. Loose on purpose; the final
cuts are applied in census_select.py. Chunked by id (the archive aborts big joins at 60 s), resumable,
and it fails rather than skip a chunk. Writes data/census_parent.csv."""
import sys, time, glob
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd, pyarrow.dataset as ds
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "scripts"))
import bench_fetch as B
G = "source_id ra dec b phot_g_mean_mag bp_rp ruwe ipd_frac_multi_peak ipd_gof_harmonic_amplitude ipd_frac_odd_win blended unreliable_astrometry unreliable_g_photometry astrometric_excess_noise astrometric_params visibility_periods_used parallax parallax_error parallax_over_error pmra pmra_error pmdec pmdec_error phot_g_n_obs"
Q = "source_id redshift_qsoc flags_qsoc zscore_qsoc ccfratio_qsoc classprob_dsc_combmod_quasar classprob_dsc_combmod_galaxy classlabel_dsc_joint classlabel_oa vari_best_class_name vari_agn_membership_score gaia_crf_source host_galaxy_detected host_galaxy_flag fractional_variability_g source_selection_flags"
C = R / "data/census_chunks"; C.mkdir(exist_ok=True); N = 4000
q = ds.dataset(glob.glob(str(R / "data/bulk/QsoCandidates/data/**/*.parquet"), recursive=True)).to_table(columns=Q.split()).to_pandas().drop_duplicates("source_id")
q = q[(q.classprob_dsc_combmod_quasar > 0.5) & (q.redshift_qsoc > 1)].sort_values("source_id").reset_index(drop=True)
def get(i):
    f = C / f"{i}.csv"
    if f.exists(): return
    s = ("SELECT " + ", ".join(G.split()) + " FROM gaiadr4.gaia_source WHERE ruwe > 1.2 AND phot_g_mean_mag < 20 AND source_id IN ("
         + ",".join(map(str, q.source_id[i:i + N])) + ")")
    for k in range(10):
        try:
            t = B.svc.run_sync(s, maxrec=5000).to_table().to_pandas(); t.to_csv(str(f) + ".part", index=False); Path(str(f) + ".part").rename(f); break
        except Exception as e: print("retry", i, str(e)[-80:].replace("\n", " "), flush=True); time.sleep(15 * (k + 1))
    if i % 100000 == 0: print(time.strftime("%H:%M"), i, "of", len(q), flush=True)
starts = list(range(0, len(q), N))
with ThreadPoolExecutor(3) as e: list(e.map(get, starts))
miss = [i for i in starts if not (C / f"{i}.csv").exists()]
if miss: sys.exit(f"{len(miss)} chunks missing; rerun")
d = pd.concat([pd.read_csv(C / f"{i}.csv", dtype={"source_id": "int64"}) for i in starts]).merge(q, on="source_id")
assert d.source_id.is_unique
d.to_csv(R / "data/census_parent.csv", index=False); print("DONE", len(q), "checked,", len(d), "rows")
