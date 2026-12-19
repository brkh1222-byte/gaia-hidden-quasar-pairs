"""Why Set N failed, and how many genuine noisy quasars exist. Catalogue values only, no epoch data.
Genuine = DSC quasar probability > 0.5, redshift_qsoc > 1. Writes results/stage1b_dev/population_check.csv."""
import sys, time, glob
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.dataset as ds
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "scripts"))
import bench_fetch as B
q = ds.dataset(glob.glob(str(R / "data/bulk/QsoCandidates/data/**/*.parquet"), recursive=True)).to_table(
    columns=["source_id", "redshift_qsoc", "classprob_dsc_combmod_quasar", "classprob_dsc_combmod_galaxy", "flags_qsoc", "zscore_qsoc"]).to_pandas().drop_duplicates("source_id")
c = ds.dataset(glob.glob(str(R / "data/bulk/GaiaCrf4/data/*.parquet"))).to_table(columns=["source_id", "in_crf4"]).to_pandas()
q["crf"] = q.source_id.isin(c.source_id[c.in_crf4]); q["pq"] = q.classprob_dsc_combmod_quasar
for nm, f in (("Set N/Q", "data/stage1b_sets.csv"), ("old controls", "data/control_quasars.csv")):
    s = pd.read_csv(R / f).merge(q, on="source_id", how="left", suffixes=("_s", ""))
    s["kind"] = np.where(s.pq > .5, "quasar", np.where(s.classprob_dsc_combmod_galaxy > .5, "galaxy", "other/none"))
    print(nm); print(s.groupby([s.ruwe > 1.4, "kind"]).size().to_string())
    if nm == "old controls": print(s[s.source_id.isin([1551152869454230912, 4934003561439871104, 598913299435509760])][["source_id", "ruwe", "kind", "redshift_qsoc"]].to_string())
g = q[(q.pq > .5) & (q.redshift_qsoc > 1)]; print("genuine z>1 quasars: in CRF4", int(g.crf.sum()), "not in CRF4", int((~g.crf).sum()), flush=True)
out = []
for crf, n in ((True, 60000), (False, 60000)):
    pool = g[g.crf == crf]; s = pool.sample(min(n, len(pool)), random_state=5); P = []
    for i in range(0, len(s), 2000):
        Q = ("SELECT source_id, phot_g_mean_mag AS g, ruwe, ipd_frac_multi_peak AS mp, b, parallax_over_error AS plxsnr FROM gaiadr4.gaia_source WHERE source_id IN (" + ",".join(map(str, s.source_id[i:i + 2000])) + ")")
        for k in range(6):
            try: P.append(B.svc.run_sync(Q, maxrec=5000).to_table().to_pandas()); break
            except Exception as e: print("retry", str(e)[:60], flush=True); time.sleep(15)
    t = pd.concat(P).merge(s, on="source_id"); t["w"] = len(pool) / len(s)  # ids without a gaia_source row (~30% outside CRF4) count as absent
    out.append(t); print("crf", crf, "sampled", len(t), "of", len(pool), flush=True)
t = pd.concat(out); t.drop(columns=["classprob_dsc_combmod_galaxy"]).to_csv(R / "results/stage1b_dev/population_check.csv", index=False)
# G > 15 and |parallax/error| < 5 remove bright foreground stars misclassified as quasars
for G in (19, 19.5, 20):
    for crf in (True, False):
        a = t[(t.crf == crf) & (t.g < G) & (t.b.abs() > 20) & (t.g > 15) & (t.plxsnr.abs() < 5)]; one = a[a.mp <= 2]; noisy = one[one.ruwe > 1.4]
        print(f"G<{G} CRF4={crf}: all {int(a.w.sum())}, mp<=2 {int(one.w.sum())}, RUWE>1.4 {int(noisy.w.sum())} (from {len(noisy)} sampled), RUWE>1.2 {int(one[one.ruwe > 1.2].w.sum())}, RUWE>1.4 any mp {int(a[a.ruwe > 1.4].w.sum())} (from {(a.ruwe > 1.4).sum()})")
