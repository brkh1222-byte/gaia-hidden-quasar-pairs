"""Stage 1b: draw Set N (400, RUWE > 1.4) and Set Q (300, RUWE <= 1.4) at random from Gaia-CRF4.
Uses catalogue values only. Writes data/stage1b_sets.csv; refuses to overwrite it."""
import sys, time, glob
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.dataset as ds
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "scripts"))
import bench_fetch as B
OUT = R / "data/stage1b_sets.csv"; SEED = 20261219; NN, NQ = 400, 300
if OUT.exists(): sys.exit("lists already drawn")
crf = ds.dataset(glob.glob(str(R / "data/bulk/GaiaCrf4/data/*.parquet"))).to_table(columns=["source_id", "in_crf4"]).to_pandas()
z = ds.dataset(glob.glob(str(R / "data/bulk/QsoCandidates/data/**/*.parquet"), recursive=True)).to_table(columns=["source_id", "redshift_qsoc"]).to_pandas()
p = crf[crf.in_crf4].merge(z, on="source_id"); p = p[p.redshift_qsoc > 1].drop_duplicates("source_id")
used = set()
for f in ("control_quasars", "bench_xmatch", "vim_controls"):
    used |= set(pd.read_csv(R / f"data/{f}.csv", dtype={"source_id": "Int64"}).source_id.dropna().astype("int64"))
p = p[~p.source_id.isin(used)].sort_values("source_id").sample(frac=1, random_state=SEED).reset_index(drop=True)
print("CRF4 with z > 1, unused:", len(p), flush=True)
# walk through the randomly ordered list until both sets are full: the first ones that pass the cuts are a random draw
got = []; nN = nQ = seen = 0
for i in range(0, len(p), 2000):
    ids = p.source_id[i:i + 2000].tolist()
    q = ("SELECT source_id, ra, dec, b, phot_g_mean_mag, ruwe, ipd_frac_multi_peak FROM gaiadr4.gaia_source WHERE source_id IN (" + ",".join(map(str, ids)) + ")")
    for k in range(8):
        try: t = B.svc.run_sync(q, maxrec=5000).to_table().to_pandas(); break
        except Exception as e: print("retry", str(e)[:80], flush=True); time.sleep(20)
    else: sys.exit("archive query failed; nothing written")      # never skip a block silently
    t["source_id"] = t.source_id.astype("int64"); seen += len(t)
    t = p[i:i + 2000].merge(t, on="source_id")                    # keeps the random order
    t = t[(t.phot_g_mean_mag < 19.5) & (t.b.abs() > 20) & (t.ipd_frac_multi_peak <= 2) & t.ruwe.notna()]
    t["set"] = np.where(t.ruwe > 1.4, "N", "Q"); got.append(t)
    nN += (t.set == "N").sum(); nQ += (t.set == "Q").sum()
    if i % 20000 == 0: print(seen, "checked; N", nN, "Q", nQ, flush=True)
    if nN >= NN and nQ >= NQ: break
g = pd.concat(got); s = pd.concat([g[g.set == "N"].head(NN), g[g.set == "Q"].head(NQ)])
assert (s.set == "N").sum() == NN and (s.set == "Q").sum() == NQ and s.source_id.is_unique
s.drop(columns="in_crf4").to_csv(OUT, index=False)
print("checked", seen, "of", len(p), "| noisy found", nN, "| implied search population", round(nN * len(p) / seen), "| parent", round((nN + nQ) * len(p) / seen))
