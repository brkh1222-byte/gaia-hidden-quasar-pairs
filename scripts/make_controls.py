"""Stage 1 controls: ~300 ordinary CRF4 quasars matched in G to the benchmark, then their epoch
astrometry and photometry. Selection is random (fixed seed) and uses no epoch data."""
import sys, time
from pathlib import Path
import numpy as np, pandas as pd, pyvo
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench_fetch as B
ROOT = B.ROOT; OUTCSV = ROOT / "data/control_quasars.csv"
if not OUTCSV.exists():
    q = ("SELECT TOP 6000 g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.ruwe, g.astrometric_excess_noise, "
         "g.ipd_frac_multi_peak, g.parallax, g.parallax_error, g.pmra, g.pmdec "
         "FROM gaiadr4.gaia_crf4 AS c JOIN gaiadr4.gaia_source AS g ON g.source_id=c.source_id "
         "WHERE g.random_index < 8000000 AND g.phot_g_mean_mag < 20.7 AND ABS(g.b) > 20")
    t = None
    for k in range(8):
        try:
            t = B.svc.run_async(q).to_table().to_pandas(); break
        except Exception as e:
            print("retry", str(e)[:100], flush=True); time.sleep(60)
    if t is None: sys.exit("control query failed")
    t["source_id"] = t.source_id.astype("int64")
    x = pd.read_csv(B.XM, dtype={"source_id": "Int64"}).dropna(subset=["source_id"])
    b = x.sort_values("sep").groupby(["set", "name"]).first().phot_g_mean_mag.dropna().values
    rng = np.random.default_rng(20261218); edges = np.arange(15, 21.01, 0.5); hb, _ = np.histogram(b, edges); pick = []
    for i, n in enumerate(hb):
        pool = t[(t.phot_g_mean_mag >= edges[i]) & (t.phot_g_mean_mag < edges[i + 1])]
        pick.append(pool.sample(min(len(pool), int(round(n * 300 / hb.sum()))), random_state=int(rng.integers(1e9))))
    pd.concat(pick).to_csv(OUTCSV, index=False)
c = pd.read_csv(OUTCSV, dtype={"source_id": "int64"}); print("controls", len(c), flush=True)
ids = [int(s) for s in c.source_id]
B.epochs(ids=ids, OUT=ROOT / "data/control_epochs")
B.epochs(ids=ids, rt="EPOCH_PHOTOMETRY", OUT=ROOT / "data/control_phot")
