"""Stage 1 controls: ~300 ordinary CRF4 quasars matched in G to the benchmark, then their epoch
astrometry and photometry. Selection is random (fixed seed) and uses no epoch data."""
import sys, time
from pathlib import Path
import numpy as np, pandas as pd, pyvo
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench_fetch as B
ROOT = B.ROOT; OUTCSV = ROOT / "data/control_quasars.csv"
if not OUTCSV.exists():
    # The CRF4 x gaia_source join timed out on the archive (18 Dec 2026), so draw random CRF4 ids from the
    # local bulk copy (data/bulk/GaiaCrf4) and fetch their gaia_source rows by id.
    import glob, pyarrow.dataset as ds
    from astropy.coordinates import SkyCoord
    crf = ds.dataset(glob.glob(str(ROOT / "data/bulk/GaiaCrf4/data/*.parquet"))).to_table(columns=["source_id", "in_crf4"]).to_pandas()
    crf = crf[crf.in_crf4.astype(bool)] if crf.in_crf4.dtype != object else crf
    draw = crf.source_id.sample(4000, random_state=20261218).astype("int64").tolist()
    parts = []
    for i in range(0, len(draw), 400):
        q = ("SELECT source_id, ra, dec, phot_g_mean_mag, ruwe, astrometric_excess_noise, ipd_frac_multi_peak, "
             "parallax, parallax_error, pmra, pmdec FROM gaiadr4.gaia_source WHERE source_id IN (" + ",".join(map(str, draw[i:i + 400])) + ")")
        for k in range(6):
            try:
                parts.append(B.svc.run_sync(q).to_table().to_pandas()); break
            except Exception as e:
                print("retry", str(e)[:100], flush=True); time.sleep(30)
        print("rows", sum(map(len, parts)), flush=True)
    if not parts: sys.exit("control query failed")
    t = pd.concat(parts, ignore_index=True)
    gb = SkyCoord(t.ra.values, t.dec.values, unit="deg").galactic.b.deg
    t = t[(abs(gb) > 20) & (t.phot_g_mean_mag < 20.7)]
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
