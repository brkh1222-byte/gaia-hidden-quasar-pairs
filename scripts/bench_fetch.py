"""Stage 1 data: cross-match benchmark targets to Gaia DR4 (all sources within 3 arcsec) and
download epoch astrometry per source via DataLink. Resumable; source ids kept as exact ints."""
import sys, time, json
from pathlib import Path
import pandas as pd, pyvo
ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "bench_epochs"; OUT.mkdir(parents=True, exist_ok=True)
XM = ROOT / "data" / "bench_xmatch.csv"
svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")

def targets():
    a = pd.read_csv(ROOT / "data/benchmark/chen2022_hst.csv"); a["set"] = "chen2022"
    b = pd.read_csv(ROOT / "data/benchmark/extra_doubles.csv"); b["set"] = "extra"
    cols = lambda d: d.rename(columns={c: c.lower() for c in d.columns})
    a, b = cols(a), cols(b)
    def pick(d, names):
        for n in names:
            if n in d: return d[n]
        raise KeyError(names)
    rows = []
    for d in (a, b):
        rows.append(pd.DataFrame({"set": d["set"], "name": pick(d, ["name", "system", "target"]),
                                  "ra": pick(d, ["ra_deg", "ra"]), "dec": pick(d, ["dec_deg", "dec"])}))
    return pd.concat(rows, ignore_index=True).dropna(subset=["ra", "dec"])

def xmatch():
    done = pd.read_csv(XM, dtype={"source_id": "Int64"}) if XM.exists() else pd.DataFrame()
    seen = set(zip(done.get("set", []), done.get("name", [])))
    t = targets(); rows = []
    for i, r in t.iterrows():
        if (r["set"], r["name"]) in seen: continue
        q = ("SELECT source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, ruwe, "
             "astrometric_excess_noise, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, "
             f"DISTANCE(POINT({r.ra:.7f},{r.dec:+.7f}), POINT(ra,dec))*3600 AS sep FROM gaiadr4.gaia_source "
             f"WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({r.ra:.7f},{r.dec:+.7f},{3/3600:.7f})) ORDER BY sep")
        for k in range(5):
            try:
                x = svc.run_sync(q).to_table().to_pandas(); break
            except Exception as e:
                print("retry", r["name"], str(e)[:80], flush=True); time.sleep(20 * (k + 1))
        else:
            continue
        if len(x) == 0:
            x = pd.DataFrame([{"source_id": pd.NA}])
        x["source_id"] = x["source_id"].astype("Int64")
        x.insert(0, "name", r["name"]); x.insert(0, "set", r["set"]); x["n_within_3as"] = x["source_id"].notna().sum()
        rows.append(x)
        if len(rows) % 10 == 0:
            done = pd.concat([done] + rows, ignore_index=True); done.to_csv(XM, index=False); rows = []
            print(len(done), "rows", flush=True)
    if rows:
        done = pd.concat([done] + rows, ignore_index=True); done.to_csv(XM, index=False)
    print("xmatch rows", len(done), "targets", done[["set", "name"]].drop_duplicates().shape[0], "of", len(t))

def epochs(batch=10, rt="EPOCH_ASTROMETRY", OUT=OUT, ids=None):
    OUT.mkdir(parents=True, exist_ok=True)
    from astroquery.gaia import Gaia
    if ids is None:
        ids = [int(s) for s in pd.read_csv(XM, dtype={"source_id": "Int64"}).dropna(subset=["source_id"]).source_id.unique()]
    import os
    if os.environ.get("SHARD"):       # "k/n": this worker takes every n-th id, so workers do not overlap
        k, n = map(int, os.environ["SHARD"].split("/")); ids = ids[k::n]
    ids = [i for i in ids if not (OUT / f"{i}.csv").exists()]
    print("to fetch", len(ids), flush=True)
    for i in range(0, len(ids), batch):
        ch = [j for j in ids[i:i + batch] if not (OUT / f"{j}.csv").exists()]
        if not ch: continue
        for k in range(5):
            try:
                res = Gaia.load_data(ids=ch, data_release="Gaia DR4", retrieval_type=rt,
                                     format="csv", data_structure="DATAMODEL_STANDARD"); break
            except Exception as e:
                print("retry", str(e)[:60].replace("\n", " "), flush=True); time.sleep(30 * (k + 1))
        else:
            continue
        for key, tabs in res.items():
            for tb in tabs:
                df = tb.to_pandas()
                if len(df) and "source_id" in df:
                    sid = int(df["source_id"].iloc[0]); assert sid in ch
                    df.to_csv(OUT / f"{sid}.csv", index=False)
        print("batch", i // batch + 1, "files", len(list(OUT.glob('*.csv'))), flush=True)

if __name__ == "__main__":
    if "xmatch" in sys.argv: xmatch()
    if "epochs" in sys.argv: epochs()
    if "phot" in sys.argv: epochs(rt="EPOCH_PHOTOMETRY", OUT=ROOT / "data" / "bench_phot")
