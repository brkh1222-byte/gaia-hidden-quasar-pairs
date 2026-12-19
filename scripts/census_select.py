"""Census selection from data/census_parent.csv, with an independent object-type check on every source.
Catalogue values only. Writes data/census_checked.csv (all sources passing the Gaia cuts, with type evidence).
Type check : Milliquas v8 (VizieR VII/294, 1.5 arcsec) and CatWISE2020 (IRSA, 2 arcsec).
Usage: census_select.py [parent.csv out.csv]"""
import sys, time
from pathlib import Path
import numpy as np, pandas as pd, astropy.units as u
from astropy.table import Table
from astroquery.vizier import Vizier
R = Path(__file__).resolve().parent.parent
src = Path(sys.argv[1]) if len(sys.argv) > 1 else R / "data/census_parent.csv"
out = Path(sys.argv[2]) if len(sys.argv) > 2 else R / "data/census_checked.csv"
d = pd.read_csv(src, dtype={"source_id": "int64"}); print("parent", len(d))
steps = [("|b| > 20", d.b.abs() > 20), ("RUWE > 1.4", d.ruwe > 1.4), ("15 < G < 20", d.phot_g_mean_mag.between(15, 20)),
         ("|parallax/error| < 5", d.parallax_over_error.abs() < 5), ("proper motion < 10 mas/yr", np.hypot(d.pmra, d.pmdec) < 10)]
m = np.ones(len(d), bool)
for n, c in steps: m &= c.values; print(f"{n:28s} {m.sum()}")
a = d[m].reset_index(drop=True)
def vz(cat, cols, rad):
    parts = []; v = Vizier(columns=cols + ["+_r"], vizier_server="vizier.cfa.harvard.edu", row_limit=-1, timeout=120)
    for i in range(0, len(a), 40):
        t = Table({"_RAJ2000": a.ra[i:i + 40].values * u.deg, "_DEJ2000": a.dec[i:i + 40].values * u.deg})
        for k in range(6):
            try: r = v.query_region(t, radius=rad * u.arcsec, catalog=cat); break
            except Exception as e: print("retry", cat, str(e)[:70], flush=True); time.sleep(10 * (k + 1))
        else: sys.exit("catalogue check failed; nothing written")
        if len(r): x = r[0].to_pandas(); x["row"] = x["_q"] - 1 + i; parts.append(x)
    return pd.concat(parts).sort_values("_r").drop_duplicates("row").set_index("row")
cache = R / "data/census_mq_raw.csv"
mq = pd.read_csv(cache, index_col="row") if cache.exists() and len(sys.argv) < 3 else vz("VII/294", ["Name", "Type", "z", "Rmag"], 1.5); mq.to_csv(cache)
import pyvo                                            # CatWISE2020 from IRSA (the VizieR mirror stalls on it)
irsa = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP"); P = []
for i in range(0, len(a), 100):
    up = Table({"rid": np.arange(i, min(i + 100, len(a))), "ura": a.ra[i:i + 100].values, "udec": a.dec[i:i + 100].values})
    q = ("SELECT u.rid, c.ra, c.dec, c.w1mpro_pm, c.w2mpro_pm FROM TAP_UPLOAD.t AS u, catwise_2020 AS c "
         f"WHERE CONTAINS(POINT('ICRS', c.ra, c.dec), CIRCLE('ICRS', u.ura, u.udec, {2/3600:.7f})) = 1")
    for k in range(6):
        try: P.append(irsa.run_sync(q, uploads={"t": up}).to_table().to_pandas()); break
        except Exception as e: print("retry irsa", str(e)[:200], flush=True); time.sleep(10 * (k + 1))
    else: sys.exit("CatWISE check failed; nothing written")
from astropy.coordinates import SkyCoord
w = pd.concat(P).astype(float).reset_index(drop=True); j, sep, _ = SkyCoord(a.ra.values * u.deg, a.dec.values * u.deg).match_to_catalog_sky(SkyCoord(w.ra.values * u.deg, w.dec.values * u.deg))
cw = w.iloc[j].reset_index(drop=True).rename(columns={"w1mpro_pm": "W1mproPM", "w2mpro_pm": "W2mproPM"}); cw.loc[sep.arcsec > 2.0, ["W1mproPM", "W2mproPM"]] = np.nan
a["mq_name"] = mq.Name.astype(str).reindex(a.index); a["mq_type"] = mq.Type.astype(str).str.strip().reindex(a.index); a["mq_z"] = pd.to_numeric(mq.z, errors="coerce").reindex(a.index)
a["w1w2"] = (cw.W1mproPM - cw.W2mproPM).reindex(a.index)
a["spec_quasar"] = a.mq_type.str[0].isin(["Q", "A", "B"])     # Milliquas capital letter = classified object; q/a = photometric candidate
a["z_ok"] = ~(a.spec_quasar & (a.mq_z < 0.9))
a["verified"] = a.z_ok & (a.spec_quasar | (a.w1w2 > 0.6))
a.to_csv(out, index=False)
print("Milliquas types", a.mq_type.value_counts(dropna=False).to_dict()); print("W1-W2 quantiles", a.w1w2.quantile([.1, .25, .5, .75, .9]).round(2).tolist(), "missing", int(a.w1w2.isna().sum()))
print("verified", int(a.verified.sum()), "of", len(a), "| with mp<=2:", int((a.verified & (a.ipd_frac_multi_peak <= 2)).sum()))
