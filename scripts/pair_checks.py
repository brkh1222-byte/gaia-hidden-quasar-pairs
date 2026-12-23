"""Automatic checks on every clean pair of the blind epoch-image search (notes/pair_rules.md, checks 1-3 and the Legacy Surveys catalogue).
  pair_checks.py calib | search   reads results/pairs/calib.csv or search_flagged.csv, writes results/pairs/checks_<mode>.csv
Check 1: any second Gaia DR4 entry within 2 arcsec (gaia_source, all_source_astrometry, gaia_source_environment, grav_lens_component, optical_pair,
nss_resolved_pair). Check 2: ipd_frac_multi_peak. Check 3: Milliquas spectroscopic quasar with z > 0.9, or CatWISE W1-W2 > 0.6."""
import sys, re, time, warnings
from pathlib import Path
import numpy as np, pandas as pd, requests, pyvo, astropy.units as u
from astropy.table import Table
from astroquery.vizier import Vizier
warnings.filterwarnings("ignore")
R = Path(__file__).resolve().parent.parent; O = R / "results/pairs"; MODE = sys.argv[1]; NB = 2.0
G = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")
def retry(f, n=6):
    for k in range(n):
        try: return f()
        except Exception as e: err = e; time.sleep(8 * (k + 1))
    raise err
def q(sql): return retry(lambda: G.run_sync(sql).to_table().to_pandas())
def cone(s, table, cols):
    t = q(f"SELECT {cols}, DISTANCE(POINT({s.ra:.8f},{s.dec:+.8f}), POINT(ra,dec))*3600 AS sep FROM gaiadr4.{table} WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({s.ra:.8f},{s.dec:+.8f},{NB/3600:.8f})) ORDER BY sep")
    return t[t.source_id.astype("int64") != s.source_id]
def gaia(s):
    i = s.source_id; a = cone(s, "gaia_source", "source_id, phot_g_mean_mag AS g"); b = cone(s, "all_source_astrometry", "source_id, in_gaia_source")
    e = q(f"SELECT source_id, distance_to_parent_source FROM gaiadr4.gaia_source_environment WHERE parent_source_id = {i}"); e = e[e.source_id.astype("int64") != i]
    l = q(f"SELECT n_components FROM gaiadr4.grav_lens_component WHERE lens_source_id = {i} OR source_id = {i}")
    o = q(f"SELECT separation FROM gaiadr4.optical_pair WHERE source_id = {i} OR source_id_secondary = {i}"); n = q(f"SELECT source_id FROM gaiadr4.nss_resolved_pair WHERE source_id = {i}")
    r = dict(gaia_nbr=len(a), nbr_sep=a.sep.min() if len(a) else np.nan, nbr_g=a.g.iloc[0] if len(a) else np.nan, all_source_nbr=len(b), all_source_sep=b.sep.min() if len(b) else np.nan, env_nbr=len(e),
             env_dist=e.distance_to_parent_source.min() if len(e) else np.nan, lens_components=int(l.n_components.max()) if len(l) else 0, optical_pair=len(o), resolved_pair=len(n))
    r["gaia_second_entry"] = bool(r["gaia_nbr"] or r["all_source_nbr"] or r["env_nbr"] or r["lens_components"] > 1 or r["optical_pair"] or r["resolved_pair"]); return r
def legacy(s):
    """Legacy Surveys catalogue entries within 2 arcsec (DR10, else DR9): number brighter than r = 21.5, type and fit quality of the nearest."""
    for lay in ("ls-dr10", "ls-dr9"):
        dr = 2.2 / 3600; da = dr / np.cos(np.radians(s.dec))
        def go():
            x = requests.get(f"https://www.legacysurvey.org/viewer/{lay}/cat.json?ralo={s.ra-da}&rahi={s.ra+da}&declo={s.dec-dr}&dechi={s.dec+dr}", timeout=90)
            if x.status_code == 500: return ""
            x.raise_for_status(); return x.text
        x = retry(go); row = {m[0]: re.findall(r"<td>\s*(.*?)\s*</td>", m[1], re.S) for m in re.findall(r"<th>(\w+)</th>(.*?)</tr>", x, re.S)}
        if not row.get("ra"): continue
        sep = np.hypot((np.array(row["ra"], float) - s.ra) * np.cos(np.radians(s.dec)), np.array(row["dec"], float) - s.dec) * 3600
        fr = np.array(row["flux_r"], float); real = np.array(row["type"]) != "DUP"; i = int(np.argmin(np.where(real, sep, 99)))
        if sep[i] > 1: continue
        return dict(ls=lay, ls_n=int(((sep < 2) & real & (fr > 10 ** ((22.5 - 21.5) / 2.5))).sum()), ls_type=row["type"][i], ls_rchisq_r=float(row["rchisq_r"][i]))
    return dict(ls="")
def wise(a):
    up = Table({"rid": np.arange(len(a)), "ura": a.ra.values, "udec": a.dec.values})
    w = retry(lambda: pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP").run_sync("SELECT u.rid, c.ra, c.dec, c.w1mpro_pm, c.w2mpro_pm FROM TAP_UPLOAD.t AS u, catwise_2020 AS c "
              f"WHERE CONTAINS(POINT('ICRS', c.ra, c.dec), CIRCLE('ICRS', u.ura, u.udec, {2/3600:.7f})) = 1", uploads={"t": up}).to_table().to_pandas()).astype(float)
    w["s"] = np.hypot((w.ra - a.ra.values[w.rid.astype(int)]) * np.cos(np.radians(w.dec)), w.dec - a.dec.values[w.rid.astype(int)])
    w = w.sort_values("s").drop_duplicates("rid").set_index("rid"); return (w.w1mpro_pm - w.w2mpro_pm).reindex(np.arange(len(a))).values
def milli(a):
    v = Vizier(columns=["Name", "Type", "z", "+_r"], vizier_server="vizier.cfa.harvard.edu", row_limit=-1, timeout=120); P = []
    for i in range(0, len(a), 40):
        x = retry(lambda: v.query_region(Table({"_RAJ2000": a.ra[i:i + 40].values * u.deg, "_DEJ2000": a.dec[i:i + 40].values * u.deg}), radius=1.5 * u.arcsec, catalog="VII/294"))
        if len(x): y = x[0].to_pandas(); y["row"] = y["_q"] - 1 + i; P.append(y)
    if not P: return pd.DataFrame(index=np.arange(len(a)), columns=["Name", "Type", "z"])
    return pd.concat(P).sort_values("_r").drop_duplicates("row").set_index("row").reindex(np.arange(len(a)))
if __name__ == "__main__":
    d = pd.read_csv(O / ("calib.csv" if MODE == "calib" else "search_flagged.csv"), dtype={"source_id": "int64"}); a = d[d.clean | d.sh_clean].reset_index(drop=True)
    if not len(a): a.to_csv(O / f"checks_{MODE}.csv", index=False); sys.exit("no flagged source: nothing to check")
    a = pd.concat([a, pd.DataFrame([gaia(s) for s in a.itertuples()]), pd.DataFrame([legacy(s) for s in a.itertuples()])], axis=1); a["w1w2"] = wise(a); m = milli(a)
    a["mq_name"], a["mq_type"], a["mq_z"] = m.Name.astype(str).values, m.Type.astype(str).str.strip().values, pd.to_numeric(m.z, errors="coerce").values
    spec = a.mq_type.str[:1].isin(["Q", "A", "B"]); a["verified"] = np.where(spec, a.mq_z > 0.9, a.w1w2 > 0.6); a["two_peaks"] = a.ipd_frac_multi_peak > 0
    a["hidden_candidate"] = a.clean & ~a.gaia_second_entry & a.verified; a.to_csv(O / f"checks_{MODE}.csv", index=False)
    c = ["source_id", "set", "clean", "sh_clean", "phot_g_mean_mag", "sep", "f", "stat", "gaia_nbr", "nbr_sep", "all_source_nbr", "env_nbr", "lens_components", "optical_pair", "resolved_pair", "two_peaks", "ls", "ls_n", "ls_type", "w1w2", "mq_name", "mq_type", "mq_z", "verified", "hidden_candidate"]
    pd.set_option("display.width", 320); pd.set_option("display.max_columns", 40); print(a[[k for k in c if k in a]].round(2).to_string())
    print("clean, real angles:", int(a.clean.sum()), "| with a second Gaia entry:", int((a.clean & a.gaia_second_entry).sum()), "| hidden candidates:", int(a.hidden_candidate.sum()))
