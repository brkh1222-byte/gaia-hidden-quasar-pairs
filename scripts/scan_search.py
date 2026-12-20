"""Scan-direction search, rules in notes/scan_rules.md.  scan_search.py calib | search   ('search' runs once)
Flags quasars whose image shape and G brightness both follow Gaia's scan direction, splits them by Gaia neighbour, checks the
object type, and compares their Legacy Surveys images with matched ordinary quasars. Writes results/scan_<mode>/."""
import sys, re, time, json, warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, requests, pyvo, astropy.units as u
from astropy.table import Table
from astropy.coordinates import SkyCoord
from astroquery.vizier import Vizier
from scipy.stats import mannwhitneyu, fisher_exact
warnings.filterwarnings("ignore")
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "scripts")); import bench_fetch as B
MODE = sys.argv[1]; O = R / f"results/scan_{MODE}"; O.mkdir(parents=True, exist_ok=True)
if MODE == "search" and (O / "summary.json").exists(): sys.exit("already run once")
H, C, NB, NCTRL, SEED = 0.4, 0.5, 2.0, 5, 20261220       # shape amplitude, |brightness-shape correlation|, neighbour radius (arcsec)
SEEN = [2343526055836615168] + [int(x) for x in pd.read_csv(R / "data/bench_xmatch.csv", dtype={"source_id": "Int64"}).source_id.dropna()]
def retry(f, n=8):
    for k in range(n):
        try: return f()
        except Exception as e: err = e; time.sleep(8 * (k + 1))
    raise err
d = pd.read_csv(R / f"data/scan_{MODE}.csv", dtype={"source_id": "int64"}); n0 = len(d); c = SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg)
far = (c.separation(SkyCoord(80.9 * u.deg, -69.8 * u.deg)).deg > 12) & (c.separation(SkyCoord(13.2 * u.deg, -72.8 * u.deg)).deg > 6)
d = d[far & (d.b.abs() > 20) & d.phot_g_mean_mag.between(15, 20) & ~(d.parallax_over_error.abs() > 5) & ~(np.hypot(d.pmra, d.pmdec) > 10)].reset_index(drop=True)
d["seen_before"] = d.source_id.isin(SEEN); h, r = d.ipd_gof_harmonic_amplitude, d.phot_g_corr_ipd
d["flag"] = np.where((h > H) & (r < -C), "neg", np.where((h > H) & (r > C), "pos", "")); f = d[d.flag != ""].copy()
print(MODE, n0, "with G<20;", len(d), "after cuts; neg", (f.flag == "neg").sum(), "pos", (f.flag == "pos").sum(), "| seen before", int(f.seen_before.sum()), flush=True)
# matched ordinary quasars: nearest in G, colour and sky among sources with no sign of either effect
pool = d[(h < 0.1) & (r.abs() < 0.2) & ~d.seen_before & d.bp_rp.notna()].sample(frac=1, random_state=SEED); used, ctrl = set(), []
for s in f[f.flag == "neg"].itertuples():
    dist = ((pool.phot_g_mean_mag - s.phot_g_mean_mag) / .1)**2 + ((pool.bp_rp - (s.bp_rp if np.isfinite(s.bp_rp) else pool.bp_rp.median())) / .15)**2 + (np.hypot((pool.ra - s.ra + 180) % 360 - 180, pool.dec - s.dec) / 5)**2
    k = [i for i in dist.nsmallest(60).index if i not in used][:NCTRL]; used.update(k); ctrl.append(pool.loc[k].assign(flag="control", matched_to=s.source_id))
a = pd.concat([f] + ctrl, ignore_index=True)
def nbr(s):
    t = retry(lambda: B.svc.run_sync(f"SELECT source_id, phot_g_mean_mag AS g, DISTANCE(POINT({s.ra:.8f},{s.dec:+.8f}), POINT(ra,dec))*3600 AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({s.ra:.8f},{s.dec:+.8f},{NB/3600:.8f})) ORDER BY sep").to_table().to_pandas())
    t = t[t.source_id.astype("int64") != s.source_id]; return dict(gaia_nbr=len(t), nbr_sep=t.sep.min() if len(t) else np.nan, nbr_g=t.g.iloc[0] if len(t) else np.nan)
def legacy(s):
    """Legacy Surveys catalogue entries within 2 arcsec (DR10, else DR9): count brighter than r = 21.5, and fit quality of the nearest."""
    for lay in ("ls-dr10", "ls-dr9"):
        dr = 2.2 / 3600; da = dr / np.cos(np.radians(s.dec))
        def go():
            q = requests.get(f"https://www.legacysurvey.org/viewer/{lay}/cat.json?ralo={s.ra-da}&rahi={s.ra+da}&declo={s.dec-dr}&dechi={s.dec+dr}", timeout=90)
            if q.status_code == 500: return ""                         # outside the footprint
            q.raise_for_status(); return q.text
        x = retry(go); row = {m[0]: re.findall(r"<td>\s*(.*?)\s*</td>", m[1], re.S) for m in re.findall(r"<th>(\w+)</th>(.*?)</tr>", x, re.S)}
        if not row.get("ra"): continue
        sep = np.hypot((np.array(row["ra"], float) - s.ra) * np.cos(np.radians(s.dec)), np.array(row["dec"], float) - s.dec) * 3600
        fr = np.array(row["flux_r"], float); ok = (sep < 2) & (row_t := np.array(row["type"]) != "DUP"); i = int(np.argmin(np.where(row_t, sep, 99)))
        if sep[i] > 1: continue
        dc = [float(v) for v in re.findall(r"[-\d.]+(?:e[+-]?\d+)?", row["dchisq"][i])]
        return dict(ls=lay, ls_n=int((ok & (fr > 10**((22.5 - 21.5) / 2.5))).sum()), ls_type=row["type"][i], ls_rchisq_r=float(row["rchisq_r"][i]), ls_rchisq_g=float(row["rchisq_g"][i]), ls_ext=(max(dc[1:]) - dc[0]) / dc[0] * 1e4 if len(dc) > 1 and max(dc[1:]) > 0 else np.nan)
    return dict(ls="")
with ThreadPoolExecutor(2) as e: N = list(e.map(nbr, list(a.itertuples()))); L = list(e.map(legacy, list(a.itertuples())))
a = pd.concat([a, pd.DataFrame(N), pd.DataFrame(L)], axis=1); a[["ls_rchisq_r", "ls_rchisq_g"]] = a[["ls_rchisq_r", "ls_rchisq_g"]].replace(0, np.nan); print("neighbours and images done", flush=True)
def wise():
    P = []
    for i in range(0, len(a), 100):
        up = Table({"rid": np.arange(i, min(i + 100, len(a))), "ura": a.ra[i:i + 100].values, "udec": a.dec[i:i + 100].values})
        P.append(retry(lambda: pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP").run_sync("SELECT u.rid, c.ra, c.dec, c.w1mpro_pm, c.w2mpro_pm FROM TAP_UPLOAD.t AS u, catwise_2020 AS c "
                 f"WHERE CONTAINS(POINT('ICRS', c.ra, c.dec), CIRCLE('ICRS', u.ura, u.udec, {2/3600:.7f})) = 1", uploads={"t": up}).to_table().to_pandas()))
    w = pd.concat(P).astype(float); w["s"] = np.hypot((w.ra - a.ra.reindex(w.rid.astype(int)).values) * np.cos(np.radians(w.dec)), w.dec - a.dec.reindex(w.rid.astype(int)).values)
    w = w.sort_values("s").drop_duplicates("rid").set_index("rid"); return (w.w1mpro_pm - w.w2mpro_pm).reindex(a.index)
a["w1w2"] = wise()
def milli():
    v = Vizier(columns=["Name", "Type", "z", "+_r"], vizier_server="vizier.cfa.harvard.edu", row_limit=-1, timeout=120); P = []
    for i in range(0, len(a), 40):
        x = retry(lambda: v.query_region(Table({"_RAJ2000": a.ra[i:i + 40].values * u.deg, "_DEJ2000": a.dec[i:i + 40].values * u.deg}), radius=1.5 * u.arcsec, catalog="VII/294"))
        if len(x): y = x[0].to_pandas(); y["row"] = y["_q"] - 1 + i; P.append(y)
    return pd.concat(P).sort_values("_r").drop_duplicates("row").set_index("row").reindex(a.index)
m = milli(); a["mq_name"], a["mq_type"], a["mq_z"] = m.Name.astype(str), m.Type.astype(str).str.strip(), pd.to_numeric(m.z, errors="coerce")
spec = a.mq_type.str[:1].isin(["Q", "A", "B"]); a["verified"] = np.where(spec, a.mq_z > 0.9, a.w1w2 > 0.6)
a["hidden_candidate"] = (a.flag == "neg") & (a.gaia_nbr == 0) & a.verified & ~a.seen_before
a.to_csv(O / "sources.csv", index=False)
new = ~a.seen_before; X = a[(a.flag == "neg") & new]; P = a[(a.flag == "pos") & new]; K = a[a.flag == "control"]; hid = lambda t: t[(t.gaia_nbr == 0) & t.verified]
def cmp(x, k):
    x, k = x[x.ls != ""], k[k.ls != ""]; o = dict(n=len(x), n_control=len(k))
    if len(x) and len(k):
        for col in ("ls_rchisq_r", "ls_rchisq_g", "ls_ext"):
            p, q = x[col].dropna(), k[col].dropna(); o[col] = dict(median=round(p.median(), 2), control_median=round(q.median(), 2), p=float(mannwhitneyu(p, q, alternative="greater").pvalue) if len(p) else None)
        o["two_in_images"] = [int((x.ls_n > 1).sum()), int((k.ls_n > 1).sum())]; o["two_in_images_p"] = float(fisher_exact([[(x.ls_n > 1).sum(), (x.ls_n < 2).sum()], [(k.ls_n > 1).sum(), (k.ls_n < 2).sum()]], alternative="greater")[1])
    return o
t2 = (h > 0.3) & (h <= H) & ~d.seen_before; crf = d.gaia_crf_source.astype(bool)
S = dict(with_G_below_20=n0, searched=len(d), flagged_neg=len(X), flagged_pos=len(P), neg_hidden_verified=len(hid(X)), pos_hidden_verified=len(hid(P)), neg_no_neighbour=int((X.gaia_nbr == 0).sum()), pos_no_neighbour=int((P.gaia_nbr == 0).sum()),
         weaker_tier_counts=dict(neg=int((t2 & (r < -C)).sum()), pos=int((t2 & (r > C)).sum()), neg_crf=int((t2 & crf & (r < -C)).sum()), pos_crf=int((t2 & crf & (r > C)).sum())),
         gaia_neighbour=dict(neg=int((X.gaia_nbr > 0).sum()), pos=int((P.gaia_nbr > 0).sum()), control=int((K.gaia_nbr > 0).sum()), n_control=len(K)), images_hidden=cmp(hid(X), K[(K.gaia_nbr == 0) & K.verified]), images_all_flagged=cmp(X, K))
json.dump(S, open(O / "summary.json", "w"), indent=1); print(json.dumps(S, indent=1))
