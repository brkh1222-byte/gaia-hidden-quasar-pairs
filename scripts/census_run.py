"""Census test, rules in notes/census_rules.md. Runs once; writes results/census/."""
import sys, json, glob
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.dataset as ds
from scipy.stats import binomtest
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "scripts"))
import stage1b_test as T, varstro
O = R / "results/census"; O.mkdir(parents=True, exist_ok=True)
if (O / "census.csv").exists(): sys.exit("already run once")
A, P = R / "data/stage1b_epochs", R / "data/stage1b_phot"
L = pd.read_csv(R / "data/census_list.csv", dtype={"source_id": "int64"})
def half_diff(sid):
    d = T.load(sid, A, P); F, fe = T.flux(d); t = d.t.values; pas = []
    for m in (t <= np.median(t), t > np.median(t)):
        try: pas.append(varstro.fit_linear(*[x[m] for x in (t, d.psi.values, d.pf.values, d.w.values, d.sig.values, F, fe)])["jit_vim_pa_deg"])
        except Exception: return np.nan
    return float(abs((pas[0] - pas[1] + 180) % 360 - 180))
rng = np.random.default_rng(8)
def reach(sid):       # smallest shift (lever, mas) recovered in >= 80% of 100 random directions, real light curve
    d = T.load(sid, A, P); F, fe = T.flux(d); rel = F.mean() / F - 1
    for lev in (2, 5, 10, 20, 30, 50, 75, 100, 200):
        pa = rng.uniform(0, 2 * np.pi, 100)
        if np.mean([T.measure(d, d.w.values + lev * rel * (np.sin(p) * np.sin(d.psi.values) + np.cos(p) * np.cos(d.psi.values)), F, fe)["stat"] > T.THR for p in pa]) >= 0.8: return lev
    return np.inf
C = T.noise_set(L.source_id.tolist(), A, P).merge(L[["source_id", "mq_name", "phot_g_mean_mag", "ruwe", "gaia_neighbours_3as"]], on="source_id")
C["group"] = np.where(C.gaia_neighbours_3as > 0, "A", "B")
C["half_direction_diff"] = [half_diff(s) if f else np.nan for s, f in zip(C.source_id, C.fitted)]
C["reach_mas"] = [reach(s) if f else np.nan for s, f in zip(C.source_id, C.fitted)]
S = pd.read_csv(R / "data/stage1b_sets.csv", dtype={"source_id": "int64"}); S = S[S.set == "Q"]
q = ds.dataset(glob.glob(str(R / "data/bulk/QsoCandidates/data/**/*.parquet"), recursive=True)).to_table(columns=["source_id", "classprob_dsc_combmod_quasar"]).to_pandas()
ids = S[S.source_id.isin(q.source_id[q.classprob_dsc_combmod_quasar > .5])].source_id.tolist()
Q = T.noise_set(ids, A, P); I, n = T.inj_set(ids, A, P, 20261219); r = T.summary(Q, I)
out = dict(ordinary_listed=len(ids), ordinary_fitted=r["n_fitted_N"], ordinary_flagged=r["flagged"], false_alarm_upper95=r["rate_upper95"], recovery=r["recovery"], recovery_table=r["recovery_table"],
           largest_ordinary_statistics=sorted(Q.stat.dropna().round(1), reverse=True)[:5])
C.to_csv(O / "census.csv", index=False); Q.to_csv(O / "ordinary.csv", index=False); I.to_csv(O / "ordinary_injections.csv", index=False)
json.dump(out, open(O / "summary.json", "w"), indent=1); pd.set_option("display.width", 250); print(C.round(2).to_string()); print(json.dumps(out, indent=1))
