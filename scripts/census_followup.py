"""EXPLORATORY follow-up of the census result (not part of the fixed rules, see notes/census_results.md).
Does the per-visit G brightness follow Gaia's scan direction, and does the shift statistic survive without that part?
Model: ln F = quadratic in time + c cos 2psi + d sin 2psi. Writes results/census/followup_scan.csv."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "scripts"))
import stage1b_test as T
def row(name, sample, sid, A, P):
    d = T.load(int(sid), R / "data" / A, R / "data" / P)
    if d is None: return None
    F, fe = T.flux(d); t, p, w, y = d.t.values, d.psi.values, d.w.values, np.log(F)
    X0 = np.c_[np.ones(len(t)), t, t**2]; X = np.c_[X0, np.cos(2 * p), np.sin(2 * p)]
    c = np.linalg.lstsq(X, y, rcond=None)[0]; s = X[:, 3:] @ c[3:]
    rss = lambda X: ((y - X @ np.linalg.lstsq(X, y, rcond=None)[0])**2).sum()
    return dict(sample=sample, name=name, source_id=int(sid), n=len(d), scan_amp_mag=1.0857 * np.hypot(*c[3:]), scan_share_of_variance=1 - rss(X) / rss(X0),
                faint_axis_deg=(np.degrees(np.arctan2(-c[4], -c[3])) / 2) % 180, stat=T.measure(d, w, F, fe)["stat"],
                stat_scan_part_removed=T.measure(d, w, np.exp(y - s), fe * np.exp(-s))["stat"], stat_scan_part_only=T.measure(d, w, np.exp(y.mean() + s), fe)["stat"])
rd = lambda f: pd.read_csv(R / f, dtype={"source_id": "Int64"}).dropna(subset=["source_id"]).drop_duplicates("source_id")
L, O, B = rd("data/census_list.csv"), rd("results/census/ordinary.csv"), rd("data/bench_xmatch.csv")
rows = [row(r.mq_name, "census", r.source_id, "stage1b_epochs", "stage1b_phot") for r in L.itertuples()]
rows += [row("", "ordinary", r.source_id, "stage1b_epochs", "stage1b_phot") for r in O.itertuples()]
rows += [row(r.name, "benchmark", r.source_id, "bench_epochs", "bench_phot") for r in B.itertuples()]
D = pd.DataFrame([r for r in rows if r]); D.round(4).to_csv(R / "results/census/followup_scan.csv", index=False); pd.set_option("display.width", 220)
print(D[D["sample"] == "census"].round(2).to_string()); o = D[D["sample"] == "ordinary"]
print("ordinary max:", o[["scan_amp_mag", "scan_share_of_variance", "stat", "stat_scan_part_removed"]].max().round(2).to_dict(), len(o))
b = D[D["sample"] == "benchmark"]; print(len(b), "benchmark"); print(b[(b.stat > 35) | ((b.scan_amp_mag > .15) & (b.scan_share_of_variance > .5))].round(2).to_string())
