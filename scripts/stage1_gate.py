"""Stage 1 gate: do the fits separate known close pairs from ordinary quasars?
Exploratory test on known cases. Thresholds are set on the control quasars (99th percentile,
i.e. about 1% flagged), then applied to the benchmark. Writes results/stage1/gate_*.csv/json."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
R = Path(__file__).resolve().parent.parent
S = R / "results/stage1"
fb = pd.read_csv(S / "fits_bench.csv"); fc = pd.read_csv(S / "fits_control.csv")
x = pd.read_csv(R / "data/bench_xmatch.csv", dtype={"source_id": "Int64"}).dropna(subset=["source_id"])
c = pd.read_csv(R / "data/benchmark/chen2022_hst.csv"); e = pd.read_csv(R / "data/benchmark/extra_doubles.csv")
meta = pd.concat([
    pd.DataFrame(dict(name=c.name, cls=c.updated_class, sep_as=c.sep_arcsec, pa=c.pa_deg_east_of_north, z=c.z)),
    pd.DataFrame(dict(name=e.system, cls=e.class_norm, sep_as=e.sep_arcsec, pa=e.pa_deg_east_of_north_0_360_derived, z=e.z))])
meta = meta.drop_duplicates("name")
b = x.rename(columns={"sep": "xm_sep"}).merge(meta, on="name", how="left").merge(fb, on="source_id", how="left")
b["fitted"] = b.n.fillna(0) >= 25
MULT = {"dual", "lensed", "dual_or_lensed", "candidate_dual", "candidate_dual_or_lensed", "star_superposition",
        "candidate_star_superposition", "single_quasar_in_pair", "quasar_plus_unknown", "star_star"}
b["group"] = np.where(b.cls.eq("single"), "single", np.where(b.cls.isin(MULT), "multiple", "other"))
b["gaia_n"] = b.n_within_3as
ctl = fc[fc.n.fillna(0) >= 25].copy()

STATS = {"dchi2": "position-brightness shift (chi2 gain)", "F": "position-brightness shift (F)",
         "uwe0": "excess scatter around a point-source fit", "multipeak_frac": "fraction of visits with a double peak"}
thr = {k: float(np.quantile(ctl[k].dropna(), 0.99)) for k in STATS}
def flag(df, k): return df[k] > thr[k]
for k in STATS: b["f_" + k] = flag(b, k) & b.fitted; ctl["f_" + k] = flag(ctl, k)
b["f_perm"] = (b.p_perm <= 0.01) & b.fitted; ctl["f_perm"] = ctl.p_perm <= 0.01
b["f_any_shift_or_scatter"] = b.f_dchi2 | b.f_uwe0
ctl["f_any_shift_or_scatter"] = ctl.f_dchi2 | ctl.f_uwe0
FL = ["f_dchi2", "f_F", "f_perm", "f_uwe0", "f_multipeak_frac", "f_any_shift_or_scatter"]

def wilson(k, n):
    if n == 0: return (np.nan, np.nan)
    lo, hi = stats.binomtest(int(k), int(n)).proportion_ci(method="wilson"); return (round(lo, 3), round(hi, 3))
rows = []
def add(label, df):
    for f in FL:
        k, n = int(df[f].sum()), len(df); rows.append(dict(sample=label, test=f, flagged=k, n=n, frac=round(k / n, 3) if n else np.nan, ci95=wilson(k, n)))
add("controls (ordinary quasars)", ctl)
fit = b[b.fitted]
add("known singles (Hubble)", fit[fit.group == "single"])
mult = fit[fit.group == "multiple"]
add("known pairs, all fitted sources", mult)
add("known pairs, Gaia sees 1 source", mult[mult.gaia_n == 1])
add("known pairs, Gaia sees 2+ sources", mult[mult.gaia_n >= 2])
for lo, hi in [(0, 0.4), (0.4, 0.7), (0.7, 3), (3, 99)]:
    add(f"known pairs, sep {lo}-{hi} arcsec", mult[(mult.sep_as >= lo) & (mult.sep_as < hi)])
for cl in ["dual", "lensed", "star_superposition", "candidate_star_superposition"]:
    add(f"class {cl}", mult[mult.cls == cl])
G = pd.DataFrame(rows); G.to_csv(S / "gate_table.csv", index=False)
pd.set_option("display.width", 220); print("thresholds (99th pct of controls):", {k: round(v, 3) for k, v in thr.items()}, "n_ctl", len(ctl))
print(G.pivot(index="sample", columns="test", values="flagged").join(G.drop_duplicates("sample").set_index("sample").n).to_string())

# direction agreement, folded to 0-90 deg because the published PA may point either way
d = mult[mult.pa.notna() & mult.vim_pa.notna()].copy()
d["dpa"] = np.abs(((d.vim_pa - d.pa + 90) % 180) - 90)
d["snr"] = d.vim_amp / d.vim_amp_err
out = {"thresholds": thr, "n_controls_fitted": int(len(ctl)), "n_bench_fitted": int(b.fitted.sum()), "direction": {}}
for lab, sel in [("flagged by shift test", d.f_dchi2), ("shift amplitude > 3 sigma", d.snr > 3), ("all with PA", d.snr > -1),
                 ("flagged, Gaia sees 1", d.f_dchi2 & (d.gaia_n == 1)), ("flagged, Gaia sees 2+", d.f_dchi2 & (d.gaia_n >= 2))]:
    s = d[sel]; n = len(s); k = int((s.dpa < 30).sum())
    p = float(stats.binomtest(k, n, 1 / 3, alternative="greater").pvalue) if n else np.nan
    out["direction"][lab] = dict(n=n, within30=k, median_dpa=float(s.dpa.median()) if n else None, p_binom=p)
    print(f"direction [{lab}]: n={n}, within 30 deg: {k} (chance {n/3:.1f}), median offset {s.dpa.median() if n else float('nan'):.1f} deg, p={p:.3g}")
json.dump(out, open(S / "gate_summary.json", "w"), indent=1)
b.to_csv(S / "bench_joined.csv", index=False); ctl.to_csv(S / "control_flags.csv", index=False)
print("fitted bench by group:", fit.group.value_counts().to_dict(), "| unfitted:", int((~b.fitted).sum()))
print("bench not fitted: n dist", b[~b.fitted].n.describe()[["count", "50%", "max"]].to_dict())
print("ctl medians", ctl[["g_med", "n", "sig_med", "uwe0", "multipeak_frac"]].median().round(3).to_dict())
print("mult medians", mult[["g_med", "n", "sig_med", "uwe0", "multipeak_frac"]].median().round(3).to_dict())
