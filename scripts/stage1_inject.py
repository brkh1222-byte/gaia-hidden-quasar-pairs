"""Stage 1 injection test: add a synthetic position-brightness shift to the REAL epoch astrometry of
the control quasars, using their REAL light curves, and count how many pass the control-calibrated
threshold. Lever L = separation x flux fraction of the constant companion (mas).
The shift added at visit i is L * (Fbar/F_i) along a random direction, projected on the scan."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
R = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(R / "src")); sys.path.insert(0, str(R / "scripts"))
import dr4io, varstro
from stage1_fit import renorm_flux_err
thr = json.load(open(R / "results/stage1/gate_summary.json"))["thresholds"]["dchi2"]
rng = np.random.default_rng(7); rows = []
ids = sorted(int(f.stem) for f in (R / "data/control_epochs").glob("*.csv"))
for sid in ids:
    a = pd.read_csv(R / f"data/control_epochs/{sid}.csv"); p = pd.read_csv(R / f"data/control_phot/{sid}.csv")
    d = dr4io.load_transits(a)
    p = p[(p.g_n_obs > 0) & np.isfinite(p.g_flux) & (p.g_flux > 0) & np.isfinite(p.g_flux_error) & (p.g_flux_error > 0)]
    d = d.merge(p[["transit_id", "g_flux", "g_flux_error", "g_mag"]].rename(columns={"g_mag": "g_mag_t"}), on="transit_id")
    d = d[np.isfinite(d.w) & np.isfinite(d.sig)]
    if len(d) < 25: continue
    fe = renorm_flux_err(d.g_flux.values, d.g_flux_error.values, d.g_mag_t.values)
    F = d.g_flux.values; rel = F.mean() / F
    for L in [2, 5, 10, 20, 50, 100]:
        pa = rng.uniform(0, 360); vx, vy = L * np.sin(np.radians(pa)), L * np.cos(np.radians(pa))
        w = d.w.values + (vx * np.sin(d.psi.values) + vy * np.cos(d.psi.values)) * rel
        try: r = varstro.fit_linear(d.t.values, d.psi.values, d.pf.values, w, d.sig.values, F, fe)
        except Exception: continue
        rows.append(dict(source_id=sid, g=float(np.median(d.g_mag_t)), rms=float(np.std(F) / np.mean(F)), n=len(d), L=L, pa_in=pa,
                         dchi2=r["dchi2"], det=r["dchi2"] > thr, amp=r["jit_vim_amp"], pa_out=r["jit_vim_pa_deg"]))
D = pd.DataFrame(rows); D["dpa"] = np.abs(((D.pa_out - D.pa_in + 180) % 360) - 180)
D.to_csv(R / "results/stage1/injection_real.csv", index=False)
print("threshold dchi2 >", round(thr, 1), "| sources", D.source_id.nunique())
print(D.groupby("L").agg(found=("det", "mean"), med_amp=("amp", "median"), med_dpa_found=("dpa", lambda s: s[D.loc[s.index, "det"]].median())).round(2).to_string())
D["gbin"] = pd.cut(D.g, [0, 18.5, 19.5, 20.2, 22]); D["vbin"] = pd.cut(D.rms, [0, 0.07, 0.15, 9])
print(D.pivot_table(index="gbin", columns="L", values="det", aggfunc="mean", observed=True).round(2).to_string())
print(D.pivot_table(index="vbin", columns="L", values="det", aggfunc="mean", observed=True).round(2).to_string())
