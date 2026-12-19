"""Stage 1b gate test, rules in notes/stage1b_gate.md.
  stage1b_test.py dev   reproduce the planning numbers on the already-seen controls (no pass/fail)
  stage1b_test.py run   the one-off test on the fresh Sets N and Q; refuses to run twice
"""
import sys, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
R = Path(__file__).resolve().parent.parent; sys.path[:0] = [str(R / "src"), str(R / "scripts")]
import dr4io, varstro
from stage1_fit import renorm_flux_err
from scipy.stats import binomtest
THR, SCATTER, NMIN = 35.0, 1.4, 25
# yield inputs fixed at planning: parent quasars, pair fraction 0.05-0.2 arcsec (flat), search size, set aside
PARENT, PAIR_FRAC, SEARCH, ASIDE = 242828, 9.34e-5, 3676, 400

def load(sid, adir, pdir):
    fa, fp = adir / f"{sid}.csv", pdir / f"{sid}.csv"
    if not (fa.exists() and fp.exists()): return None
    d = dr4io.load_transits(pd.read_csv(fa)); p = pd.read_csv(fp)
    p = p[(p.g_n_obs > 0) & np.isfinite(p.g_flux) & (p.g_flux > 0) & np.isfinite(p.g_flux_error) & (p.g_flux_error > 0)]
    d = d.merge(p[["transit_id", "g_flux", "g_flux_error", "g_mag"]].rename(columns={"g_mag": "g_mag_t"}), on="transit_id")
    d = d[np.isfinite(d.w) & np.isfinite(d.sig)].reset_index(drop=True)
    return d if len(d) >= NMIN else None

def measure(d, w, F, fe):
    a = (d.t.values, d.psi.values, d.pf.values, w, d.sig.values, F, fe)
    r = varstro.fit_linear(*a, fit_jitter=False); h = varstro.fit_linear(*a, robust="huber")
    return dict(stat=h["dchi2_jit"], scatter=float(np.sqrt(r["chi2_0"] / r["dof0"])), amp=h["jit_vim_amp"], pa=h["jit_vim_pa_deg"])

def flux(d):
    F = d.g_flux.values; return F, renorm_flux_err(F, d.g_flux_error.values, d.g_mag_t.values)

def inject(d, rng):
    """Both components vary independently with equal fractional amplitude; their sum is the real light curve."""
    F, fe = flux(d); t, psi = d.t.values, d.psi.values; out = []
    tau, s = varstro.fit_drw(t, F / F.mean(), fe / F.mean())
    x = varstro.smooth_flux(t, F, fe, tau=tau, sigma=s * F.mean()) / F.mean() - 1
    for sep in (50, 100, 150, 200):
        for q in (0.1, 0.3, 1.0):
            fa, fb = 1 / (1 + q), q / (1 + q); s2 = s**2 / (fa**2 + fb**2)
            K = s2 * np.exp(-np.abs(t[:, None] - t[None, :]) / tau)
            C = K * (fa * fb)**2 / (fa**2 + fb**2) + 1e-12 * np.eye(len(t))
            B = fb + fb**2 / (fa**2 + fb**2) * x + np.linalg.cholesky(C) @ rng.standard_normal(len(t))
            frac = np.clip(B / (1 + x), 0, 1); pa = rng.uniform(0, 360)
            w = d.w.values + sep * frac * (np.sin(np.radians(pa)) * np.sin(psi) + np.cos(np.radians(pa)) * np.cos(psi))
            out.append(dict(sep=sep, q=q, pa_in=pa, **measure(d, w, F, fe)))
    return out

def noise_set(ids, A, P):
    rows = []
    for sid in ids:
        d = load(sid, A, P); row = dict(source_id=sid, fitted=d is not None)
        if d is not None:
            F, fe = flux(d); row.update(n=len(d), g=float(np.median(d.g_mag_t)), **measure(d, d.w.values, F, fe))
        rows.append(row)
    D = pd.DataFrame(rows); D["flagged"] = D.fitted & (D.stat > THR); return D

def inj_set(ids, A, P, seed):
    rng = np.random.default_rng(seed); rows = []; nfit = 0
    for sid in ids:
        d = load(sid, A, P)
        if d is None: continue
        nfit += 1
        rows += [dict(source_id=sid, g=float(np.median(d.g_mag_t)), n=len(d), **r) for r in inject(d, rng)]
    D = pd.DataFrame(rows); D["found"] = (D.stat > THR) & (D.scatter > SCATTER); return D, nfit

def summary(N, I):
    cell = I[I.sep.between(100, 200) & (I.q < 0.5)]; h = I[I.found]
    dpa = np.abs((h.pa - h.pa_in + 180) % 360 - 180)
    k, n = int(N.flagged.sum()), int(N.fitted.sum()); eff = float(I.found.mean())
    return dict(recovery=float(cell.found.mean()), flagged=k, n_fitted_N=n, rate_upper95=float(binomtest(k, n, alternative="less").proportion_ci(.95).high),
                efficiency_all_cells=eff, expected_finds=PARENT * PAIR_FRAC * eff * (1 - ASIDE / SEARCH),
                recovery_table={str(s): {str(q): round(float(v), 3) for q, v in r.items()} for s, r in I.groupby(["sep", "q"]).found.mean().unstack().iterrows()},
                direction_error_median_deg=float(dpa.median()), direction_within_30deg=float((dpa < 30).mean()))

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "dev":
        ids = sorted(int(f.stem) for f in (R / "data/control_epochs").glob("*.csv")); A, P = R / "data/control_epochs", R / "data/control_phot"
        N = noise_set(ids, A, P); bright = [int(s) for s, g in zip(N.source_id, N.g) if g < 19.5]
        I, _ = inj_set(bright, A, P, 11); print(json.dumps(summary(N, I), indent=1)); sys.exit()
    assert mode == "run"
    O = R / "results/stage1b"; O.mkdir(parents=True, exist_ok=True)
    if (O / "gate_result.json").exists(): sys.exit("already run once; not running again")
    S = pd.read_csv(R / "data/stage1b_sets.csv", dtype={"source_id": "int64"}); A, P = R / "data/stage1b_epochs", R / "data/stage1b_phot"
    idN, idQ = (S[S.set == k].source_id.tolist() for k in "NQ")
    ok = {k: float(np.mean([load(s, A, P) is not None for s in i])) for k, i in (("N", idN), ("Q", idQ))}
    print("usable fraction", ok, flush=True)
    if min(ok.values()) < 0.9: sys.exit("fewer than 90% usable: stop and investigate; no statistic computed")
    N = noise_set(idN, A, P); I, nq = inj_set(idQ, A, P, 20261219)
    r = summary(N, I); r["usable_fraction"] = ok; r["n_fitted_Q"] = nq
    r["pass_1_recovery"] = r["recovery"] >= 0.30; r["pass_2_false_alarms"] = r["flagged"] <= 4; r["pass_3_yield"] = r["expected_finds"] >= 3
    r["GATE_PASSED"] = r["pass_1_recovery"] and r["pass_2_false_alarms"] and r["pass_3_yield"]
    N.to_csv(O / "set_N.csv", index=False); I.to_csv(O / "set_Q_injections.csv", index=False)
    json.dump(r, open(O / "gate_result.json", "w"), indent=1); print(json.dumps(r, indent=1))
