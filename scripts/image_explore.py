"""Exploratory checks made after the one fixed run (scripts/image_test.py target) was seen. Writes results/images/explore.json."""
import sys, json, numpy as np, pandas as pd; from pathlib import Path; from multiprocessing import Pool; from scipy.optimize import minimize
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "src")); import imgfit as I
L = I.LSF(np.load(R / "data/image_lsf.npz")["base"]); T = 2343526055836615168; r = json.loads((R / "results/images/target.json").read_text())
rd = lambda i: I.read(R / f"data/epoch_images/{i}.csv")
def blurred(i, q0):
    """Pair whose two members share one free round Gaussian size s (mas)."""
    d = rd(i); W = I.weights(d); _, xs, _ = I.fit_single(d, L, W)
    def obj(q):
        E, N, f, s = q[0] * 100, q[1] * 100, q[2], abs(q[3]) * 10
        if not .005 < f < .995 or s > 300: return 1e12
        w = E * np.sin(d["th"]) + N * np.cos(d["th"]); S = np.full(len(w), s)
        def shape(x0):
            u = d["x"] - x0[:, None, None]; a, g = L(d, u, S); b, h = L(d, u - w[:, None, None], S); return (1 - f) * a + f * b, (1 - f) * g + f * h
        return min(I.solve(d, W, shape, xs - f * w, 6)[0].sum(), 1e12)
    m = min((minimize(obj, q0 + [s], method="Nelder-Mead", options=dict(xatol=1e-3, fatol=.01, maxiter=800)) for s in (.5, 2.5)), key=lambda a: a.fun)
    prof = {s: obj([*m.x[:3], s / 10]) - m.fun for s in (0, 10, 15, 20, 25, 30, 40)}
    return dict(sep=float(np.hypot(*m.x[:2]) * 100), f=float(m.x[2]), size=float(abs(m.x[3]) * 10), chi2=float(m.fun), dchi2_fixed_size=prof)
def inject(a):
    """Add a model second point to the real windows of an ordinary quasar, with Poisson noise, then refit from scratch."""
    i, sep, pa, f, seed = a; d = rd(i); W = I.weights(d); _, x, F = I.fit_single(d, L, W); w = sep * np.sin(d["th"]) * np.sin(np.radians(pa)) + sep * np.cos(d["th"]) * np.cos(np.radians(pa))
    p, _ = L(d, d["x"] - (x + w)[:, None, None]); add = np.clip(p * (F * f / (1 - f))[:, None, None], 0, None)
    d["y"] = np.where(d["m"], d["y"] + np.random.default_rng(seed).poisson(add), d["y"]); g = I.analyse(d, L); return dict(source_id=i, sep_in=sep, pa_in=pa, f_in=f, **{k: float(g[k]) for k in ("sep", "pa", "f", "stat", "pair_minus_ext", "rchi_pair")})
if __name__ == "__main__":
    q0 = [r["sep"] * np.sin(np.radians(r["pa"])) / 100, r["sep"] * np.cos(np.radians(r["pa"])) / 100, r["f"]]; o = {}
    o["blurred_pair"] = blurred(T, q0); o["chi2_pair_plain"] = r["rchi_pair"] * (r["dof"] - 3)
    c = pd.read_csv(R / "results/images/controls.csv"); c = c[(c.role == "ordinary") & (c.n >= 50)].sort_values("flux").head(60); rng = np.random.default_rng(5)
    jobs = [(int(i), 118.0, float(rng.uniform(0, 360)), .39, n) for n, i in enumerate(c.source_id.sample(24, random_state=3))]
    with Pool(8) as P: j = pd.DataFrame(P.map(inject, jobs, chunksize=1))
    j.to_csv(R / "results/images/injections.csv", index=False); o["injected"] = dict(n=len(j), sep_in=118, f_in=.39, sep_median=j.sep.median(), sep_sd=j.sep.std(), f_median=j.f.median(), f_sd=j.f.std(), min_pair_minus_ext=j.pair_minus_ext.min(), all_pair=bool((j.pair_minus_ext > 100).all()), pa_rms=float(np.sqrt((((j.pa - j.pa_in + 90) % 180 - 90) ** 2).mean())))
    (R / "results/images/explore.json").write_text(json.dumps(o, indent=1, default=float)); print(json.dumps(o, indent=1, default=float)); print(j.round(2).to_string())
