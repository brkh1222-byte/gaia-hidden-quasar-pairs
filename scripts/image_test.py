"""Epoch-image test. `controls`: ordinary quasars, doubles, galaxies. `target`: the flagged source, once. Rules: notes/image_rules.md"""
import sys, json, numpy as np, pandas as pd; from pathlib import Path; from multiprocessing import Pool; from scipy.optimize import minimize
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "src")); import imgfit as I
O = R / "results/images"; O.mkdir(parents=True, exist_ok=True); TARGET = 2343526055836615168; LF = R / "data/image_lsf.npz"
L = I.LSF(np.load(LF)["base"]) if LF.exists() else None
def sub(d, k): return {a: b[k] for a, b in d.items()}
def control(i):
    f = R / f"data/epoch_images/{i}.csv"
    if not f.exists(): return dict(source_id=i)
    d = I.read(f); return dict(source_id=i, **I.analyse(d, L)) if len(d["th"]) >= 15 else dict(source_id=i, n=len(d["th"]))
def refit(d, q0, motion=False):
    """Local refit from a known solution; optional relative motion (mas/yr about 2017.5)."""
    W = I.weights(d); _, xs, _ = I.fit_single(d, L, W); t = d["year"] - 2017.5
    def obj(q):
        if not 0.005 < q[2] < 0.995 or np.hypot(q[0], q[1]) > 6: return 1e12
        E, N = q[0] * 100, q[1] * 100
        if motion: E, N = E + q[3] * 10 * t, N + q[4] * 10 * t
        return I.pair_chi(d, L, W, E, N, q[2], xs)[0].sum()
    r = minimize(obj, list(q0) + ([0.1, 0.1] if motion else []), method="Nelder-Mead", options=dict(xatol=1e-3, fatol=0.01, maxiter=800)); return r.x, r.fun
def boot(a):
    seed, i, q0, motion = a; d = I.read(R / f"data/epoch_images/{i}.csv"); n = len(d["th"]); return refit(sub(d, np.random.default_rng(seed).integers(0, n, n)), q0, motion)[0]
def scan_share(th, t, F):
    y = np.log(F); u = t - t.mean(); A = np.c_[np.ones(len(u)), u, u ** 2]; B = np.c_[A, np.cos(2 * th), np.sin(2 * th)]; k = np.ones(len(y), bool)
    for _ in range(4): r = y - B @ np.linalg.lstsq(B[k], y[k], rcond=None)[0]; k = np.abs(r) < 4 * 1.4826 * np.median(np.abs(r[k]))
    v = lambda M: ((y[k] - M[k] @ np.linalg.lstsq(M[k], y[k], rcond=None)[0]) ** 2).sum(); c = np.linalg.lstsq(B[k], y[k], rcond=None)[0]; return 1 - v(B) / v(A), 1.0857 * np.hypot(*c[3:])
if __name__ == "__main__":
    s = pd.read_csv(R / "data/image_sets.csv")
    if sys.argv[1] == "controls":
        s = s[s.role.isin(["ordinary", "double", "galaxy"])]
        with Pool(8) as P: r = pd.DataFrame(P.map(control, [int(i) for i in s.source_id], chunksize=1))
        s.merge(r, on="source_id").to_csv(O / "controls.csv", index=False); print(len(r), "done,", int(r.stat.notna().sum()), "fitted")
    if sys.argv[1] == "target":
        if (O / "target.json").exists(): sys.exit("already run")
        c = pd.read_csv(O / "controls.csv"); o = c[c.role == "ordinary"]; top = float(max(o.stat.max(), o.stat_ext.max())); d = I.read(R / f"data/epoch_images/{TARGET}.csv"); r = I.analyse(d, L)
        q0 = [r["sep"] * np.sin(np.radians(r["pa"])) / 100, r["sep"] * np.cos(np.radians(r["pa"])) / 100, r["f"]]; k = np.argsort(d["year"]); h = len(k) // 2; halves = [I.analyse(sub(d, x), L) for x in (k[:h], k[h:])]
        with Pool(8) as P: b = np.array(P.map(boot, [(j, TARGET, q0, False) for j in range(200)])); bm = np.array(P.map(boot, [(j, TARGET, q0, True) for j in range(200)]))
        q1, c1 = refit(d, q0); q2, c2 = refit(d, q0, True); W = I.weights(d); _, xs, Fp = I.fit_single(d, L, W); _, _, F2 = I.pair_chi(d, L, W, q0[0] * 100, q0[1] * 100, q0[2], xs)
        cen = np.degrees(np.arctan2(b[:, 0], b[:, 1])); dpa = (cen - r["pa"] + 180) % 360 - 180; r.update(highest_ordinary=top, sep_err=float(np.hypot(b[:, 0], b[:, 1]).std() * 100), pa_err=float(dpa.std()), f_err=float(b[:, 2].std()),
            halves=halves, motion_E_N=[float(q2[3] * 10), float(q2[4] * 10)], motion_err=[float(bm[:, 3].std() * 10), float(bm[:, 4].std() * 10)], motion_dchi2=float(c1 - c2), scan_point=scan_share(d["th"], d["year"], Fp), scan_pair=scan_share(d["th"], d["year"], F2))
        a, e = halves; per = 180 if r["f"] > .4 else 360; dp = abs((a["pa"] - e["pa"] + per / 2) % per - per / 2)
        r["not_point"] = bool(max(r["stat"], r["stat_ext"]) > max(100, top)); r["shape"] = "pair" if r["pair_minus_ext"] > 100 else "extended" if r["pair_minus_ext"] < -100 else "undecided"
        r["half_dsep"], r["half_dpa"] = abs(a["sep"] - e["sep"]), float(dp); r["clean_pair"] = bool(r["not_point"] and r["shape"] == "pair" and r["half_dsep"] < 40 and dp < 15 and r["f"] >= .03 and 60 <= r["sep"] <= 500 and r["rchi_pair"] < 2)
        (O / "target.json").write_text(json.dumps(r, indent=1, default=float)); print(json.dumps(r, indent=1, default=float))
