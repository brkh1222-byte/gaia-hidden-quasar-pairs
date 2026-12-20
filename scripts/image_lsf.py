"""Build the point-source profile from the template quasars: data/image_lsf.npz.
Start and outer wings: the G = 11-13 star library of Marquart (2026, doi:10.5281/zenodo.25374000). Core refitted to the templates."""
import sys, numpy as np, pandas as pd; from pathlib import Path
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "src")); import imgfit as I
from astropy.io import fits; from scipy.interpolate import BSpline
h = fits.open(R / "data/marquart/gaia_dr4_empirical_lsf_faint.fits"); mx = np.asarray(h["X"].data, float); b = h["BASE"].data
def start():
    out = np.zeros((2, 8, 4, len(I.GRID)))
    for r in b:
        if r["KIND"].strip() == "ccd" and r["STRIP"] >= 2: out[r["FOV"] - 1, r["STRIP"] - 2] += np.interp(I.GRID, mx, r["PROFILE"], 0, 0)
    return out / (out.sum(-1, keepdims=True) * I.DX / 58.93)
def templates():
    s = pd.read_csv(R / "data/image_sets.csv"); ids = [i for i in s[s.role == "template"].source_id if (R / f"data/epoch_images/{i}.csv").exists()]
    D = [(i, I.read(R / f"data/epoch_images/{i}.csv")) for i in ids]; return [(i, d) for i, d in D if len(d["th"]) > 10]
KN = np.r_[[-400.] * 4, np.arange(-350, -149, 50.), np.arange(-125, 126, 25.), np.arange(150, 351, 50.), [400.] * 4]; IN = np.abs(I.GRID) < 399.5; BG = BSpline.design_matrix(I.GRID[IN], KN, 3).toarray()
def corr(u, res, w, ridge):
    """Smooth additive correction inside +-400 mas, going to zero at the ends, shrunk by a ridge."""
    k = (np.abs(u) < 399) & (w > 0) & np.isfinite(res); B = BSpline.design_matrix(u[k], KN, 3).toarray()[:, 1:-1]; A = B.T @ (B * (w[k] ** 2)[:, None])
    q = np.linalg.solve(A + ridge * np.eye(len(A)), B.T @ (w[k] ** 2 * res[k])); o = np.zeros(len(I.GRID)); o[IN] = BG[:, 1:-1] @ q; return o
def build(D, n=5, say=print):
    cat = {k: np.concatenate([d[k] for d in D]) for k in D[0]}; base = start(); W = I.weights(cat); dof = cat["m"].sum((1, 2)) - cat["m"][:, :, 0].sum(1) - 2; f2 = cat["fov"] % 2; yb = I.ybin(cat["year"])
    for it in range(n + 1):
        L = I.LSF(base); c, x0, F = I.fit_single(cat, L, W); ok = (c / dof < 3) & (F > 200)
        say(it, "reduced chi2: median", round(float(np.median(c / dof)), 3), "total", round(float(c[ok].sum() / dof[ok].sum()), 3), "used", round(float(ok.mean()), 3))
        if it == n: break
        u = cat["x"] - x0[:, None, None]; p, _ = L(cat, u); sw = W.sum(-1, keepdims=True); r = cat["y"] - F[:, None, None] * p; r = r - (W * r).sum(-1, keepdims=True) / np.where(sw > 0, sw, 1)
        res = r / np.where(F > 0, F, 1)[:, None, None]; w = np.sqrt(W / (1 + (W * r * r).sum(-1, keepdims=True) / 50)) * F[:, None, None] * ok[:, None, None]; new = base.copy()
        for a in range(2):
            for st in range(8):
                k = f2 == a; g = corr(u[k, st].ravel(), res[k, st].ravel(), w[k, st].ravel(), 1e3)
                for y in range(4):
                    kk = k & (yb == y); new[a, st, y] += g
                    if kk.sum() > 50: new[a, st, y] += corr(u[kk, st].ravel(), res[kk, st].ravel() - np.interp(u[kk, st].ravel(), I.GRID, g), w[kk, st].ravel(), 3e4)
        base = new / (new.sum(-1, keepdims=True) * I.DX / 58.93)
    return base, c / dof, F
if __name__ == "__main__":
    T = templates(); print(len(T), "templates", sum(len(d["th"]) for _, d in T), "transits"); base, q, F = build([d for _, d in T]); np.savez_compressed(R / "data/image_lsf.npz", base=base, templates=np.array([i for i, _ in T]))
    print("reduced chi2 by flux quartile", [round(float(np.median(q[(F >= a) & (F <= b)])), 3) for a, b in zip(np.percentile(F, [0, 25, 50, 75]), np.percentile(F, [25, 50, 75, 100]))], np.percentile(F, [25, 50, 75]).round())
