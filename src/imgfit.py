"""Fit Gaia DR4 epoch-image windows (one-dimensional, 12 samples, G > 16) with a point, a pair, or an extended source.

Shape only: every transit has its own free position and flux, and every window its own free background, so neither astrometry nor
photometry enters. Positions along scan in mas; a companion at offset (E, N) appears at E sin(theta) + N cos(theta)."""
import numpy as np
from astropy.table import Table
from scipy.interpolate import make_lsq_spline
from scipy.optimize import minimize

DX, XM = 1.0, 900.0; GRID = np.arange(-XM, XM + DX, DX)
SIG = np.arange(0, 401, 10.0); RON2 = 25.0; REV_MIN = 1317.0

def arr(c): return np.array([float(x) if x.strip() not in ("", "null", "NaN") else np.nan for x in str(c).strip("()").split(",")])

def read(fn):
    """-> dict of arrays: y, x [T,8,12]; th, year, fov, row [T]; unused windows have weight 0."""
    Y, X, M = [], [], []; th, yr, fov, row = [], [], [], []
    for r in Table.read(fn, format="ascii.csv"):
        rev = 204800 * ((int(r["transit_id"]) >> 17) & 0x3FFFFFFFFFF) / 21600e9
        if rev < REV_MIN or r["g_class"] < 2: continue
        nal, nac, p, d, t, fl = arr(r["n_samp_al"]), arr(r["n_samp_ac"]), arr(r["sample_pos_al"]), arr(r["sample_size_al"]), arr(r["scan_pos_angle"]), arr(r["af19_samples"])
        if not np.isfinite(t).any(): continue
        k = 0; y = np.zeros((8, 12)); x = np.zeros((8, 12)); m = np.zeros((8, 12), bool)
        for i in range(1, 10):
            n = int(nal[i] * nac[i])
            if i > 1 and nal[i] == 12 and nac[i] == 1 and np.isfinite(p[i]):
                s = fl[k:k + 12]
                if np.isfinite(s).all() and s.min() > 0 and s.max() < 5e4 and 1 < np.argmax(s) < 10: y[i - 2], x[i - 2], m[i - 2] = s, p[i] + d[i] * np.arange(12), True
            k += n
        if m[:, 0].sum() < 3: continue
        Y.append(y); X.append(x); M.append(m); th.append(np.nanmean(t)); yr.append(2010 + (1666.4375 + (rev - 1078.3795) / 4) / 365.25)
        fov.append((int(r["transit_id"]) >> 15) & 3); row.append(int(r["ccd_row"]))
    return dict(y=np.array(Y), x=np.array(X), m=np.array(M), th=np.radians(np.array(th)), year=np.array(yr), fov=np.array(fov, int), row=np.array(row, int))

def ybin(year): return np.digitize(year, [2015.5, 2016.7, 2018.4])

class LSF:
    """tab[fov, strip, sigma, grid]: profile broadened by a Gaussian of SIG[sigma] mas; tcor[ybin, grid]: additive correction with time."""
    def __init__(s, base):
        s.base = base; n = len(GRID); fr = np.fft.rfftfreq(2 * n, DX)
        ker = np.exp(-2 * (np.pi * fr[None] * SIG[:, None]) ** 2); pad = np.concatenate([base, np.zeros_like(base)], -1)
        s.tab = np.fft.irfft(np.fft.rfft(pad, axis=-1)[..., None, :] * ker, 2 * n, axis=-1)[..., :n]
        s.grad = np.gradient(s.tab, DX, axis=-1)
    def __call__(s, d, u, sig=None):
        f = (d["fov"] - d["fov"].min() * 0)[:, None, None] % 2; st = np.arange(8)[None, :, None]; b = ybin(d["year"])[:, None, None]
        q = np.clip((u + XM) / DX, 0, len(GRID) - 1.001); i = q.astype(int); w = q - i
        def at(t, j): return t[f, st, b, j, i] * (1 - w) + t[f, st, b, j, i + 1] * w
        if sig is None: return at(s.tab, 0), at(s.grad, 0)
        j = np.clip(sig / 10.0, 0, len(SIG) - 1.001)[:, None, None]; k = j.astype(int); v = j - k
        return at(s.tab, k) * (1 - v) + at(s.tab, k + 1) * v, at(s.grad, k) * (1 - v) + at(s.grad, k + 1) * v

def weights(d, A=0.04):
    pk = (d["y"] - d["y"].min(-1, keepdims=True)); return d["m"] / (np.clip(d["y"], 5, None) + RON2 + (A * pk) ** 2)

CAP = 50.0
def solve(d, W, shape, x0, it=6):
    """Free x0, flux per transit; free background per window. Returns loss per transit, x0, flux.
    Loss: each window's chi2 c counts as CAP ln(1 + c / CAP), which limits cosmic rays and passing stars."""
    sw = W.sum(-1, keepdims=True); sw = np.where(sw > 0, sw, 1)
    c = lambda a: a - (W * a).sum(-1, keepdims=True) / sw
    y = c(d["y"]); best = np.full(len(x0), np.inf); bx = x0.copy(); bF = np.zeros(len(x0)); x = x0.copy(); om = np.ones(W.shape[:2])
    for n in range(it):
        p, g = shape(x); p = c(p); g = -c(g)
        wp = (W * p * p).sum(-1); wy = (W * p * y).sum(-1); yy = (W * y * y).sum(-1)
        F = np.clip((om * wy).sum(1) / np.maximum((om * wp).sum(1), 1e-9), 1, None)
        for _ in range(3): cw = np.maximum(yy - 2 * F[:, None] * wy + F[:, None] ** 2 * wp, 0); om = 1 / (1 + cw / CAP); F = np.clip((om * wy).sum(1) / np.maximum((om * wp).sum(1), 1e-9), 1, None)
        cw = np.maximum(yy - 2 * F[:, None] * wy + F[:, None] ** 2 * wp, 0); chi = (CAP * np.log1p(cw / CAP)).sum(1)
        u = chi < best; best[u] = chi[u]; bx[u] = x[u]; bF[u] = F[u]
        pp = (om * wp).sum(1); py = (om * wy).sum(1); gg = (om * (W * g * g).sum(-1)).sum(1); pg = (om * (W * p * g).sum(-1)).sum(1); gy = (om * (W * g * y).sum(-1)).sum(1)
        det = np.maximum(pp * gg - pg ** 2, 1e-12); a = (gg * py - pg * gy) / det; b = (pp * gy - pg * py) / det
        x = bx + np.clip(np.where(u, b / np.clip(a, 1, None), (x - bx) * 0.3), -60, 60)
    return best, bx, bF

def start(d):
    k = np.argmax(d["y"], -1)[..., None]; p = np.take_along_axis(d["x"], k, -1)[..., 0]
    return np.array([np.median(a[m]) for a, m in zip(p, d["m"][:, :, 0])])

def fit_single(d, L, W):
    c, x, F = solve(d, W, lambda x0: L(d, d["x"] - x0[:, None, None]), start(d), 10); return c, x, F

def pair_chi(d, L, W, E, N, f, xs):
    w = (E * np.sin(d["th"]) + N * np.cos(d["th"]))
    def shape(x0):
        u = d["x"] - x0[:, None, None]; p1, g1 = L(d, u); p2, g2 = L(d, u - w[:, None, None]); return (1 - f) * p1 + f * p2, (1 - f) * g1 + f * g2
    r = [solve(d, W, shape, xs - f * w, 5)]
    wide = np.abs(w) > 120
    if wide.any(): r.append(solve(d, W, shape, xs, 5)); r.append(solve(d, W, shape, xs - w, 5))
    C = np.array([a[0] for a in r]); k = C.argmin(0); i = np.arange(len(k))
    return C[k, i], np.array([a[1] for a in r])[k, i], np.array([a[2] for a in r])[k, i]

def ext_chi(d, L, W, a, b, pa, xs):
    s = np.sqrt((a * np.cos(d["th"] - pa)) ** 2 + (b * np.sin(d["th"] - pa)) ** 2)
    return solve(d, W, lambda x0: L(d, d["x"] - x0[:, None, None], s), xs, 5)

RHO = [60, 100, 140, 180, 230, 290, 360, 440]; FR = [0.06, 0.15, 0.3, 0.45]
def fit_pair(d, L, W, xs):
    """Grid, then simplex from the three best separate starts. f = companion share of the light, at most 0.5."""
    G = [(pair_chi(d, L, W, r * np.sin(p), r * np.cos(p), f, xs)[0].sum(), r, p, f) for r in RHO for p in np.radians(np.arange(0, 360, 20 if r > 100 else 40)) for f in FR]
    G.sort(); seeds = []
    for g in G:
        if all(np.hypot(g[1] * np.sin(g[2]) - s[1] * np.sin(s[2]), g[1] * np.cos(g[2]) - s[1] * np.cos(s[2])) > 60 for s in seeds): seeds.append(g)
        if len(seeds) == 3: break
    def obj(q):
        E, N, f = q[0] * 100, q[1] * 100, q[2]
        if not 0.005 < f <= 0.5 or np.hypot(E, N) > 600: return 1e12
        return pair_chi(d, L, W, E, N, f, xs)[0].sum()
    R = [minimize(obj, [r * np.sin(p) / 100, r * np.cos(p) / 100, f], method="Nelder-Mead", options=dict(xatol=2e-3, fatol=0.02, maxiter=300)) for _, r, p, f in seeds]
    r = min(R, key=lambda a: a.fun); E, N = r.x[0] * 100, r.x[1] * 100
    return dict(chi2=r.fun, sep=np.hypot(E, N), pa=np.degrees(np.arctan2(E, N)) % 360, f=r.x[2], E=E, N=N)

def fit_ext(d, L, W, xs):
    def obj(q):
        a, b = q[0] * 100, q[1] * 100
        if a < 0 or b < 0 or a > 390 or b > 390: return 1e12
        return ext_chi(d, L, W, a, b, q[2], xs)[0].sum()
    R = [minimize(obj, [a, b, p], method="Nelder-Mead", options=dict(xatol=2e-3, fatol=0.02, maxiter=300)) for p in np.radians([0, 45, 90, 135]) for a, b in ((.6, .3), (1.6, .5))]
    r = min(R, key=lambda a: a.fun); a, b, p = r.x
    if b > a: a, b, p = b, a, p + np.pi / 2
    return dict(chi2=r.fun, smaj=a * 100, smin=b * 100, pa=np.degrees(p) % 180)

def analyse(d, L, A=0.04):
    """Statistic: chi2(point) - chi2(pair), divided by max(1, reduced chi2 of the pair fit)."""
    W = weights(d, A); cs, xs, Fs = fit_single(d, L, W); dof = int(d["m"].sum() - d["m"][:, :, 0].sum() - 2 * len(cs)); p = fit_pair(d, L, W, xs); e = fit_ext(d, L, W, xs)
    sc = max(1.0, p["chi2"] / (dof - 3)); g = max(1.0, min(p["chi2"], e["chi2"]) / (dof - 3))
    return dict(n=len(cs), dof=dof, flux=np.median(Fs), rchi_point=cs.sum() / dof, rchi_pair=p["chi2"] / (dof - 3), stat=(cs.sum() - p["chi2"]) / sc, sep=p["sep"], pa=p["pa"], f=p["f"],
                stat_ext=(cs.sum() - e["chi2"]) / g, smaj=e["smaj"], smin=e["smin"], pa_ext=e["pa"], pair_minus_ext=(e["chi2"] - p["chi2"]) / g)
