"""Figure 3: the flagged source is two points. Left, centre: stacked image profiles. Right: Gaia low-resolution blue spectrum."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "src")); import imgfit as I
L = I.LSF(np.load(R / "data/image_lsf.npz")["base"]); d = I.read(R / "data/epoch_images/2343526055836615168.csv"); r = json.loads((R / "results/images/target.json").read_text()); W = I.weights(d)
E, N = r["sep"] * np.sin(np.radians(r["pa"])), r["sep"] * np.cos(np.radians(r["pa"])); _, xs, _ = I.fit_single(d, L, W); _, x0, F = I.pair_chi(d, L, W, E, N, r["f"], xs); w = E * np.sin(d["th"]) + N * np.cos(d["th"])
u = d["x"] - (x0 + r["f"] * w)[:, None, None]; p = (1 - r["f"]) * L(d, d["x"] - x0[:, None, None])[0] + r["f"] * L(d, d["x"] - (x0 + w)[:, None, None])[0]; one = L(d, u)[0]
bg = lambda q: np.where(d["m"], (W * (d["y"] - F[:, None, None] * q)).sum(-1, keepdims=True) / np.maximum(W.sum(-1, keepdims=True), 1e-12), 0); y = (d["y"] - bg(p)) / F[:, None, None]
sg = np.where(w >= 0, 1, -1)[:, None, None]; pk = one.max(); B = np.arange(-310, 311, 20); C = (B[1:] + B[:-1]) / 2
def st(a, k): v = (u * sg)[k][d["m"][k]]; z = a[k][d["m"][k]] / pk; return np.array([np.median(z[(v >= l) & (v < h)]) for l, h in zip(B[:-1], B[1:])]), np.array([1.25 * z[(v >= l) & (v < h)].std() / max(((v >= l) & (v < h)).sum(), 1) ** .5 for l, h in zip(B[:-1], B[1:])])
plt.rcParams.update({"font.size": 8, "font.family": "serif"}); f, ax = plt.subplots(1, 3, figsize=(7.1, 2.6))
for a, k, t in ((ax[0], np.abs(w) > .87 * r["sep"], "Scans along the pair"), (ax[1], np.abs(w) < .5 * r["sep"], "Scans across the pair")):
    m, e = st(y, k); a.errorbar(C, m, e, fmt="o", ms=3, mfc="none", color="black", lw=.8, label="Data", zorder=3); a.plot(C, st(one, k)[0], "--", color="#0072B2", lw=1.2, label="One point"); a.plot(C, st(p, k)[0], "-", color="#D55E00", lw=1.3, label="Two points")
    a.set_title(f"{t} ({k.sum()} visits)", fontsize=7); a.set_xlabel("Position along scan (mas)"); a.set_ylim(-.06, 1.12); print(t, k.sum())
ax[0].set_ylabel("Light (peak of one point = 1)"); ax[0].legend(fontsize=6, frameon=False, loc="upper left", handlelength=1.4)
s = pd.read_csv(R / "results/images/xp_stack.csv"); s = s[(s.band == "BP") & s.pseudo_wavelength.between(10, 45)]; a = ax[2]; x = s.pseudo_wavelength
for c, n, col in (("q257", "Quasars, $z\\approx2.57$", "#D55E00"), ("star", "Stars", "#0072B2")): a.fill_between(x, s[c] - s[c + "_sd"], s[c] + s[c + "_sd"], color=col, alpha=.2, lw=0); a.plot(x, s[c], color=col, lw=1.2, label=n)
a.errorbar(x, s.target, s.target_err, fmt="o", ms=2.5, color="black", lw=.8, label="Flagged source"); a.legend(fontsize=6, frameon=False); a.set_title("Gaia blue spectrum", fontsize=7); a.set_xlabel("Pseudo-wavelength (red to the left)"); a.set_ylabel("Relative flux")
f.tight_layout(); f.savefig(R / "paper/fig3.pdf"); f.savefig("/private/tmp/claude-501/s/395142871316/scratchpad/fig3.png", dpi=170)
