"""Figure 1: per-visit G magnitude against scan angle, for the flagged census source, a known double and an ordinary quasar."""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "scripts")); import stage1b_test as T
F = pd.read_csv(R / "results/census/followup_scan.csv"); o = F[F["sample"] == "ordinary"]
q = o.iloc[(o.scan_share_of_variance - o.scan_share_of_variance.median()).abs().argsort().iloc[0]]
P = [("Gaia DR4 2343526055836615168\n(flagged census source)", 2343526055836615168, "stage1b"), ("J0918+3512\n(known double, 0.18 arcsec)", 714452313448155264, "bench"), (f"Gaia DR4 {int(q.source_id)}\n(typical ordinary quasar)", int(q.source_id), "stage1b")]
plt.rcParams.update({"font.size": 8, "font.family": "serif"}); f, ax = plt.subplots(1, 3, figsize=(7.1, 2.5))
for a, (n, s, d) in zip(ax, P):
    t = T.load(s, R / f"data/{d}_epochs", R / f"data/{d}_phot"); r = F[F.source_id == s].iloc[0]; y = t.g_mag_t.values; tt = t.t.values; p = t.psi.values
    X = np.c_[np.ones(len(tt)), tt, tt**2, np.cos(2 * p), np.sin(2 * p)]; c = np.linalg.lstsq(X, y, rcond=None)[0]; yy = y - X[:, 1:3] @ c[1:3]; g = np.linspace(0, np.pi, 200)
    a.plot(np.degrees(p) % 180, yy, "o", ms=3, mfc="none", color="#0072B2", mew=.8); a.plot(np.degrees(g), c[0] + c[3] * np.cos(2 * g) + c[4] * np.sin(2 * g), "-", color="#D55E00", lw=1.3)
    m = np.median(yy); a.set_ylim(m + .75, m - .75); a.set_xlim(0, 180); a.set_xticks([0, 45, 90, 135, 180]); a.set_title(n, fontsize=7); a.set_xlabel("Scan position angle (deg, mod 180)"); a.text(.04, .05, f"{100*r.scan_share_of_variance:.0f}% of variance follows scan angle", transform=a.transAxes, fontsize=6.5)
ax[0].set_ylabel("G (mag, slow trend removed)"); f.tight_layout(); f.savefig(R / "paper/fig1.pdf"); f.savefig("/private/tmp/claude-501/s/395142871316/scratchpad/fig1.png", dpi=150)
