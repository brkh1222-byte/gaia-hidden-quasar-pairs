"""Figure 3: blind epoch-image search. Separation and share of light of the fainter point, over the measured completeness."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = Path(__file__).resolve().parent.parent; P = R / "results/pairs"
c = pd.read_csv(P / "checks_search.csv"); h = pd.read_csv(P / "hand_checks.csv"); t = pd.read_csv(P / "injections_table.csv", index_col=0)
c = c[c.clean]; listed = c[c.gaia_second_entry]; good, doubt = h[h.doubt.isna()], h[h.doubt.notna()]; assert (len(c), len(listed), len(h), len(doubt)) == (122, 45, 65, 15)
plt.rcParams.update({"font.size": 8, "font.family": "serif"}); f, a = plt.subplots(figsize=(3.4, 3.0))
X, Y = np.meshgrid(t.index.astype(float), t.columns.astype(float))
q = a.contour(X, Y, t.values.T, levels=[.25, .75], colors="#555555", linewidths=.9, linestyles=["--", "-"])
a.plot(listed.sep, listed.f, "s", ms=3, color="#999999", mec="k", mew=.3, label="Gaia lists two (45)")
a.plot(doubt.sep, doubt.f, "x", ms=4, color="#D55E00", label="hidden, doubtful (15)")
a.plot(good.sep, good.f, "o", ms=3.4, color="#0072B2", mec="k", mew=.3, label="hidden (50)")
j = h[h.source_id == 2447877169671787904].iloc[0]; a.annotate("J0002$-$0343", (j.sep, j.f), xytext=(62, .27), fontsize=6.5, arrowprops=dict(arrowstyle="-", lw=.5))
a.plot([118.2], [.393], "*", ms=9, color="#F0E442", mec="k", mew=.5, label="first candidate (not blind)")
a.set(xlim=(55, 505), ylim=(.027, .52), yscale="log", xlabel="Separation (mas)", ylabel="Share of light from the fainter point"); a.set_yticks([.03, .1, .2, .4], ["0.03", "0.1", "0.2", "0.4"]); a.minorticks_off()
a.legend(fontsize=5.5, loc="upper center", bbox_to_anchor=(.5, 1.17), ncol=2, frameon=False); f.tight_layout(); f.savefig(R / "paper/fig4.pdf"); f.savefig("/private/tmp/claude-501/s/303798797198/scratchpad/fig4.png", dpi=200)
