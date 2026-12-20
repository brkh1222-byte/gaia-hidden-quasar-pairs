"""Figure 2: shape amplitude against brightness-shape correlation for the searched quasar candidates."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = Path(__file__).resolve().parent.parent; d = pd.read_csv(R / "data/scan_search.csv", usecols=["source_id", "phot_g_mean_mag", "b", "ipd_gof_harmonic_amplitude", "phot_g_corr_ipd"])
s = pd.read_csv(R / "results/scan_search/sources.csv"); d = d[(d.b.abs() > 20) & d.phot_g_mean_mag.between(15, 20)]
plt.rcParams.update({"font.size": 8, "font.family": "serif"}); f, a = plt.subplots(figsize=(3.4, 2.9))
a.hexbin(d.phot_g_corr_ipd, np.log10(d.ipd_gof_harmonic_amplitude.clip(1e-3, 10)), gridsize=70, bins="log", cmap="Greys", mincnt=1, linewidths=0, rasterized=True)
n = s[(s.flag != "control") & ~s.seen_before]; hid = (n.gaia_nbr == 0) & n.verified
for m, mk, c, l in ((~hid & (n.flag == "neg"), "o", "#0072B2", "flagged"), (~hid & (n.flag == "pos"), "s", "#999999", "chance sign"), (hid & (n.flag == "neg"), "*", "#D55E00", "flagged, hidden, verified"), (hid & (n.flag == "pos"), "D", "#009E73", "chance, hidden, verified")):
    a.plot(n.phot_g_corr_ipd[m], np.log10(n.ipd_gof_harmonic_amplitude[m]), mk, ms=6 if mk == "*" else 3, color=c, mec="k", mew=.3, label=l)
y = np.log10(.4); a.plot([-1, -.5, -.5], [y, y, 1], "--", color="#D55E00", lw=.8); a.plot([1, .5, .5], [y, y, 1], "--", color="#555555", lw=.8)
a.set(xlim=(-1, 1), ylim=(-2.5, 1), xlabel="Correlation of G flux with the shape pattern", ylabel="log$_{10}$ shape amplitude"); a.legend(fontsize=5.5, loc="lower center", ncol=2); f.tight_layout(); f.savefig(R / "paper/fig2.pdf", dpi=300); f.savefig("/private/tmp/claude-501/s/395142871316/scratchpad/fig2.png", dpi=160)
