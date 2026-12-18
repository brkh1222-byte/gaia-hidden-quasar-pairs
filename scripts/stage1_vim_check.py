"""Positive control: refit stars that have a published Gaia DR4 VIM (photocentre shift with
brightness) solution and compare our shift vector with the catalogue's."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
R = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(R / "src")); import dr4io, varstro
cat = pd.read_csv(R / "data/vim_controls.csv", dtype={"source_id": "Int64"}); rows = []
for _, c in cat.iterrows():
    sid = int(c.source_id); fa, fp = R / f"data/vim_epochs/{sid}.csv", R / f"data/vim_phot/{sid}.csv"
    if not (fa.exists() and fp.exists()): continue
    d = dr4io.load_transits(pd.read_csv(fa)); p = pd.read_csv(fp)
    p = p[(p.g_n_obs > 0) & np.isfinite(p.g_flux) & (p.g_flux > 0) & (p.g_flux_error > 0)]
    d = d.merge(p[["transit_id", "g_flux", "g_flux_error"]], on="transit_id"); d = d[np.isfinite(d.w) & np.isfinite(d.sig)]
    if len(d) < 25: continue
    try: r = varstro.fit_linear(d.t.values, d.psi.values, d.pf.values, d.w.values, d.sig.values, d.g_flux.values, d.g_flux_error.values)
    except Exception as e: print(sid, "ERR", str(e)[:60]); continue
    scale = d.g_flux.mean() / c.ref_flux_g
    rows.append(dict(source_id=sid, g=c.g, n=len(d), cat_ra=c.vim_d_ra, cat_dec=c.vim_d_dec, cat_amp=c.amp, cat_sig=c.significance,
                     our_ra=r["jit_vx"] / scale, our_dec=r["jit_vy"] / scale, our_amp=r["jit_vim_amp"] / scale, our_err=r["jit_vim_amp_err"] / scale, dchi2=r["dchi2"],
                     cat_pa=np.degrees(np.arctan2(c.vim_d_ra, c.vim_d_dec)) % 360, our_pa=r["jit_vim_pa_deg"]))
D = pd.DataFrame(rows); D["dpa"] = np.abs(((D.our_pa - D.cat_pa + 180) % 360) - 180); D["ratio"] = D.our_amp / D.cat_amp
D.to_csv(R / "results/stage1/vim_check.csv", index=False); pd.set_option("display.width", 220)
print(D[["source_id", "g", "n", "cat_amp", "our_amp", "our_err", "ratio", "cat_pa", "our_pa", "dpa", "dchi2"]].round(2).to_string())
print("n", len(D), "| median amp ratio", round(D.ratio.median(), 3), "| median |dPA|", round(D.dpa.median(), 1),
      "| same sign (<90):", int((D.dpa < 90).sum()), "| within 20 deg of same or flipped:", int(((D.dpa < 20) | (D.dpa > 160)).sum()),
      "| corr ra", round(np.corrcoef(D.cat_ra, D.our_ra)[0, 1], 3), "dec", round(np.corrcoef(D.cat_dec, D.our_dec)[0, 1], 3))
