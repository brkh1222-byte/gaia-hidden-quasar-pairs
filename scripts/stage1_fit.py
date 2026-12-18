"""Stage 1: fit every benchmark and control source that has both epoch astrometry and epoch
photometry. Writes results/stage1/fits_<set>.csv. Exploratory method test on known cases;
nothing here is the blind search.
Usage: stage1_fit.py bench|control [--nperm 999]"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
R = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(R / "src"))
import dr4io, varstro

ERR = pd.read_csv(R / "data/dr4_AdditionalErrorsGfov.csv")

def renorm_flux_err(flux, err, gmag):
    """DPAC renormalisation: add the published per-magnitude-bin flux error in quadrature."""
    add = np.interp(gmag, ERR.gfov_mag.values, ERR.AdditionalFluxError.values)
    return np.hypot(err, add)

def one(sid, adir, pdir, nperm, rng):
    a = pd.read_csv(adir / f"{sid}.csv"); p = pd.read_csv(pdir / f"{sid}.csv")
    d = dr4io.load_transits(a)
    out = dict(source_id=sid, n_astro=len(d), multipeak_frac=float(d.multipeak.mean()) if len(d) else np.nan,
               blended_frac=float(d.blended.mean()) if len(d) else np.nan)
    p = p[(p.g_n_obs > 0) & np.isfinite(p.g_flux) & (p.g_flux > 0) & np.isfinite(p.g_flux_error) & (p.g_flux_error > 0)]
    d = d.merge(p[["transit_id", "g_flux", "g_flux_error", "g_mag"]].rename(columns={"g_mag": "g_mag_t"}), on="transit_id")
    d = d[np.isfinite(d.w) & np.isfinite(d.sig)]
    out["n"] = len(d)
    if len(d) < 25:
        return out
    fe = renorm_flux_err(d.g_flux.values, d.g_flux_error.values, d.g_mag_t.values)
    args = (d.t.values, d.psi.values, d.pf.values, d.w.values, d.sig.values, d.g_flux.values, fe)
    try:
        r = varstro.fit_linear(*args)
        ns = varstro.null_shuffle(*args, n=nperm, rng=rng)
    except Exception as e:
        out["error"] = str(e)[:80]; return out
    out.update(g_med=float(np.median(d.g_mag_t)), flux_rms_frac=float(np.std(d.g_flux) / np.mean(d.g_flux)),
               flux_snr_var=float(np.std(d.g_flux) / np.median(fe)), sig_med=float(np.median(d.sig)),
               chi2_0=r["chi2_0"], dof0=r["dof0"], uwe0=float(np.sqrt(r["chi2_0"] / r["dof0"])),
               dchi2=r["dchi2"], p_chi2=r["p_chi2"], F=r["F"], p_F=r["p_F"], jitter=r["jitter"], p_jit=r["p_jit"],
               p_perm=ns["p_value"], vx=r["jit_vx"], vy=r["jit_vy"], vim_amp=r["jit_vim_amp"],
               vim_amp_err=r["jit_vim_amp_err"], vim_pa=r["jit_vim_pa_deg"], vim_pa_err=r["jit_vim_pa_err_deg"],
               plx=r["p0"][4], pm=float(np.hypot(r["p0"][2], r["p0"][3])))
    return out

if __name__ == "__main__":
    which = sys.argv[1]; nperm = int(sys.argv[sys.argv.index("--nperm") + 1]) if "--nperm" in sys.argv else 999
    adir, pdir = R / f"data/{which}_epochs", R / f"data/{which}_phot"
    ids = sorted(int(f.stem) for f in adir.glob("*.csv") if (pdir / f.name).exists())
    rng = np.random.default_rng(1); rows = [one(s, adir, pdir, nperm, rng) for s in ids]
    out = R / "results/stage1"; out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows); df.to_csv(out / f"fits_{which}.csv", index=False)
    print(which, len(df), "sources;", int((df.get("n", 0) >= 25).sum()), "fitted")
