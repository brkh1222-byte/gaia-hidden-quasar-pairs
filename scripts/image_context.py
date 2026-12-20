"""Exploratory, after the image result: (1) stacked Gaia low-resolution spectrum against quasars and stars, (2) chance of a star this close.
Comparison sources in results/images/xp_sources.csv: q257 / q097 = Gaia quasars at redshift 2.55-2.60 / 0.95-0.98 (the two redshifts Gaia
gives the target), star = moving stars of similar colour within 1 deg. Spectra cached in data/epoch_xp/. Writes results/images/context.json, xp_stack.csv."""
import sys, json, time, requests, numpy as np, pandas as pd; from pathlib import Path
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "scripts")); import bench_fetch as B
X = R / "data/epoch_xp"; X.mkdir(exist_ok=True); O = R / "results/images"; T = 2343526055836615168; G = np.arange(5, 56)
num = lambda s: np.array([float(v) if v.strip() not in ("", "null", "NaN") else np.nan for v in str(s).strip("()[]").split(",")])
def stack(i):
    """Median flux per unit of pseudo-wavelength, BP then RP, over all visits."""
    p = X / f"{i}.csv"
    for _ in range(0 if p.exists() else 6):
        r = requests.get("https://gea.esac.esa.int/data-server/data", timeout=300, params=dict(RETRIEVAL_TYPE="EPOCH_SPECTRUM_XP", ID=str(i), RELEASE="Gaia DR4", FORMAT="csv", DATA_STRUCTURE="DATAMODEL_GAIA"))
        if r.ok and r.text.startswith("solution_id"): p.write_text(r.text); break
        time.sleep(8)
    t = pd.read_csv(p); m, e = [], []
    for b in ("bp", "rp"):
        P = [(num(x), num(y)) for x, y in zip(t[b + "_pseudo_wavelength"], t[b + "_flux"])]; P = [a for a in P if len(a[0]) == len(a[1]) > 5]; w, F = (np.concatenate(a) for a in zip(*P)); k = np.isfinite(w) & np.isfinite(F); w, F = w[k], F[k]
        for u in G: v = F[np.abs(w - u) < .75]; m.append(np.median(v)); e.append(1.25 * 1.4826 * np.median(np.abs(v - np.median(v))) / len(v) ** .5)
    return np.array(m), np.array(e)
if __name__ == "__main__":
    s = pd.read_csv(O / "xp_sources.csv"); D = {r.source_id: (r.role, *stack(r.source_id)) for r in s.itertuples()}; n = len(G); o = dict(chi2={}); tab = dict(band=["BP"] * n + ["RP"] * n, pseudo_wavelength=np.r_[G, G])
    _, m, e = D[T]; use = np.r_[(G >= 14) & (G <= 46), (G >= 12) & (G <= 46)]
    for role in ("q257", "q097", "star"):
        M = np.array([np.r_[a[:n] / a[:n].mean(), a[n:] / a[n:].mean()] for q, a, _ in D.values() if q == role]); med = np.median(M, 0); sd = M.std(0, ddof=1); tab[role], tab[role + "_sd"] = med, sd; c = 0
        for h in (slice(0, n), slice(n, 2 * n)):
            k = use[h]; t, er, mo, so = m[h][k], e[h][k], med[h][k], sd[h][k]; a = (t * mo / er**2).sum() / (mo**2 / er**2).sum()
            for _ in range(5): v = er**2 + (a * so) ** 2; a = (t * mo / v).sum() / (mo**2 / v).sum()
            c += ((t - a * mo) ** 2 / v).sum()
        o["chi2"][role] = float(c)
    o["n_bins"] = int(use.sum()); tab["target"] = np.r_[m[:n] / m[:n].mean(), m[n:] / m[n:].mean()]; tab["target_err"] = np.r_[e[:n] / m[:n].mean(), e[n:] / m[n:].mean()]; pd.DataFrame(tab).round(4).to_csv(O / "xp_stack.csv", index=False)
    f = B.svc.run_sync("SELECT phot_g_mean_mag, pmra, pmdec FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',9.897821,-26.543981,1.0))", maxrec=50000).to_table().to_pandas()
    d = f.phot_g_mean_mag.between(18.5, 20.8).sum() / np.pi; p = float(d * np.pi * .2**2 / 3600**2); b = f[f.phot_g_mean_mag.between(19, 20.2)].dropna()
    o.update(density_per_deg2=float(d), chance_within_200mas=p, expected_in_452722=p * 452722, n_pm=len(b), share_of_field_with_pm_below_2=float((np.hypot(b.pmra, b.pmdec) < 2).mean()))
    (O / "context.json").write_text(json.dumps(o, indent=1)); print(json.dumps(o, indent=1))
    # star mixed into the z = 2.57 quasar template: share of light f in each band, shapes normalised per band
    t = pd.read_csv(O / "xp_stack.csv"); mix = {}
    for f in (0, .1, .2, .3, .39, .5, .61, .8, 1):
        c = 0
        for b in ("BP", "RP"):
            q = t[(t.band == b) & use]; mo = (1 - f) * q.q257 + f * q.star; so2 = ((1 - f) * q.q257_sd) ** 2 + (f * q.star_sd) ** 2; a = 1.0
            for _ in range(5): v = q.target_err**2 + a * a * so2; a = (q.target * mo / v).sum() / (mo**2 / v).sum()
            c += ((q.target - a * mo) ** 2 / v).sum()
        mix[f] = round(float(c), 1)
    o["chi2_star_share"] = mix; (O / "context.json").write_text(json.dumps(o, indent=1)); print(mix)
