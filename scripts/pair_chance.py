"""Check 5 of the blind epoch-image search (notes/pair_rules.md): chance stars.
  pair_chance.py survey   Legacy Surveys counts around 300 random searched sources -> results/pairs/chance_fields_survey.csv
  pair_chance.py gaia     Gaia DR4 counts around the same 300 -> results/pairs/chance_fields_gaia.csv
  pair_chance.py report   expected chance stars, Mark 2 and the Set R rate -> results/pairs/chance.csv, chance_summary.json
Choices the rules leave open, fixed before the checked candidate list was read: 300 fields drawn from the fitted search sources (seed SEED);
second-point magnitude G2 = G - 2.5 log10(share); G2 <= 20.5 uses all Gaia sources within 0.2 deg, fainter uses Legacy Surveys point sources
(type PSF, DR10) within 0.1 deg with r taken as G; a candidate without survey coverage and G2 > 20.5 is "not estimated".
AS WRITTEN: for each hidden candidate, N_searched * mean density(brighter than G2) * pi * sep^2, summed over the candidates.
EXPLORATORY: number of chance stars the search should flag, from the density, the share and separation limits of the flag and the measured
completeness; for Set R over its own sources, for Set H also as an upper limit in which every chance star of the 476,567 parent quasars lands in Set H."""
import sys, json, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, pyvo
from scipy.stats import poisson, beta
O = Path(__file__).resolve().parent.parent / "results/pairs"; SEED, NF, RG, RS = 20261225, 300, 0.2, 0.1
EDGE = np.round(np.arange(14, 24.01, 0.1), 1); PARENT, N_H, N_H_SEARCH = 476567, 9991, 9491
def fields():
    s = pd.read_csv(O / "search.csv", dtype={"source_id": "int64"}); return s[s.status == "ok"].sample(NF, random_state=SEED).reset_index(drop=True)
def ask(url, sql, tries=60):
    for k in range(tries):
        try: return pyvo.dal.TAPService(url).run_sync(sql, maxrec=200000).to_table().to_pandas()
        except Exception as e: err = e; time.sleep(min(3 + 3 * k, 60))
    raise err
def survey(r):
    t = ask("https://datalab.noirlab.edu/tap", f"SELECT type, flux_r FROM ls_dr10.tractor WHERE 't'=Q3C_RADIAL_QUERY(ra,dec,{r.ra:.7f},{r.dec:.7f},{RS}) AND flux_r > 0.25", 12)
    m = 22.5 - 2.5 * np.log10(t.flux_r.astype(float)); return m[t.type.astype(str).str.strip() == "PSF"]
def gaia(r):
    t = ask("https://gea.esac.esa.int/tap-server/tap", f"SELECT phot_g_mean_mag AS g FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({r.ra:.7f},{r.dec:.7f},{RG})) AND phot_g_mean_mag < 21")
    return t.g.astype(float)
def counts(kind):
    f = O / f"chance_fields_{kind}.csv"; have = pd.read_csv(f, dtype={"source_id": "int64"}) if f.exists() else pd.DataFrame(columns=["source_id"]); F = fields(); todo = [r for r in F.itertuples() if r.source_id not in set(have.source_id)]
    fn, area = (survey, np.pi * RS**2) if kind == "survey" else (gaia, np.pi * RG**2); rows = have.to_dict("records")
    def one(r):
        m = fn(r); return dict(source_id=r.source_id, n=len(m), **{f"{e:.1f}": (m <= e).sum() / area for e in EDGE})
    with ThreadPoolExecutor(4 if kind == "survey" else 1) as P:
        for k, x in enumerate(P.map(one, todo)):
            rows.append(x)
            if k % 20 == 19: pd.DataFrame(rows).to_csv(f, index=False); print(kind, len(rows), "of", NF, flush=True)
    pd.DataFrame(rows).to_csv(f, index=False); print(kind, "DONE", len(rows), "fields,", sum(x["n"] == 0 for x in rows), "without any entry", flush=True)
def report():
    c = [f"{e:.1f}" for e in EDGE]; S, G = (pd.read_csv(O / f"chance_fields_{k}.csv") for k in ("survey", "gaia")); cov = S[S.n > 0]; ds, dg = cov[c].mean().values, G[c].mean().values
    dens = lambda m: np.where(np.asarray(m) <= 20.5, np.interp(m, EDGE, dg), np.interp(m, EDGE, ds))                     # per square degree, brighter than m
    s = pd.read_csv(O / "search.csv"); s = s[s.status == "ok"]; a = pd.read_csv(O / "checks_search.csv", dtype={"source_id": "int64"}); h = a[a.hidden_candidate].copy(); N = len(s)
    h["g2"] = h.phot_g_mean_mag - 2.5 * np.log10(h.f); h["expected"] = N * dens(h.g2) * np.pi * (h.sep / 3.6e6) ** 2; h.loc[(h.g2 > 20.5) & h.ls.isna(), "expected"] = np.nan
    j = pd.read_csv(O / "injections.csv"); C = j.groupby(["sep_in", "f_in"]).clean.mean().unstack(); lf, ls_ = np.log(C.columns.values.astype(float)), C.index.values.astype(float)
    fe = np.exp(np.linspace(np.log(.03), np.log(.5), 41)); se = np.linspace(60, 500, 45); fm, sm = np.sqrt(fe[1:] * fe[:-1]), (se[1:] + se[:-1]) / 2; ring = np.pi * np.diff((se / 3.6e6) ** 2)
    at_f = np.array([np.interp(np.log(fm), lf, row) for row in C.values]); comp = np.array([np.interp(sm, ls_, at_f[:, k]) for k in range(len(fm))]); area = comp @ ring     # effective area for each share
    def per_source(g): m = g[:, None] - 2.5 * np.log10(fe)[None, :]; return np.clip(dens(m)[:, :-1] - dens(m)[:, 1:], 0, None) @ area
    gR = s[s.set == "R"].phot_g_mean_mag.values; mean = per_source(gR).mean(); nR = len(gR); H, R = h[h.set == "H"], h[h.set == "R"]; k = len(R); p = lambda n, e: float(poisson.sf(n - 1, e)); e = float(h.expected.sum()); n = int(h.expected.notna().sum())
    up = mean * PARENT * N_H_SEARCH / N_H
    o = dict(searched=N, hidden_candidates=len(h), hidden_H=len(H), hidden_R=k, fields_with_survey=len(cov), density_G20_5_gaia=float(np.interp(20.5, EDGE, dg)), density_r20_5_survey=float(np.interp(20.5, EDGE, ds)), density_r22_survey=float(np.interp(22, EDGE, ds)),
        as_written=dict(candidates_estimated=n, not_estimated=len(h) - n, expected=e, poisson_p=p(n, e), mark2_met=bool(p(n, e) < .01)),
        set_R=dict(fitted=nR, hidden=k, rate=k / nR, low95=float(beta.ppf(.025, k, nR - k + 1)) if k else 0.0, high95=float(beta.ppf(.975 if k else .95, k + 1, nR - k))),
        exploratory=dict(chance_per_source=float(mean), set_R_expected=float(mean * nR), set_R_p=p(k, mean * nR), set_H_expected_if_like_R=float(mean * (N - nR)), set_H_upper_all_parent_chance=float(up), set_H_p_against_upper=p(len(H), up)))
    h.to_csv(O / "chance.csv", index=False); (O / "chance_summary.json").write_text(json.dumps(o, indent=1)); print(json.dumps(o, indent=1))
if __name__ == "__main__": report() if sys.argv[1] == "report" else counts(sys.argv[1])
