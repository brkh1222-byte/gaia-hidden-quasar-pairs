"""Blind epoch-image search for close pairs among Gaia DR4 quasar candidates. Rules: notes/pair_rules.md
  pair_search.py lists              draw the sets from the catalogue table already on disk -> data/pair_sets.csv
  pair_search.py pull calib|search  download epoch images (6 requests at a time, resumable) -> data/pair_images/
  pair_search.py rehearse           real and shuffled-angle fits of the old controls (no new data)
  pair_search.py fit calib|search   fit every source, real and shuffled angles (resumable; nothing is printed about the statistic)
  pair_search.py report calib       thresholds from the calibration set -> results/pairs/thresholds.json
  pair_search.py report search      the search result, ONCE -> results/pairs/search_summary.json
  pair_search.py compare            a second computer only: does its fit of part 1 agree with the first computer's? (prints differences only)
  pair_search.py inject             completeness: second points added to 200 unflagged Set R sources (after report search)
Workers: one fewer than the processor count, or the number in the environment variable PAIR_WORKERS.
"""
import os, sys, json, time, zlib
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "src")); import imgfit as I
IMG, OLD, O = R / "data/pair_images", R / "data/epoch_images", R / "results/pairs"; SETS = R / "data/pair_sets.csv"
SEED, AMP, N_R, N_CAL_H, N_CAL_R = 20261221, 0.2, 15000, 500, 1000          # sets
NMIN, T0, DEXT, DSEP, DPA, FMIN, SEP, RCHI = 30, 100.0, 100.0, 40.0, 15.0, 0.03, (60.0, 500.0), 2.0   # fit and flag
TARGET = 2343526055836615168
KEYS = ("n", "dof", "flux", "rchi_point", "rchi_pair", "stat", "sep", "pa", "f", "stat_ext", "smaj", "smin", "pa_ext", "pair_minus_ext")
_L = None; WORKERS = int(os.environ.get("PAIR_WORKERS", max(1, (os.cpu_count() or 4) - 1)))
def lsf():
    global _L
    if _L is None: _L = I.LSF(np.load(R / "data/image_lsf.npz")["base"])
    return _L

# ---------------------------------------------------------------- sets
def parent():
    """Same cuts as the scan-direction search (notes/scan_rules.md), on its two catalogue tables together."""
    import astropy.units as u; from astropy.coordinates import SkyCoord
    d = pd.concat([pd.read_csv(R / f"data/scan_{m}.csv", dtype={"source_id": "int64"}) for m in ("search", "calib")], ignore_index=True).drop_duplicates("source_id")
    c = SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg)
    far = (c.separation(SkyCoord(80.9 * u.deg, -69.8 * u.deg)).deg > 12) & (c.separation(SkyCoord(13.2 * u.deg, -72.8 * u.deg)).deg > 6)
    d = d[far & (d.b.abs() > 20) & d.phot_g_mean_mag.between(15, 20) & ~(d.parallax_over_error.abs() > 5) & ~(np.hypot(d.pmra, d.pmdec) > 10)]
    seen = set(pd.read_csv(R / "data/image_sets.csv").source_id) | set(pd.read_csv(R / "data/bench_xmatch.csv", dtype={"source_id": "Int64"}).source_id.dropna().astype("int64")) | {TARGET}
    return d[~d.source_id.isin(seen)].sort_values("source_id").reset_index(drop=True), len(d)

def lists():
    if SETS.exists(): sys.exit("data/pair_sets.csv exists; the sets are drawn once")
    d, n_all = parent(); h = d[d.ipd_gof_harmonic_amplitude > AMP]; rest = d[~(d.ipd_gof_harmonic_amplitude > AMP)]
    r = rest.sample(N_R, random_state=SEED); ch = set(h.sample(N_CAL_H, random_state=SEED + 1).source_id); cr = set(r.sample(N_CAL_R, random_state=SEED + 2).source_id)
    s = pd.concat([h.assign(set="H"), r.assign(set="R")]); s["calib"] = s.source_id.isin(ch | cr)
    s = s.sort_values("source_id")[["source_id", "set", "calib", "ra", "dec", "b", "phot_g_mean_mag", "bp_rp", "ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak", "phot_g_corr_ipd", "redshift_qsoc"]]
    s.to_csv(SETS, index=False); print("after cuts", n_all, "| not seen before", len(d), "| H", len(h), "| rest", len(rest), "| R", len(r), "| calibration", int(s.calib.sum()), "| search", int((~s.calib).sum()))

def ids(mode):
    s = pd.read_csv(SETS, dtype={"source_id": "int64"}); return [int(i) for i in s[s.calib == (mode == "calib")].source_id]

# ---------------------------------------------------------------- download
def ask(batch):
    """One request -> header and rows by source. A reply that is cut short (no final newline, or a line without a source id) is asked for again."""
    import requests
    for n in range(10):
        try:
            r = requests.get("https://gea.esac.esa.int/data-server/data", timeout=900, params=dict(RETRIEVAL_TYPE="EPOCH_IMAGE", ID=",".join(map(str, batch)), RELEASE="Gaia DR4", FORMAT="csv", DATA_STRUCTURE="DATAMODEL_GAIA"))
            if r.ok and not r.text.strip(): return "", {}
            if not (r.ok and r.text.startswith("solution_id") and r.text.endswith("\n")): raise ValueError(r.status_code)
            L = [l for l in r.text.splitlines(keepends=True) if l.strip()]; rows = {}
            for l in L[1:]: rows.setdefault(l.split(",", 2)[1], []).append(l)          # IndexError on a broken line -> retry
            if set(rows) - set(map(str, batch)): raise ValueError("unknown source in reply")
            return L[0], rows
        except Exception: time.sleep(20 * (n + 1))
    return None, None
def get(batch):
    head, rows = ask(batch)
    if head is None: return 0
    for i in batch:
        h, r = head, rows.get(str(i))
        if not r:                                                                # no rows in the batch reply: ask for this source alone before recording "no data"
            h, one_ = ask([i])
            if h is None: continue
            r = one_.get(str(i))
        (IMG / f"{i}.csv").write_text(h + "".join(r)) if r else (IMG / f"{i}.none").write_text("")
    return len(batch)

def pull(mode):
    IMG.mkdir(parents=True, exist_ok=True); todo = [i for i in ids(mode) if not (IMG / f"{i}.csv").exists() and not (IMG / f"{i}.none").exists()]
    print(mode, len(ids(mode)), "ids,", len(todo), "to fetch", flush=True); done, t = 0, time.time()
    with ThreadPoolExecutor(6) as P:
        for k, n in enumerate(P.map(get, [todo[j:j + 4] for j in range(0, len(todo), 4)])):
            done += n
            if k % 50 == 49: print(done, "of", len(todo), "in", round((time.time() - t) / 60), "min", flush=True)
    left = [i for i in ids(mode) if not (IMG / f"{i}.csv").exists() and not (IMG / f"{i}.none").exists()]
    print("DONE" if not left else f"NOT DONE: {len(left)} missing, run again", flush=True)

# ---------------------------------------------------------------- fit
def sub(d, k): return {a: b[k] for a, b in d.items()}
def halves(d, L):
    k = np.argsort(d["year"]); h = len(k) // 2; a, e = (I.analyse(sub(d, x), L) for x in (k[:h], k[h:])); per = 180 if max(a["f"], e["f"]) > .4 else 360
    return abs(a["sep"] - e["sep"]), abs((a["pa"] - e["pa"] + per / 2) % per - per / 2)
def shape_ok(r): return r["pair_minus_ext"] > DEXT and r["f"] >= FMIN and SEP[0] <= r["sep"] <= SEP[1] and r["rchi_pair"] < RCHI
def both(d, L, pre):
    """Fit; the two half fits are made only where the lowest possible threshold and the shape conditions are met."""
    r = I.analyse(d, L); o = {pre + k: float(r[k]) for k in KEYS}
    if r["stat"] > T0 and shape_ok(r): o[pre + "half_dsep"], o[pre + "half_dpa"] = map(float, halves(d, L))
    return o
def one(a):
    i, folder = a; f = Path(folder) / f"{i}.csv"
    if not f.exists(): return dict(source_id=i, status="no data")
    try:
        d = I.read(f)
        if len(d["th"]) < NMIN: return dict(source_id=i, status="too few visits", n=len(d["th"]))
        L = lsf(); s = dict(d); s["th"] = np.random.default_rng(zlib.crc32(str(i).encode())).permutation(d["th"])      # chance control: scan angles shuffled among the visits
        return dict(source_id=i, status="ok", **both(d, L, ""), **both(s, L, "sh_"))
    except Exception as e: return dict(source_id=i, status="error " + str(e)[:60])

def fit(mode):
    P_ = O / f"parts_{mode}"; P_.mkdir(parents=True, exist_ok=True); todo = ids(mode) if mode != "rehearse" else None
    if mode == "rehearse":
        s = pd.read_csv(R / "data/image_sets.csv"); todo = [int(i) for i in s[s.role.isin(["ordinary", "double", "galaxy"])].source_id]
    folder = OLD if mode == "rehearse" else IMG; ch = [todo[j:j + 200] for j in range(0, len(todo), 200)]; t = time.time()
    here = lambda c: all((IMG / f"{i}.csv").exists() or (IMG / f"{i}.none").exists() for i in c)
    with Pool(WORKERS) as P:
        while True:                                                           # the download may still be running: any part whose images are all here is fitted, in any order
            left = [k for k in range(len(ch)) if not (P_ / f"{k:04d}.csv").exists()]
            if not left: break
            ready = [k for k in left if mode == "rehearse" or here(ch[k])]
            if not ready: time.sleep(60); continue
            for k in ready:
                pd.DataFrame(P.map(one, [(i, str(folder)) for i in ch[k]], chunksize=2)).to_csv(P_ / f"{k:04d}.csv", index=False); print("part", k + 1, "of", len(ch), "|", len(left) - 1 - ready.index(k), "left |", round((time.time() - t) / 60), "min", flush=True)
    print("FIT DONE", flush=True)                                             # report() refuses nothing here: it reads whatever parts exist, so run it only after FIT DONE

def table(mode):
    P_ = O / f"parts_{mode}"; d = pd.concat([pd.read_csv(f, dtype={"source_id": "int64"}) for f in sorted(P_.glob("*.csv"))], ignore_index=True)
    for c in ("half_dsep", "half_dpa", "sh_half_dsep", "sh_half_dpa", "stat", "sh_stat"):
        if c not in d: d[c] = np.nan
    return d
def clean(d, T, pre=""):
    g = lambda k: d[pre + k]
    return (g("stat") > T) & (g("pair_minus_ext") > DEXT) & (g("f") >= FMIN) & g("sep").between(*SEP) & (g("rchi_pair") < RCHI) & (g("half_dsep") < DSEP) & (g("half_dpa") < DPA)
def shape(d, pre=""):
    g = lambda k: d[pre + k]
    return (g("pair_minus_ext") > DEXT) & (g("f") >= FMIN) & g("sep").between(*SEP) & (g("rchi_pair") < RCHI) & (g("half_dsep") < DSEP) & (g("half_dpa") < DPA)

# ---------------------------------------------------------------- second computer, completeness
def compare():
    """The threshold was fixed on the first computer. Part 1 of the search, fitted there before the move, is compared with this computer's fit of the
    same 200 sources. Only differences are printed, never a statistic."""
    a = pd.read_csv(O / "check_first_computer_part1.csv", dtype={"source_id": "int64"}); b = pd.read_csv(O / "parts_search/0000.csv", dtype={"source_id": "int64"}); m = a.merge(b, on="source_id", suffixes=("_a", "_b"))
    for c in ("half_dsep", "half_dpa", "sh_half_dsep", "sh_half_dpa"):
        for s in ("_a", "_b"):
            if c + s not in m: m[c + s] = np.nan
    ok = m[(m.status_a == "ok") & (m.status_b == "ok")]; rel = lambda c: float(((ok[c + "_a"] - ok[c + "_b"]).abs() / (1 + ok[c + "_a"].abs())).max())
    A, B = ({p + k: ok[p + k + s] for k in ("stat", "pair_minus_ext", "f", "sep", "rchi_pair", "half_dsep", "half_dpa") for p in ("", "sh_")} for s in ("_a", "_b"))
    fl = lambda D, p: (D[p + "stat"] > T0) & (D[p + "pair_minus_ext"] > DEXT) & (D[p + "f"] >= FMIN) & D[p + "sep"].between(*SEP) & (D[p + "rchi_pair"] < RCHI) & (D[p + "half_dsep"] < DSEP) & (D[p + "half_dpa"] < DPA)
    out = dict(sources=len(m), same_status=int((m.status_a == m.status_b).sum()), largest_relative_difference={c: rel(c) for c in ("stat", "sh_stat", "pair_minus_ext", "sep", "f")},
               flag_differs=int((fl(A, "") != fl(B, "")).sum() + (fl(A, "sh_") != fl(B, "sh_")).sum()))
    (O / "compare_computers.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
    print("AGREES" if out["flag_differs"] == 0 and out["same_status"] == len(m) and out["largest_relative_difference"]["stat"] < 0.02 else "DIFFERS: stop and report this before going on")

INJ_SEP, INJ_F, INJ_N = (60, 90, 120, 180, 250, 350), (0.03, 0.1, 0.2, 0.4), 200
def inj(a):
    """Add a model second point to the real windows, with Poisson noise, and refit from scratch with the same flag (as scripts/image_explore.py)."""
    i, sep, f, pa, seed, T = a
    try:
        d = I.read(IMG / f"{i}.csv"); L = lsf(); W = I.weights(d); _, x, F = I.fit_single(d, L, W); w = sep * np.sin(d["th"]) * np.sin(np.radians(pa)) + sep * np.cos(d["th"]) * np.cos(np.radians(pa))
        p, _ = L(d, d["x"] - (x + w)[:, None, None]); add = np.clip(p * (F * f / (1 - f))[:, None, None], 0, None); d["y"] = np.where(d["m"], d["y"] + np.random.default_rng(seed).poisson(add), d["y"])
        r = I.analyse(d, L); o = dict(source_id=i, sep_in=sep, f_in=f, pa_in=pa, **{k: float(r[k]) for k in KEYS}); o["clean"] = False
        if r["stat"] > T and shape_ok(r): o["half_dsep"], o["half_dpa"] = map(float, halves(d, L)); o["clean"] = bool(o["half_dsep"] < DSEP and o["half_dpa"] < DPA)
        return o
    except Exception as e: return dict(source_id=i, sep_in=sep, f_in=f, pa_in=pa, error=str(e)[:60])
def inject(ids_=None, T=None):
    if ids_ is None:
        if (O / "injections.csv").exists(): sys.exit("already run")
        s = pd.read_csv(O / "search.csv", dtype={"source_id": "int64"}); T = json.loads((O / "thresholds.json").read_text())["threshold"]
        ids_ = [int(i) for i in s[(s.set == "R") & (s.status == "ok") & ~s.clean & ~s.sh_clean].source_id.sort_values().sample(INJ_N, random_state=SEED + 3)]
    rng = np.random.default_rng(SEED + 4); jobs = [(i, sep, f, float(rng.uniform(0, 360)), int(rng.integers(1 << 31)), T) for i in ids_ for sep in INJ_SEP for f in INJ_F]
    with Pool(WORKERS) as P: j = pd.DataFrame(P.map(inj, jobs, chunksize=4))
    return j
def inject_report(j):
    j.to_csv(O / "injections.csv", index=False); t = j.groupby(["sep_in", "f_in"]).clean.mean().unstack().round(2); t.to_csv(O / "injections_table.csv"); print("share of added second points recovered as clean pairs (rows: separation in mas, columns: share of light)"); print(t.to_string())

# ---------------------------------------------------------------- reports
def report(mode):
    from scipy.stats import binomtest
    if mode == "rehearse":
        d = table(mode).merge(pd.read_csv(R / "data/image_sets.csv")[["source_id", "role", "name"]], on="source_id"); d.to_csv(O / "rehearsal.csv", index=False)
        for role, g in d.groupby("role"):
            print(role, len(g), "| clean pair, real angles:", int(clean(g, T0).sum()), "| shuffled:", int(clean(g, T0, "sh_").sum()), "| statistic median real", round(g.stat.median(), 1), "shuffled", round(g.sh_stat.median(), 1),
                  "| largest shuffled", round(g.sh_stat.max(), 1), "| largest shuffled that meets the other conditions", round(g.sh_stat[shape(g, "sh_")].max(), 1))
        return
    d = table(mode).merge(pd.read_csv(SETS, dtype={"source_id": "int64"}), on="source_id"); ok = d[d.status == "ok"]
    if mode == "calib":
        m = ok.sh_stat[shape(ok, "sh_")].max(); T = float(max(T0, 2 * m)) if np.isfinite(m) else T0
        out = dict(listed=len(d), fitted=len(ok), status=d.status.value_counts().to_dict(), largest_shuffled_meeting_other_conditions=None if not np.isfinite(m) else float(m), threshold=T,
                   clean_real=int(clean(ok, T).sum()), clean_shuffled=int(clean(ok, T, "sh_").sum()), by_set={s: dict(fitted=len(g), clean_real=int(clean(g, T).sum()), clean_shuffled=int(clean(g, T, "sh_").sum())) for s, g in ok.groupby("set")},
                   statistic_percentiles_real={str(p): float(np.percentile(ok.stat, p)) for p in (50, 90, 99, 99.9)}, statistic_percentiles_shuffled={str(p): float(np.percentile(ok.sh_stat, p)) for p in (50, 90, 99, 99.9)})
        d.assign(clean=clean(d, T), sh_clean=clean(d, T, "sh_")).to_csv(O / "calib.csv", index=False); (O / "thresholds.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1)); return
    if (O / "search_summary.json").exists(): sys.exit("already run once")
    T = json.loads((O / "thresholds.json").read_text())["threshold"]; d["clean"], d["sh_clean"] = clean(d, T), clean(d, T, "sh_"); ok = d[d.status == "ok"]
    d["extended"] = (d.stat_ext > T) & (d.pair_minus_ext < -DEXT); a, b = int(ok.clean.sum()), int(ok.sh_clean.sum())
    out = dict(threshold=T, listed=len(d), fitted=len(ok), status=d.status.value_counts().to_dict(), clean_real=a, clean_shuffled=b, p_real_over_shuffled=float(binomtest(a, a + b, .5, alternative="greater").pvalue) if a + b else None,
               extended=int(d.extended.sum()), by_set={s: dict(fitted=int((g.status == "ok").sum()), clean_real=int(g.clean.sum()), clean_shuffled=int(g.sh_clean.sum()), extended=int(g.extended.sum())) for s, g in d.groupby("set")})
    d.to_csv(O / "search.csv", index=False); d[d.clean | d.sh_clean].to_csv(O / "search_flagged.csv", index=False); (O / "search_summary.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))

if __name__ == "__main__":
    O.mkdir(parents=True, exist_ok=True); a = sys.argv[1:]
    if a[0] == "lists": lists()
    elif a[0] == "pull": pull(a[1])
    elif a[0] == "rehearse": fit("rehearse"); report("rehearse")
    elif a[0] == "fit": fit(a[1])
    elif a[0] == "report": report(a[1])
    elif a[0] == "compare": compare()
    elif a[0] == "inject": inject_report(inject())
