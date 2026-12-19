"""Epoch photometry from ESA's bulk repository (cdn.gea.esac.esa.int), for when DataLink is down.
Same DR4 product (epoch_photometry), read by HTTP ranges so only the needed row groups are downloaded.
  fetch_phot_bulk.py check    compare with DataLink files already on disk (8 old sources); must be identical
  fetch_phot_bulk.py census   write data/stage1b_phot/<source_id>.csv for the census list and Set Q
"""
import io, re, sys, time, threading
from bisect import bisect_right
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq, requests
R = Path(__file__).resolve().parent.parent
BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"
COLS = ["source_id", "transit_id", "g_n_obs", "g_obs_time", "g_flux", "g_flux_error", "g_mag"]
L = threading.local()

class RF(io.RawIOBase):
    """Read-only seekable file over HTTP range requests."""
    def __init__(s, u, size): s.u, s.p, s.size = u, 0, size
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.p
    def seek(s, o, w=0): s.p = o if w == 0 else s.p + o if w == 1 else s.size + o; return s.p
    def read(s, n=-1):
        if n is None or n < 0: n = s.size - s.p
        n = min(n, s.size - s.p)
        if n <= 0: return b""
        if not hasattr(L, "s"): L.s = requests.Session()
        for k in range(8):
            try:
                r = L.s.get(s.u, headers={"Range": f"bytes={s.p}-{s.p + n - 1}"}, timeout=120)
                if r.status_code == 206 and len(r.content) == n: s.p += n; return r.content
            except requests.RequestException: pass
            time.sleep(3 * (k + 1))
        raise IOError(s.u)
    def readinto(s, b): d = s.read(len(b)); b[:len(d)] = d; return len(d)

def listing():
    t = requests.get(BASE + "_data_file_sizes.txt", timeout=120).text; out = {}
    for path, size in re.findall(r"\./(\S+\.parquet)\s+(\d+)", t):
        out.setdefault(re.search(r"region=([^/]+)", path).group(1), []).append((path, int(size)))
    return {k: sorted(v) for k, v in out.items()}

def regions(sid, F):
    """Region names are the base tile (0-9, A, B) followed by HEALPix quadrants, at varying depth."""
    h = sid >> 35; quad = "".join(str((h >> (2 * k)) & 3) for k in range(11, -1, -1)); b = h >> 24
    s = [p + quad for p in ("0123456789AB"[b],)]
    return list(dict.fromkeys(x[:n] for x in s for n in range(1, len(x) + 1) if x[:n] in F))

META, LOCK = {}, threading.Lock()
def meta(path, size):
    with LOCK: m = META.get(path)
    if m is None:
        m = pq.ParquetFile(RF(BASE + path, size)).metadata
        with LOCK: META[path] = m
    return m
def bounds(m, g):
    s = m.row_group(g).column(1).statistics; return s.min, s.max     # column 1 is source_id (asserted in find)

def find(sid, F):
    """All (path, size, row group) whose source_id range contains sid."""
    hit = []
    for reg in regions(sid, F):
        for path, size in F[reg]:
            m = meta(path, size); assert m.schema.column(1).name == "source_id"
            hit += [(path, size, g) for g in range(m.num_row_groups) if bounds(m, g)[0] <= sid <= bounds(m, g)[1]]
    return hit

def get(job):
    (path, size, g), sids = job
    f = pq.ParquetFile(RF(BASE + path, size), pre_buffer=False)
    s = f.read_row_group(g, columns=["source_id"]).column(0).to_numpy(); m = np.isin(s, sids)
    if not m.any(): return pd.DataFrame(columns=COLS)
    i = np.flatnonzero(m); t = f.read_row_group(g, columns=COLS).take(i).to_pandas(); return t[COLS]

def fetch(ids, out=None):
    F = listing(); print(sum(map(len, F.values())), "files listed", flush=True)
    with ThreadPoolExecutor(6) as ex: loc = list(ex.map(lambda s: find(s, F), ids))
    jobs, need = {}, {}
    for s, h in zip(ids, loc):
        need[s] = set(h)
        for j in h: jobs.setdefault(j, []).append(s)
    print("sources located", sum(bool(h) for h in loc), "of", len(ids), "| row groups", len(jobs), flush=True)
    got = {s: [] for s in ids}; done = {}
    with ThreadPoolExecutor(4) as ex:
        for k, (job, t) in enumerate(zip(jobs.items(), ex.map(get, jobs.items())), 1):
            for s in job[1]:
                got[s].append(t[t.source_id == s]); need[s].discard(job[0])
                if not need[s]:                                  # every row group that can hold this source is read
                    d = pd.concat(got[s], ignore_index=True).sort_values("transit_id").reset_index(drop=True)
                    done[s] = d
                    if out is not None and len(d): d.to_csv(out / f"{s}.csv", index=False)
            if k % 10 == 0: print(time.strftime("%H:%M"), k, "of", len(jobs), "row groups;", len(done), "sources", flush=True)
    return done

if __name__ == "__main__":
    if sys.argv[1] == "check":
        old = sorted((R / "data/control_phot").glob("*.csv"))[::42][:8]; D = fetch([int(p.stem) for p in old]); ok = 0
        for p in old:
            a = pd.read_csv(p)[COLS].sort_values("transit_id").reset_index(drop=True); b = D.get(int(p.stem), pd.DataFrame(columns=COLS))
            same = len(a) == len(b) and all(np.allclose(a[c].astype(float), b[c].astype(float), rtol=1e-6, equal_nan=True) if c not in ("source_id", "transit_id") else (a[c].values == b[c].values).all() for c in COLS)
            ok += same; print(p.stem, len(a), len(b), "identical" if same else "DIFFERENT", flush=True)
        print(ok, "of", len(old), "identical"); sys.exit(ok != len(old))
    if sys.argv[1] == "census":
        rd = lambda f: pd.read_csv(R / f, dtype={"source_id": "int64"}); s = rd("data/stage1b_sets.csv")
        ids = list(dict.fromkeys(rd("data/census_list.csv").source_id.tolist() + s.source_id[s.set == "Q"].tolist()))
        O = R / "data/stage1b_phot"; O.mkdir(exist_ok=True); ids = [i for i in ids if not (O / f"{i}.csv").exists()]
        D = fetch(ids, O); print("to fetch", len(ids), "written", sum(len(d) > 0 for d in D.values()), "| no rows:", [i for i in ids if not len(D.get(i, []))])
