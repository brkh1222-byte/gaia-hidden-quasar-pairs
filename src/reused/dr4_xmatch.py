"""Resumable Gaia DR4 cross-match (operational replacement for src/gaia_xmatch.py; see
notes/decisions.md, 7 Dec 2026). It scores nothing.

Why: the frozen script writes all candidates in one pass and cannot resume while the archive
is overloaded, and when any row has no source id (query_failed or no_source) pandas stores
the 19-digit dr4_source_id column as float64, which silently rounds the ids. This script sends
the SAME query per candidate (same table, radius, ordering), keeps one JSON per candidate,
and writes the ids as integers.

Writes data/gaia_xmatch_rows/<cand_id>.json   one per answered candidate
       data/gaia_ids_all.csv                   every candidate, ids as integers (nullable)
       data/gaia_ids.csv                       rows with status 'ok' only (input of the frozen
                                               src/gaia_epochs.py, which filters on 'ok' anyway)
Usage: .venv/bin/python scripts/dr4_xmatch.py --i-confirm-prereg-is-public
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import config as C  # noqa: E402
from gaia_xmatch import TAP, prereg_is_committed  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", default="gaiadr4.gaia_source")
    ap.add_argument("--radius", type=float, default=1.0)
    ap.add_argument("--sweeps", type=int, default=300)
    ap.add_argument("--i-confirm-prereg-is-public", action="store_true")
    a = ap.parse_args()
    if not (prereg_is_committed() and a.i_confirm_prereg_is_public):
        sys.exit("Refusing: the pre-registration must be committed and pushed first.")
    import pyvo
    svc = pyvo.dal.TAPService(TAP)
    fp = pd.read_csv(C.RESULTS / "frozen" / "frozen_params.csv")
    cand = pd.read_csv(C.CANDIDATES_CSV).set_index("cand_id")
    rows_dir = C.DATA / "gaia_xmatch_rows"
    rows_dir.mkdir(parents=True, exist_ok=True)
    for sweep in range(a.sweeps):
        todo = [c for c in fp.cand_id if not (rows_dir / f"{c}.json").exists()]
        print(f"sweep {sweep + 1}: {len(todo)} candidates to query", flush=True)
        if not todo:
            break
        for cid in todo:
            r = cand.loc[cid]
            # identical to the query in src/gaia_xmatch.py
            q = (f"SELECT source_id, ra, dec, phot_g_mean_mag, DISTANCE(POINT({r.ra_use:.7f},{r.dec_use:+.7f}),"
                 f" POINT(ra,dec))*3600 AS sep FROM {a.table} WHERE 1=CONTAINS(POINT(ra,dec), "
                 f"CIRCLE({r.ra_use:.7f},{r.dec_use:+.7f},{a.radius/3600:.7f})) ORDER BY sep")
            try:
                t = svc.run_sync(q).to_table()
            except Exception:
                time.sleep(20)
                continue
            if len(t) == 0:
                row = dict(cand_id=cid, status="no_source")
            else:
                row = dict(cand_id=cid, status="ok", dr4_source_id=str(int(t["source_id"][0])),
                           sep_arcsec=float(t["sep"][0]), n_within=len(t),
                           dr4_g_mean=float(t["phot_g_mean_mag"][0]),
                           all_within=[[str(int(s)), float(d)] for s, d in zip(t["source_id"], t["sep"])])
            tmp = rows_dir / f"{cid}.json.tmp"
            tmp.write_text(json.dumps(row))
            tmp.rename(rows_dir / f"{cid}.json")
            time.sleep(0.2)
        if any(not (rows_dir / f"{c}.json").exists() for c in fp.cand_id):
            time.sleep(300)
    rows = []
    for c in fp.cand_id:
        f = rows_dir / f"{c}.json"
        row = json.loads(f.read_text()) if f.exists() else dict(cand_id=c, status="query_failed")
        row.pop("all_within", None)
        rows.append(row)
    cols = ["cand_id", "status", "dr4_source_id", "sep_arcsec", "n_within", "dr4_g_mean"]
    out = pd.DataFrame(rows).reindex(columns=cols)      # dr4_source_id stays a string column
    out["n_within"] = out["n_within"].astype("Int64")
    out.to_csv(C.DATA / "gaia_ids_all.csv", index=False)
    print(out.status.value_counts().to_dict(), flush=True)
    if (out.status == "query_failed").any():
        sys.exit("cross-match NOT complete")
    out[out.status == "ok"].to_csv(C.DATA / "gaia_ids.csv", index=False)
    chk = pd.read_csv(C.DATA / "gaia_ids.csv")
    assert chk.dr4_source_id.dtype.kind == "i", chk.dr4_source_id.dtype
    assert list(chk.dr4_source_id.astype(str)) == list(out[out.status == "ok"].dr4_source_id)
    print("cross-match complete; ids verified as exact integers", flush=True)


if __name__ == "__main__":
    main()
