"""Amendment 1 (preregistration/amendment_2026-12-07.md): map Gaia DR4 epoch-photometry
columns to the names the frozen code expects. It scores nothing.

Reads  data/gaia_epochs_dr4raw/<cand_id>.csv   (files exactly as downloaded)
Writes data/gaia_epochs/<cand_id>.csv          (primary: renormalised G flux errors)
       data/gaia_epochs_rawerr/<cand_id>.csv   (sensitivity 'rawerr': errors as published)

Rules (amendment sections C, D, E):
  g_obs_time -> g_transit_time, g_flux -> g_transit_flux, g_flux_error -> g_transit_flux_error;
  drop transits with g_n_obs = 0 or missing / non-finite / non-positive flux or flux error;
  primary error: sqrt(g_flux_error^2 + A(g_mag)^2), A from DPAC's AdditionalErrorsGfov.csv,
  linear interpolation between bin centres, constant beyond the first and last bin.

Usage: .venv/bin/python scripts/dr4_adapt.py [--src DIR --out DIR --out-raw DIR]
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
COEF = ROOT / "preregistration" / "dr4_AdditionalErrorsGfov.csv"
NEED = ["source_id", "transit_id", "g_n_obs", "g_obs_time", "g_flux", "g_flux_error", "g_mag"]


def additional_error(g_mag: np.ndarray) -> np.ndarray:
    c = pd.read_csv(COEF).sort_values("gfov_mag")
    return np.interp(g_mag, c["gfov_mag"].to_numpy(), c["AdditionalFluxError"].to_numpy())


def adapt(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    missing = [c for c in NEED if c not in df.columns]
    if missing:
        raise ValueError(f"unexpected DR4 format, missing columns {missing}")
    d = df[NEED].copy()
    n0 = len(d)
    f, fe = d["g_flux"].to_numpy(float), d["g_flux_error"].to_numpy(float)
    ok = (d["g_n_obs"].to_numpy() > 0) & np.isfinite(f) & np.isfinite(fe) & (f > 0) & (fe > 0)
    d = d[ok]
    mag = d["g_mag"].to_numpy(float)
    if not np.isfinite(mag).all():
        raise ValueError("g_mag missing for a transit with valid flux")
    raw = pd.DataFrame({"source_id": d["source_id"], "transit_id": d["transit_id"],
                        "g_n_obs": d["g_n_obs"], "g_mag": mag,
                        "g_transit_time": d["g_obs_time"], "g_transit_flux": d["g_flux"],
                        "g_transit_flux_error": d["g_flux_error"]})
    prim = raw.copy()
    add = additional_error(mag)
    prim["g_transit_flux_error"] = np.sqrt(raw["g_transit_flux_error"].to_numpy(float) ** 2 + add ** 2)
    info = dict(n_rows=n0, n_kept=int(ok.sum()), n_sources=int(df["source_id"].nunique()),
                median_error_ratio=float(np.median(prim["g_transit_flux_error"] /
                                                   raw["g_transit_flux_error"])) if ok.any() else np.nan)
    return prim, raw, info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default=str(ROOT / "data" / "gaia_epochs_dr4raw"))
    ap.add_argument("--out", default=str(ROOT / "data" / "gaia_epochs"))
    ap.add_argument("--out-raw", default=str(ROOT / "data" / "gaia_epochs_rawerr"))
    a = ap.parse_args()
    src, out, outr = Path(a.src), Path(a.out), Path(a.out_raw)
    assert src.resolve() != out.resolve()
    out.mkdir(parents=True, exist_ok=True); outr.mkdir(parents=True, exist_ok=True)
    rows = []
    for f in sorted(src.glob("*.csv")):
        prim, raw, info = adapt(pd.read_csv(f))
        if info["n_sources"] != 1:
            raise ValueError(f"{f.name}: {info['n_sources']} source ids in one file")
        prim.to_csv(out / f.name, index=False); raw.to_csv(outr / f.name, index=False)
        rows.append(dict(file=f.name, **info))
    log = pd.DataFrame(rows)
    log.to_csv(ROOT / "results" / "logs" / "dr4_adapt_log.csv", index=False)
    print(f"{len(log)} files; transits kept {log.n_kept.sum()} of {log.n_rows.sum()}; "
          f"median error ratio (primary/raw) {log.median_error_ratio.median():.3f}")


if __name__ == "__main__":
    main()
