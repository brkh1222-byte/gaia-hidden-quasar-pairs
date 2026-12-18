"""Read Gaia DR4 epoch astrometry (DataLink CSV or bulk parquet rows) into per-transit arrays.

One input row = one field-of-view transit with per-CCD lists. Per transit we take the
inverse-variance weighted mean of the CCD along-scan centroids flagged used_by_agis_al.
Time: obs_time_tcb is ns since 2010.0 (TCB); t is returned in Julian years from REF_EPOCH.
Model and conventions: notes/dr4_epoch_astrometry_format.md (arXiv:2612.03167 Eq. 75).
Not yet applied: the chromatic term -colour_factor_al * dnu (column colour_factor kept for it).
Note: g_mag here is constant per source; per-transit flux comes from EPOCH_PHOTOMETRY (transit_id).
"""
from __future__ import annotations
import numpy as np, pandas as pd

REF_EPOCH = 2017.5          # gaia_source.ref_epoch in DR4 (checked 18 Dec 2026)
NS_PER_YR = 365.25 * 86400e9

def _lst(v, dtype=float):
    if isinstance(v, str):
        s = v.strip().strip("()[]")
        if dtype is bool:
            return np.array([x.strip().lower() == "true" for x in s.split(",") if x.strip()], bool)
        return np.array([float(x) if x.strip().lower() not in ("", "nan", "null", "--") else np.nan
                         for x in s.split(",")], float)
    return np.asarray(v, dtype)

def load_transits(df: pd.DataFrame, use_all_ccd=False) -> pd.DataFrame:
    """Return one row per transit: t [yr], psi [rad], pf, w [mas], sig [mas], g_mag, flux, flags."""
    out = []
    for r in df.itertuples(index=False):
        w, e = _lst(r.centroid_pos_al), _lst(r.centroid_pos_error_al)
        psi, tt = _lst(r.scan_pos_angle), _lst(r.obs_time_tcb)
        used = _lst(r.used_by_agis_al, bool) if not use_all_ccd else np.ones(len(w), bool)
        n = min(len(w), len(e), len(psi), len(tt), len(used))
        used = used.copy(); used[0] = False   # index 0 is the sky mapper (errors underestimated); AF1-9 only
        ok = used[:n] & np.isfinite(w[:n]) & np.isfinite(e[:n]) & (e[:n] > 0)
        if ok.sum() == 0:
            continue
        wt = 1 / e[:n][ok] ** 2
        wm = np.sum(wt * w[:n][ok]) / wt.sum()
        scat = np.sqrt(np.sum(wt * (w[:n][ok] - wm) ** 2) / wt.sum()) if ok.sum() > 2 else np.nan
        out.append(dict(transit_id=r.transit_id, t=(np.mean(tt[:n][ok]) + (r.obs_time_bary_corr if np.isfinite(r.obs_time_bary_corr) else 0.0)) / NS_PER_YR + 2010.0 - REF_EPOCH,
                        psi=np.deg2rad(np.mean(psi[:n][ok])), pf=r.parallax_factor_al, w=wm,
                        sig=wt.sum() ** -0.5, n_ccd=int(ok.sum()), ccd_scatter=scat, g_mag=r.g_mag, colour_factor=float(np.nanmean(_lst(r.colour_factor_al)[:n][ok])), excess_noise=r.agis_source_excess_noise,
                        flux=10 ** (-0.4 * (r.g_mag - 25.0)) if np.isfinite(r.g_mag) else np.nan,
                        multipeak=bool(r.multipeak), blended=bool(r.blended)))
    return pd.DataFrame(out)
