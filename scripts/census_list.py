"""Final census list: verified sources away from the Magellanic Clouds, with Gaia neighbours within 3 arcsec,
Gaia's own lens-component table and our benchmark of known pairs. Catalogue values only. Writes data/census_list.csv."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
R = Path(__file__).resolve().parent.parent; sys.path.insert(0, str(R / "scripts"))
import bench_fetch as B
a = pd.read_csv(R / "data/census_checked.csv"); c = SkyCoord(a.ra.values * u.deg, a.dec.values * u.deg)
far = (c.separation(SkyCoord(80.9 * u.deg, -69.8 * u.deg)).deg > 12) & (c.separation(SkyCoord(13.2 * u.deg, -72.8 * u.deg)).deg > 6)
v = a[a.verified & far].copy(); rows = []
b = pd.read_csv(R / "data/bench_xmatch.csv").dropna(subset=["source_id"]); bc = SkyCoord(b.ra.values * u.deg, b.dec.values * u.deg)
for _, s in v.iterrows():
    n = B.svc.run_sync(f"SELECT source_id, phot_g_mean_mag AS g, DISTANCE(POINT({s.ra:.8f},{s.dec:+.8f}), POINT(ra,dec))*3600 AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({s.ra:.8f},{s.dec:+.8f},{3/3600:.8f})) ORDER BY sep").to_table().to_pandas()
    l = B.svc.run_sync(f"SELECT component_id, g_mag, matched_distance, n_components, flag, ra, dec FROM gaiadr4.grav_lens_component WHERE source_id={int(s.source_id)} OR lens_source_id={int(s.source_id)}").to_table().to_pandas()
    d = SkyCoord(s.ra * u.deg, s.dec * u.deg).separation(bc).arcsec
    o = n[n.source_id.astype("int64") != int(s.source_id)]
    rows.append(dict(source_id=int(s.source_id), gaia_neighbours_3as=len(o), nearest_as=float(o.sep.min()) if len(o) else np.nan, nearest_g=float(o.g.iloc[0]) if len(o) else np.nan,
                     lens_table_components=len(l), benchmark=b.name.iloc[int(d.argmin())] if d.min() < 3 else ""))
v = v.merge(pd.DataFrame(rows), on="source_id"); v.to_csv(R / "data/census_list.csv", index=False); pd.set_option("display.width", 250)
print(v[["source_id", "ra", "dec", "phot_g_mean_mag", "ruwe", "ipd_frac_multi_peak", "mq_name", "mq_type", "mq_z", "w1w2", "redshift_qsoc", "gaia_neighbours_3as", "nearest_as", "nearest_g", "lens_table_components", "benchmark"]].round(3).to_string())
