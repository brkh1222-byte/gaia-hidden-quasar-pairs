"""Download epoch astrometry and photometry for the sampled DR4 VIM solutions (data/vim_controls.csv)."""
import sys, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bench_fetch as B
ids = [int(i) for i in pd.read_csv(B.ROOT / "data/vim_controls.csv", dtype={"source_id": "Int64"}).source_id]
rt = sys.argv[1]
B.epochs(rt=rt, OUT=B.ROOT / "data" / ("vim_epochs" if rt == "EPOCH_ASTROMETRY" else "vim_phot"), ids=ids)
