"""Download Gaia DR4 epoch images (one CSV per source) into data/epoch_images/. Usage: fetch_images.py id [id ...] or a file of ids."""
import sys, time, requests
from pathlib import Path
R = Path(__file__).resolve().parent.parent / "data/epoch_images"; R.mkdir(parents=True, exist_ok=True)
ids = [i for a in sys.argv[1:] for i in (Path(a).read_text().split() if Path(a).exists() else [a])]
todo = [i for i in ids if not (R / f"{i}.csv").exists()]; bad = []
print(len(ids), "ids,", len(todo), "to fetch", flush=True)
for k in range(0, len(todo), 4):
    b = todo[k:k + 4]
    for n in range(12):
        try:
            r = requests.get("https://gea.esac.esa.int/data-server/data", timeout=600, params=dict(RETRIEVAL_TYPE="EPOCH_IMAGE", ID=",".join(b), RELEASE="Gaia DR4", FORMAT="csv", DATA_STRUCTURE="DATAMODEL_GAIA"))
            if r.ok and r.text.startswith("solution_id"): break
            raise ValueError(r.status_code)
        except Exception as e: print("retry", b[0], str(e)[:80], flush=True); time.sleep(10)
    else: bad += b; continue
    L = r.text.splitlines(keepends=True)
    for i in b:
        rows = [l for l in L[1:] if l.split(",", 2)[1] == i]
        if rows: (R / f"{i}.csv").write_text(L[0] + "".join(rows))
        else: bad.append(i)
    print(k + len(b), "done", flush=True)
print("failed:", bad)
