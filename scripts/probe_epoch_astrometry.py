"""Stage 0 probe: fetch epoch astrometry + photometry for one source to learn the format."""
import sys, time
from astroquery.gaia import Gaia
sid = int(sys.argv[1]) if len(sys.argv) > 1 else 3119477181361693696  # non-quasar control star
for rt in ("EPOCH_ASTROMETRY", "EPOCH_PHOTOMETRY"):
    for k in range(3):
        try:
            res = Gaia.load_data(ids=[sid], data_release="Gaia DR4", retrieval_type=rt,
                                 format="csv", data_structure="DATAMODEL_STANDARD")
            for key, tabs in res.items():
                for t in tabs:
                    df = t.to_pandas(); print(rt, key, df.shape); print(list(df.columns)); print(df.head(3).T.to_string()[:3000])
                    df.to_csv(f"data/probe_{rt.lower()}_{sid}.csv", index=False)
            if not res: print(rt, "EMPTY result")
            break
        except Exception as e:
            print(rt, "try", k, "ERR", str(e)[:300]); time.sleep(20)
