"""Build docs/data/site.json for the project web page from files in the repo. Rerun after each stage."""
import json, datetime
from pathlib import Path
import pandas as pd
R = Path(__file__).resolve().parent.parent
sens = pd.read_csv(R / "results/sensitivity_prelim.csv", comment="#")
chen = pd.read_csv(R / "data/benchmark/chen2022_hst.csv")
extra = pd.read_csv(R / "data/benchmark/extra_doubles.csv")
lab = {"star_superposition": "Quasar + foreground star", "dual": "Dual quasar", "lensed": "Lensed quasar"}
def classes(s):
    s = s.fillna("unclassified").astype(str).str.replace("_", " ")
    return s.value_counts().rename_axis("label").reset_index(name="n").to_dict("records")
bench = pd.concat([
    pd.DataFrame({"name": chen["short_name"], "set": "Hubble (Chen+2022)", "z": chen["z"], "g": chen["gaia_g_1"],
                  "sep": chen["sep_arcsec"], "outcome": chen["hst_outcome"], "cls": chen["updated_class"]}),
    pd.DataFrame({"name": extra["system"], "set": extra["source_paper"], "z": extra["z"], "g": extra["gaia_g_a"],
                  "sep": extra["sep_arcsec"], "outcome": "multiple", "cls": extra["class_norm"]})])
bench["cls"] = bench["cls"].fillna("unclassified").astype(str).str.replace("_", " ")
site = {
    "updated": datetime.date.today().isoformat(),
    "stages": [
        {"n": 0, "name": "Setup and novelty check", "status": "done", "note": "Partial overlap found: same test used on blazars and nuclear flares, no hidden-pair search found."},
        {"n": 1, "name": "Test on known doubles", "status": "running", "note": "Run on 19 Dec. The 30% gate was not met as written: Gaia already separates almost every known pair, so the test set does not cover truly hidden pairs. Injected signals are recovered. A revised test was suspended before any data were downloaded, because its noisy sample turned out to be galaxies. It was replaced by a census of noisy quasars: 8 sources, one of them later found to be a star. Run on 20 Dec: one flagged, caused by Gaia's scan direction and not by a varying quasar. An image test on 21 Dec showed that source is two points 0.12 arcsec apart: a candidate, nature unknown."},
        {"n": 2, "name": "Lock the rules (pre-registration)", "status": "todo", "note": ""},
        {"n": 3, "name": "Blind search", "status": "todo", "note": ""},
        {"n": 4, "name": "Check candidates against sharper images", "status": "todo", "note": ""},
        {"n": 5, "name": "Publish", "status": "todo", "note": ""}],
    "noise": {"source": "Measured on 3-5 ordinary quasars per bin (notes/dr4_epoch_astrometry_format.md); indicative only",
              "rows": [{"g": 17, "mas": 0.19}, {"g": 18, "mas": 0.35}, {"g": 19, "mas": 0.67}, {"g": 20, "mas": 1.3}]},
    "control_star": {"id": "Gaia DR4 3119477181361693696", "plx_fit": 0.8825, "plx_cat": 0.8832, "plx_cat_err": 0.0073, "p_shift": 0.76},
    "sensitivity": sens[["sep_arcsec", "flux_ratio", "var_rms_mag", "al_noise_mas", "pdet_one_variable", "pdet_both_variable"]].round(3).to_dict("records"),
    "benchmark": {"n_hubble": len(chen), "n_hubble_multiple": int((chen.hst_outcome == "multiple").sum()),
                  "n_extra": len(extra), "n_close": int((bench.sep < 0.4).sum()),
                  "classes_multiples": classes(bench[bench.outcome == "multiple"]["cls"]),
                  "rows": json.loads(bench.round(3).to_json(orient="records"))},
}
# --- Stage 1 outcome (results/stage1, written by scripts/stage1_gate.py and stage1_inject.py) ---
S1 = R / "results/stage1"
if (S1 / "gate_table.csv").exists():
    g = pd.read_csv(S1 / "gate_table.csv"); inj = pd.read_csv(S1 / "injection_real.csv")
    def cell(sample, test):
        r = g[(g["sample"] == sample) & (g["test"] == test)].iloc[0]; return {"k": int(r.flagged), "n": int(r.n)}
    site["stage1"] = {
        "shift_pairs": cell("known pairs, all fitted sources", "f_dchi2"), "shift_controls": cell("controls (ordinary quasars)", "f_dchi2"),
        "peak_pairs": cell("known pairs, all fitted sources", "f_multipeak_frac"), "peak_controls": cell("controls (ordinary quasars)", "f_multipeak_frac"),
        "resolved": cell("known pairs, Gaia sees 2+ sources", "f_dchi2")["n"],
        "injection": [{"lever": int(L), "found": round(float(d.det.mean()), 3), "n": int(len(d))} for L, d in inj.groupby("L")],
        "best_case": {"name": "J0918+3512", "sep": 0.18, "amp": 63, "amp_err": 7, "pa_offset": 2.4}}
(R / "docs/data/site.json").write_text(json.dumps(site, indent=1))
print("wrote docs/data/site.json", len(site["sensitivity"]), "sensitivity rows;", len(bench), "benchmark rows")
print(site["benchmark"]["classes_multiples"])
