"""Build the benchmark CSVs from the raw downloads in ./raw (read-only, untrusted).

Run with:  python -I build_benchmark.py
Only the standard library is used.  Nothing under raw/ is imported or executed.
Every value is copied from a published table; derived values live in columns
whose name contains "derived" (or, for RA/Dec, are labelled by coord_source).
"""
import csv
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "raw")


def read(path):
    with open(os.path.join(RAW, path), encoding="utf-8", errors="replace") as fh:
        return fh.read()


def clean(s):
    """Strip LaTeX decoration from a table cell."""
    s = re.sub(r"\\tablenotemark\{[^}]*\}", "", s)
    s = re.sub(r"\\textbf\{([^}]*)\}", r"\1", s)
    s = re.sub(r"\\object\{([^}]*)\}", r"\1", s)
    s = s.replace("$-$", "-").replace("--", "-").replace("$+$", "+")
    s = s.replace("$^{\\dagger}$", "").replace("$^{\\star}$", "")
    s = s.replace("\\nodata", "").replace("\\nod", "")
    s = s.replace("$", "").replace("\\_", "_")
    return s.strip()


def sex2deg(ra, dec):
    h, m, s = [float(x) for x in ra.split(":")]
    sign = -1.0 if dec.strip().startswith("-") else 1.0
    d, dm, ds = [float(x) for x in dec.strip().lstrip("+-").split(":")]
    return round(15 * (h + m / 60 + s / 3600), 6), round(sign * (d + dm / 60 + ds / 3600), 6)


def name2deg(name):
    m = re.match(r"J(\d\d)(\d\d)(\d\d\.\d+)([+-])(\d\d)(\d\d)(\d\d\.\d+)$", name)
    ra = 15 * (int(m.group(1)) + int(m.group(2)) / 60 + float(m.group(3)) / 3600)
    dec = int(m.group(5)) + int(m.group(6)) / 60 + float(m.group(7)) / 3600
    return round(ra, 5), round(-dec if m.group(4) == "-" else dec, 5)


def short(name):
    m = re.match(r"J(\d{4})\d\d\.?\d*([+-]\d{4})", name)
    return "J" + m.group(1) + m.group(2)


def fr(m1, m2):
    """flux2/flux1 from magnitudes (derived)."""
    if m1 == "" or m2 == "":
        return ""
    return "%.3f" % (10 ** (-0.4 * (float(m2) - float(m1))))


def table_rows(tex, start_pat, end_pat):
    i = tex.index(start_pat)
    j = tex.index(end_pat, i)
    body = tex[i:j]
    if "\\startdata" in body:
        body = body.split("\\startdata", 1)[1]
    body = "\n".join(l for l in body.split("\n") if not l.lstrip().startswith("%"))
    return [r for r in re.split(r"\\\\", body)]


# ---------------------------------------------------------------- Chen+2022
def vizier_tables():
    txt = read("vizier/chen2022_vizier_cfa.tsv")
    tabs = {}
    cur = None
    hdr = None
    for line in txt.split("\n"):
        if line.startswith("#Name: J/ApJ/925/162/"):
            cur = line.split("/")[-1].strip()
            tabs[cur] = []
            hdr = None
            continue
        if cur is None or line.startswith("#") or not line.strip():
            continue
        cells = [c.strip() for c in line.split("\t")]
        if hdr is None:
            hdr = cells
            continue
        if not re.match(r"\d+$", cells[0]):
            continue
        tabs[cur].append(dict(zip(hdr, cells)))
    return tabs


def chen22_latex():
    """Independent parse of the arXiv LaTeX, used only as a cross-check."""
    tex = read("src_2108.01672/gaia_hst_double.tex")
    obs, dbl = {}, {}
    for r in table_rows(tex, "\\label{tab:HST_obs_info}", "\\enddata"):
        c = [x for x in r.split("&")]
        if len(c) == 9 and "J" in c[0]:
            nm = re.search(r"J\d{6}\.\d\d[+-]\d{6}\.\d", clean(c[0]).replace(" ", "")).group(0)
            obs[nm] = dict(star="\\star" in c[0], z=clean(c[1]), phot="dagger" in c[1],
                           G=clean(c[3]), aen=clean(c[4]), cat=clean(c[8]))
    for r in table_rows(tex, "\\label{tab:double_info}", "\\enddata"):
        c = r.split("&")
        if len(c) == 9 and "J" in c[0]:
            nm = re.search(r"J\d{6}\.\d\d[+-]\d{6}\.\d", clean(c[0]).replace(" ", "")).group(0)
            dbl[nm] = dict(sep=clean(c[2]), pa=clean(c[4]), cls=clean(c[8]),
                           bold="textbf" in c[8])
    return obs, dbl


def chen24_table():
    tex = read("src_2409.16351/main_arxiv_final.tex")
    out = {}
    for r in table_rows(tex, "\\label{tab:target}", "\\enddata"):
        c = [x.strip() for x in r.replace("\n", " ").split("&")]
        if len(c) != 7:
            continue
        mm = re.search(r"J\d{4}[+-]\d{4}", clean(c[0]))
        if not mm:
            continue
        nm = mm.group(0)
        out[nm] = dict(ra=clean(c[1]), dec=clean(c[2]), sep=clean(c[3]), cat=clean(c[4]),
                       color=clean(c[5]), cls=re.sub(r"\s+", " ", clean(c[6])),
                       confirmed="textbf" in c[6])
    return out


GROSS_CODE = {"D": "dual quasar", "S": "single (>=1) quasar", "L": "lensed quasar",
              "\\star": "quasar + star pair", "X": "inconclusive/not active"}


def gross_tables():
    tex = read("src_2409.16363/main.tex")
    t1, gf = {}, {}
    for r in table_rows(tex, "\\label{tab:other}", "\\enddata"):
        c = [x.strip() for x in r.replace("\n", " ").split("&")]
        if len(c) != 11:
            continue
        mm = re.search(r"J\d{4}\$?[+-]\$?\d{4}", c[0])
        if not mm:
            continue
        c[0] = mm.group(0)
        code = c[10].replace("$", "").strip()
        t1[clean(c[0])] = dict(ra=clean(c[1]), dec=clean(c[2]), z=clean(c[3]),
                               zphot="dagger" in c[3], sep=clean(c[4]), pa=clean(c[6]),
                               G=clean(c[7]), code=code.replace("\\star", "star"),
                               cls=GROSS_CODE[code])
    for r in table_rows(tex, "\\label{tab:galfit_short}", "\\enddata"):
        c = [x.strip() for x in r.replace("\n", " ").split("&")]
        if len(c) == 6 and re.search(r"J\d{4}", c[0]):
            c[0] = re.search(r"J\d{4}\$?[+-]\$?\d{4}", c[0]).group(0)
            gf[clean(c[0])] = clean(c[4]).replace("\\pm", "+/-")
    return t1, gf


def best_class(c22, c22_spec, c24, g):
    """Normalised label.  Rule: Chen+2024 confirmed (bold) spectroscopic class,
    refined by Gross+2024 where that is more specific (D or L); else Gross+2024;
    else unconfirmed Chen+2024; else Chen+2022."""
    def norm24(s):
        s = re.sub(r"\(z=[\d.]+\)", "", s).replace(" ", "")
        return {"binarystar": "star_star", "dual/lensedquasar": "dual_or_lensed",
                "dualquasar": "dual", "lensedquasar": "lensed", "quadlens": "lensed",
                "quasar+star": "star_superposition"}.get(s)
    gmap = {"D": "dual", "L": "lensed", "star": "star_superposition",
            "S": "single_quasar_in_pair", "X": "inconclusive"}
    conflict = ""
    if c24 and c24["confirmed"]:
        b = norm24(c24["cls"])
        src = "Chen+2024 Table 2 (confirmed)"
        if g:
            gb = gmap[g["code"]]
            if b == "dual_or_lensed" and gb in ("dual", "lensed"):
                b, src = gb, "Chen+2024 Table 2 (confirmed dual/lensed) + Gross+2024 Table 1"
            elif gb != b:
                conflict = "Chen+2024=%s vs Gross+2024=%s" % (c24["cls"], g["cls"])
        return b, src, conflict
    if g:
        b = gmap[g["code"]]
        if c24 and "likely quasar+quasar" in c24["cls"]:
            conflict = "Chen+2024=%s (unconfirmed) vs Gross+2024=%s" % (c24["cls"], g["cls"])
        return b, "Gross+2024 Table 1", conflict
    if c24:
        s = re.sub(r"\(z=[\d.]+\)", "", c24["cls"]).replace(" ", "")
        b = {"quasar+unknown": "quasar_plus_unknown", "unknown": "inconclusive",
             "likelyquasar+quasar": "candidate_dual_or_lensed"}[s]
        return b, "Chen+2024 Table 2 (unconfirmed)", conflict
    if c22 == "":
        return "single", "Chen+2022 Table 2 (no star flag)", ""
    m = {"dual/lensed quasar": "candidate_dual_or_lensed",
         "dual quasar": "candidate_dual_or_lensed",
         "triple quasar": "candidate_dual_or_lensed",
         "quad lens": "lensed",
         "dual/lensed quasar+star": "candidate_dual_or_lensed",
         "quasar+star": "candidate_star_superposition",
         "quasar+stars": "candidate_star_superposition"}[c22]
    if c22_spec and m == "candidate_star_superposition":
        m = "star_superposition"
    if c22_spec and c22 == "dual quasar":
        m = "dual"
    return m, "Chen+2022 Table 3" + (" (spectroscopic)" if c22_spec else " (HST colours only)"), ""


def build_chen():
    viz = vizier_tables()
    t2, t3 = viz["table2"], {r["Name"]: r for r in viz["table3"]}
    lobs, ldbl = chen22_latex()
    c24, (g1, gf) = chen24_table(), gross_tables()
    problems = []
    if set(lobs) != {r["Name"] for r in t2}:
        problems.append("LaTeX/VizieR name sets differ (Table 2)")
    if set(ldbl) != set(t3):
        problems.append("LaTeX/VizieR name sets differ (Table 3)")
    rows = []
    for r in t2:
        nm = r["Name"]
        ra, dec = name2deg(nm)
        if abs(ra - float(r["_RA"])) > 2e-5 or abs(dec - float(r["_DE"])) > 2e-5:
            problems.append("coordinate mismatch " + nm)
        multi = r["f_Name"] == "m"
        if multi != lobs[nm]["star"] or multi != (nm in t3):
            problems.append("multiple flag mismatch " + nm)
        lo = lobs[nm]
        lg = lo["G"].split("/")
        if abs(float(lg[0]) - float(r["Gmag1"])) > 1e-6 or abs(float(lo["aen"].split("/")[0]) - float(r["epsi1"])) > 1e-6:
            problems.append("G/AEN LaTeX-VizieR mismatch " + nm)
        d = t3.get(nm, {})
        if d:
            ld = ldbl[nm]
            if (d["Sep"] or "") != ld["sep"] and not (d["Sep"] and ld["sep"] and float(d["Sep"]) == float(ld["sep"])):
                problems.append("sep mismatch " + nm)
            if d["PA"] and float(d["PA"]) != float(ld["pa"]):
                problems.append("PA mismatch " + nm)
            if d["Class"] != ld["cls"]:
                problems.append("class mismatch %s: %r vs %r" % (nm, d["Class"], ld["cls"]))
        sh = short(nm)
        a, g = c24.get(sh), g1.get(sh)
        ncomp = ""
        if d:
            ncomp = str(sum(1 for k in ("F475W1", "F475W2", "F475W3", "F475W4") if d[k]))
        spec22 = bool(d) and "s" in d.get("f_Class", "").split(",")
        if d and "c" in d.get("f_Class", "").split(","):
            spec22 = True
        b, bsrc, conflict = best_class(d.get("Class", ""), spec22, a, g)
        notes = []
        if r["f_Gmag"]:
            notes.append("Gaia DR2 lists 2 sources but HST shows one; second DR2 source absent in EDR3 (Chen+2022 Table 2 note a)")
        if d and d["z"] and abs(float(d["z"]) - float(r["z"])) > 1e-6:
            notes.append("Chen+2022 Table 3 gives z=%s (fiducial) vs Table 2 z=%s" % (d["z"].strip(), r["z"].strip()))
        if d and "d" in d["f_Class"].split(","):
            notes.append("irregular merger features (Chen+2022 Table 3 note d)")
        if d and not d["Sep"]:
            notes.append("no separation/PA in Chen+2022 Table 3 (quad)")
        if a and a["cat"] != r["Cat"]:
            notes.append("Chen+2024 Table 2 lists target category %s, Chen+2022 lists %s" % (a["cat"], r["Cat"]))
        if a and d and a["color"] != d["Class"] and a["color"]:
            notes.append("Chen+2024 quotes Chen+2022 colour class as '%s'" % a["color"])
        if a and d and d["Sep"] and float(a["sep"]) != float(d["Sep"]):
            notes.append("Chen+2024 sep %s differs" % a["sep"])
        if g and d and d["Sep"] and (float(g["sep"]) != float(d["Sep"]) or float(g["pa"]) != float(d["PA"])):
            notes.append("Gross+2024 sep/PA %s/%s differ" % (g["sep"], g["pa"]))
        if conflict:
            notes.append("CLASS CONFLICT: " + conflict)
        rows.append({
            "name": nm, "short_name": sh,
            "ra_deg": "%.5f" % ra, "dec_deg": "%.5f" % dec,
            "coord_source": "derived from Gaia DR2-based name (Chen+2022 Table 2); identical to VizieR _RA/_DE",
            "ra_deg_chen2024": a["ra"] if a else "", "dec_deg_chen2024": a["dec"] if a else "",
            "z": r["z"], "z_is_photometric": "1" if r["f_z"] == "d" else "0",
            "gaia_g_1": r["Gmag1"], "gaia_g_2": r["Gmag2"],
            "dr2_astrometric_excess_noise_mas_1": r["epsi1"],
            "dr2_astrometric_excess_noise_mas_2": r["epsi2"],
            "n_gaia_dr2_sources": "2" if r["Gmag2"] else "1",
            "target_category": r["Cat"],
            "hst_outcome": "multiple" if multi else "single",
            "n_hst_components": ncomp,
            "sep_arcsec": d.get("Sep", ""), "pa_deg_east_of_north": d.get("PA", ""),
            "f475w_mag_1": d.get("F475W1", ""), "f475w_mag_2": d.get("F475W2", ""),
            "f475w_mag_3": d.get("F475W3", ""), "f475w_mag_4": d.get("F475W4", ""),
            "f814w_mag_1": d.get("F814W1", ""), "f814w_mag_2": d.get("F814W2", ""),
            "f814w_mag_3": d.get("F814W3", ""), "f814w_mag_4": d.get("F814W4", ""),
            "flux_ratio_f475w_2over1_derived": fr(d.get("F475W1", ""), d.get("F475W2", "")),
            "flux_ratio_f814w_2over1_derived": fr(d.get("F814W1", ""), d.get("F814W2", "")),
            "chen2022_class": d.get("Class", ""),
            "chen2022_class_spectroscopic": ("1" if spec22 else "0") if d else "",
            "chen2024_spec_class": a["cls"] if a else "",
            "chen2024_confirmed": ("1" if a["confirmed"] else "0") if a else "",
            "chen2024_sep_arcsec": a["sep"] if a else "",
            "gross2024_class": g["cls"] if g else "",
            "gross2024_z": g["z"] if g else "",
            "gross2024_f160w_psf_flux_ratio_1over2": gf.get(sh, ""),
            "updated_class": b, "updated_class_source": bsrc,
            "source": "Chen+2022 ApJ 925 162: Table 2 (all 84)" + ("; Table 3 (multiples)" if d else "")
                      + "; via VizieR J/ApJ/925/162 table2" + ("/table3" if d else "")
                      + ("; Chen+2024 arXiv:2409.16351 Table 2" if a else "")
                      + ("; Gross+2024 arXiv:2409.16363 Table 1" + (" and GALFIT Summary table" if sh in gf else "") if g else ""),
            "notes": "; ".join(notes),
        })
    return rows, problems, c24, g1, gf


# ------------------------------------------------------------------- extras
XCOLS = ["system", "ra_deg", "dec_deg", "coord_note", "z", "gaia_g_a", "gaia_g_b",
         "gaia_ipd_frac_multi_peak", "sep_arcsec", "pa_deg_published", "pa_convention",
         "pa_deg_east_of_north_0_360_derived", "flux_ratio_b_over_a", "flux_ratio_note",
         "class_published", "class_norm", "sub_arcsec", "instrument",
         "source_paper", "source_table", "notes"]


def xrow(**kw):
    r = {k: "" for k in XCOLS}
    r.update(kw)
    if r["sep_arcsec"] != "":
        r["sub_arcsec"] = "1" if float(r["sep_arcsec"]) < 1.0 else "0"
    return r


def pa360(p):
    return ("%g" % (float(p) % 360.0)) if p != "" else ""


def build_extra(c24, g1, gf):
    rows = []
    # ---- ERIS, arXiv:2610.27086
    tex = read("src_2610.27086/aa62412-26.tex")
    sample = {}
    for r in table_rows(tex, "\\label{tab:sample}", "\\tablefoot"):
        r = re.sub(r"\\multirow\{2\}\{\*\}\{([^}]*)\}", r"\1", r.replace("\n", " "))
        c = [x.strip() for x in r.split("&")]
        if len(c) != 10:
            continue
        c[0] = re.sub(r".*\\hline", "", c[0]).strip()
        if not c[0].startswith("J"):
            continue
        nm = re.sub(r"\^\{\*+\}", "", clean(c[0])).strip()
        ra, dec = clean(c[1]).split()
        sample[nm] = dict(ra=ra, dec=dec, z=clean(c[2]), fmp=clean(c[3]), ga=clean(c[4]),
                          gb=clean(c[5]).replace("-", ""), cls=clean(c[9]))
    res = {}
    for r in table_rows(tex, "\\label{tab:classified}", "\\tablefoot"):
        c = [x.strip() for x in r.replace("\n", " ").split("&")]
        c[0] = re.sub(r".*\\hline", "", c[0]).strip()
        if len(c) == 10 and c[0].startswith("J"):
            res[clean(c[0])] = dict(pa=clean(c[2]), sep=clean(c[3]), za=clean(c[5]), cls=clean(c[8]),
                                    tab="Table 2 (tab:classified)")
    for r in table_rows(tex, "\\label{tab:classified_app}", "\\tablefoot"):
        c = [x.strip() for x in r.replace("\n", " ").split("&")]
        c[0] = re.sub(r".*\\hline", "", c[0]).strip()
        if len(c) == 4 and c[0].startswith("J"):
            res[clean(c[0])] = dict(pa=clean(c[2]), sep=clean(c[3]), za="", cls="AGN+star",
                                    tab="Appendix table (tab:classified_app)")
    eris_norm = {"Dual AGN": "dual", "Dual AGN cand.": "candidate_dual", "Lensed AGN": "lensed",
                 "Quadruply lensed": "lensed", "AGN+star": "star_superposition",
                 "AGN+Unclass.": "inconclusive", "AGN": "single"}
    eris_special = {
        "J0459-0413": "quad: sep is the radius of the circle enclosing the four images, not a pair separation",
        "J0602-3852": "quad: sep is the radius of the circle enclosing the four images, not a pair separation; K-low result",
        "J1453+0529": "quad: sep is the Einstein-ring radius (table footnote, which misprints the name as J1463+0529)",
        "J1335+0527": "classified double lens using VLT/MUSE NFM",
        "J0300-0532": "first classified with HST/STIS (Tozzi et al. in prep., per table footnote)",
        "J1318-0136": "also in Mannucci+2023 (AGN+star, sep 0.27 there vs 0.30 here)",
        "J1518+0605": "no multiple point-like components seen by ERIS: single AGN (useful negative)",
        "J0150+0809": "secondary is a blueshifted emission-line clump of uncertain nature; no sep/PA tabulated",
        "J2301-1906": "sample table class is 'AGN+Unclass.'; results table lists 'Dual AGN cand.'",
    }
    for nm, s in sample.items():
        rr = res.get(nm, {})
        ra, dec = sex2deg(s["ra"], s["dec"])
        cls = rr.get("cls", s["cls"])
        rows.append(xrow(
            system=nm, ra_deg=ra, dec_deg=dec, coord_note="converted from sexagesimal in Table 1",
            z=s["z"], gaia_g_a=s["ga"], gaia_g_b=s["gb"], gaia_ipd_frac_multi_peak=s["fmp"],
            sep_arcsec=rr.get("sep", ""), pa_deg_published=rr.get("pa", ""),
            pa_convention="from primary A to secondary B, North toward East, range -180..180 (see README)" if rr else "",
            pa_deg_east_of_north_0_360_derived=pa360(rr.get("pa", "")),
            class_published=cls, class_norm=eris_norm[cls], instrument="VLT/ERIS-SPIFFIER",
            source_paper="arXiv:2610.27086 (ERIS GMP)",
            source_table="Table 1 (tab:sample)" + ("; " + rr["tab"] if rr else ""),
            notes=eris_special.get(nm, "")))
    missing = set(res) - set(sample)
    if missing:
        raise SystemExit("ERIS results without sample row: %s" % missing)

    # ---- Scialpi+2024, arXiv:2305.11850 (MUSE).  Hand-transcribed from Tables 1, 2, 4.
    sc_t1 = {  # name: (ra, dec, z, fmp, G1, G2)
        "J0007+0053": ("00:07:10.02", "+00:53:29.0", "0.318", "12", "17.68", "19.34"),
        "J0015-2526": ("00:15:43.93", "-25:26:17.7", "0.969", "62", "16.27", ""),
        "J0052-3045": ("00:52:37.98", "-30:45:52.2", "1.462", "44", "19.78", ""),
        "J0128-0444": ("01:28:37.44", "-04:44:01.5", "1.631", "15", "20.42", ""),
        "J0402-3237": ("04:02:15.06", "-32:37:33.4", "1.280", "16", "19.47", "20.63"),
        "J0525-4153": ("05:25:35.88", "-41:53:46.1", "2.155", "26", "18.17", ""),
        "J0545-2236": ("05:45:09.38", "-22:36:33.5", "2.488", "21", "19.51", "20.11"),
        "J0840-0529": ("08:40:04.14", "-05:29:11.1", "1.393", "55", "18.34", ""),
        "J1059+0622": ("10:59:26.44", "+06:22:27.1", "2.199", "27", "17.47", "17.95"),
        "J2139-4331": ("21:39:57.14", "-43:31:01.7", "0.485", "10", "18.57", "18.68"),
        "J2211-0009": ("22:11:11.00", "-00:09:53.4", "0.667", "24", "19.26", ""),
        "J2228-3047": ("22:28:49.43", "-30:47:34.5", "1.948", "28", "18.19", ""),
    }
    sc_agn = {  # name: (F2600_A, F2600_B, sep, class)
        "J0015-2526": ("315.0", "193.6", "0.370", "Lensed AGN"),
        "J0052-3045": ("17.6", "13.2", "0.440", "Dual AGN"),
        "J0402-3237": ("20.3", "2.1", "0.666", "Dual AGN"),
        "J0525-4153": ("44.7", "9.4", "0.300", "Lensed AGN"),
        "J0840-0529": ("52.3", "14.4", "0.385", "Dual AGN"),
        "J1059+0622": ("118.1", "61.3", "0.579", "Lensed AGN"),
        "J2228-3047": ("13.3", "3.1", "0.377", "Dual AGN"),
    }
    sc_star = {"J0007+0053": ("0.78", "K7"), "J0128-0444": ("0.86", "M7"), "J0545-2236": ("0.52", "M6"),
               "J2139-4331": ("0.82", "K5"), "J2211-0009": ("0.56", "M0")}
    for nm, (ra, dec, z, fmp, g1_, g2_) in sc_t1.items():
        rd = sex2deg(ra, dec)
        if nm in sc_agn:
            fa, fb, sep, cls = sc_agn[nm]
            rows.append(xrow(system=nm, ra_deg=rd[0], dec_deg=rd[1], coord_note="converted from sexagesimal in Table 1",
                             z=z, gaia_g_a=g1_, gaia_g_b=g2_, gaia_ipd_frac_multi_peak=fmp, sep_arcsec=sep,
                             flux_ratio_b_over_a="%.3f" % (float(fb) / float(fa)),
                             flux_ratio_note="derived: ratio of published 2600A continuum fluxes B/A (%s/%s)" % (fb, fa),
                             class_published=cls, class_norm="lensed" if "Lensed" in cls else "dual",
                             instrument="VLT/MUSE NFM", source_paper="Scialpi+2024 arXiv:2305.11850",
                             source_table="Table 1 (targets); Table 2 (tab:muse)", notes="no PA published"))
        else:
            sep, st = sc_star[nm]
            note = "no PA published; star type %s" % st
            if nm == "J0007+0053":
                note += "; also Gross+2024 Table 1 (class S, sep 0.79, PA 301.2 E of N primary->secondary, z 0.316)"
            rows.append(xrow(system=nm, ra_deg=rd[0], dec_deg=rd[1], coord_note="converted from sexagesimal in Table 1",
                             z=z, gaia_g_a=g1_, gaia_g_b=g2_, gaia_ipd_frac_multi_peak=fmp, sep_arcsec=sep,
                             class_published="AGN+star", class_norm="star_superposition",
                             instrument="VLT/MUSE NFM", source_paper="Scialpi+2024 arXiv:2305.11850",
                             source_table="Table 1 (targets); Table 4 (tab:starclassification)", notes=note))

    # ---- Mannucci+2023, arXiv:2305.07396.  Hand-transcribed from tab:summary, tab:LBTlist, tab:results, tab:comparison.
    m23 = [  # name, ra, dec, z, fmp, G, sep, Hprim, Hsec, class_published, norm, tables, note
        ("J0732+3533", "07:32:51.57", "+35:33:15.3", "3.065", "10", "20.31", "0.52", "18.02", "18.63",
         "integrated spectrum: AGN; colours: Unclass.", "inconclusive", "tab:summary; tab:LBTlist; tab:comparison", ""),
        ("J0812-0040", "08:12:19.34", "-00:40:47.9", "1.912", "20", "20.36", "0.66", "19.58", "20.32",
         "AGN+star (integrated spectrum and colours)", "candidate_star_superposition", "tab:summary; tab:LBTlist; tab:comparison", "no resolved spectrum"),
        ("J0812+2007", "08:12:46.41", "+20:07:30.1", "1.48", "23", "20.16/20.44", "0.61", "19.57", "19.63",
         "AGN+star (resolved spectrum)", "star_superposition", "tab:summary; tab:LBTlist; tab:results; tab:comparison",
         "sep 0.61 from Keck/OSIRIS results table; LBT table gives 0.54"),
        ("J0927+3512", "09:27:48.42", "+35:12:41.3", "1.149", "49", "15.86", "0.33", "14.40", "15.38",
         "integrated spectrum: Unclass.; colours: Stars?", "inconclusive", "tab:summary; tab:LBTlist; tab:comparison", ""),
        ("J0950+4329", "09:50:31.63", "+43:29:08.6", "1.770", "78", "17.90", "0.37", "14.98", "15.47",
         "Lensed AGN (resolved spectrum)", "lensed", "tab:summary; tab:LBTlist; tab:results; tab:comparison", ""),
        ("J1048+4541", "10:48:20.91", "+45:41:41.3", "1.441", "13", "20.02", "0.30", "", "",
         "Dual AGN (resolved spectrum)", "dual", "tab:summary; tab:results; tab:comparison", ""),
        ("J1103+2348", "11:03:08.10", "+23:48:05.8", "1.441", "17", "20.16", "0.52", "", "",
         "Dual AGN (resolved spectrum)", "dual", "tab:summary; tab:results; tab:comparison", ""),
        ("J1318-0136", "13:18:58.73", "-01:36:42.5", "1.486", "17", "20.03", "0.27", "18.83", "18.94",
         "AGN+star (resolved spectrum)", "star_superposition", "tab:summary; tab:LBTlist; tab:results; tab:comparison",
         "duplicate of the ERIS-paper row (sep 0.30, PA -82 there)"),
        ("J1510+5959", "15:10:45.51", "+59:59:19.0", "2.004", "34", "20.34", "0.28", "19.57", "20.20",
         "AGN+star (integrated spectrum and colours)", "candidate_star_superposition", "tab:summary; tab:LBTlist; tab:comparison", "no resolved spectrum"),
    ]
    for nm, ra, dec, z, fmp, G, sep, hp, hs, cls, norm, tabs, note in m23:
        rd = sex2deg(ra, dec)
        gs = G.split("/")
        rows.append(xrow(system=nm, ra_deg=rd[0], dec_deg=rd[1], coord_note="converted from sexagesimal in tab:summary",
                         z=z, gaia_g_a=gs[0], gaia_g_b=gs[1] if len(gs) > 1 else "", gaia_ipd_frac_multi_peak=fmp,
                         sep_arcsec=sep, flux_ratio_b_over_a=fr(hp, hs),
                         flux_ratio_note=("derived from LBT H-band mags (%s/%s)" % (hp, hs)) if hp else "",
                         class_published=cls, class_norm=norm, instrument="LBT/LUCI, Keck/OSIRIS, VLT/ERIS",
                         source_paper="Mannucci+2023 arXiv:2305.07396", source_table=tabs,
                         notes=("no PA published" + ("; " + note if note else ""))))

    # ---- Ciurlo+2023, arXiv:2301.03091.  Hand-transcribed from tab:observations and tab:results.
    ci = [
        ("J1026+6023", "10:26:31.13", "+60:23:30.13", "1.660", "21", "0.61", "AGN + Star", "star_superposition", "102", ""),
        ("J1608+2716 (A-B)", "16:08:29.23", "+27:16:26.74", "2.575", "14", "0.25", "dual/triple AGN", "dual", "-357", "triple system: component B"),
        ("J1608+2716 (A-C)", "16:08:29.23", "+27:16:26.74", "2.575", "14", "0.29", "dual/triple AGN", "dual", "-357", "triple system: component C"),
        ("J1613+1708", "16:13:20.01", "+17:08:39.40", "1.547", "14", "0.71", "dual AGN", "dual", "135", ""),
        ("J2335+3201", "23:35:22.52", "+32:01:09.08", "0.904", "13", "0.61", "dual AGN", "dual", "-106", ""),
    ]
    for nm, ra, dec, z, fmp, sep, cls, norm, obs_pa, note in ci:
        rd = sex2deg(ra, dec)
        rows.append(xrow(system=nm, ra_deg=rd[0], dec_deg=rd[1], coord_note="converted from sexagesimal in tab:observations",
                         z=z, gaia_ipd_frac_multi_peak=fmp, sep_arcsec=sep, class_published=cls, class_norm=norm,
                         instrument="Keck/OSIRIS", source_paper="Ciurlo+2023 arXiv:2301.03091",
                         source_table="tab:observations; tab:results",
                         notes="pair PA not published: the observing-setup table has an undefined 'PA' column (%s deg) that may be the instrument PA, so it is NOT used as the pair PA%s"
                               % (obs_pa, "; " + note if note else "")))

    # ---- Gross+2024 / Chen+2024 systems that are not in the Chen+2022 HST sample
    g = g1["J1327+1036"]
    rd = sex2deg(g["ra"], g["dec"])
    a = c24["J1327+1036"]
    rows.append(xrow(system="J1327+1036", ra_deg=rd[0], dec_deg=rd[1],
                     coord_note="converted from sexagesimal in Gross+2024 Table 1 (Chen+2024 Table 2: %s, %s)" % (a["ra"], a["dec"]),
                     z=g["z"], gaia_g_a=g["G"], sep_arcsec=g["sep"], pa_deg_published=g["pa"],
                     pa_convention="primary to secondary, degrees East of North (0..360)",
                     pa_deg_east_of_north_0_360_derived=pa360(g["pa"]),
                     flux_ratio_b_over_a="%.3f" % (1 / 7.1),
                     flux_ratio_note="derived: inverse of published F160W PSF flux ratio f1/f2 = %s" % gf["J1327+1036"],
                     class_published="Gross+2024: %s; Chen+2024: %s (unconfirmed)" % (g["cls"], a["cls"]),
                     class_norm="dual", instrument="HST/WFC3 F160W, VLA, Gemini/GMOS or HST/STIS",
                     source_paper="Gross+2024 arXiv:2409.16363; Chen+2024 arXiv:2409.16351",
                     source_table="Gross Table 1 + GALFIT Summary table; Chen+2024 Table 2",
                     notes="VODKA target not in the Chen+2022 HST snapshot sample"))
    a = c24["J1225+4831"]
    rows.append(xrow(system="J1225+4831", ra_deg=a["ra"], dec_deg=a["dec"], coord_note="degrees as published",
                     z="3.090", sep_arcsec=a["sep"], class_published=a["cls"] + " (confirmed)",
                     class_norm="dual_or_lensed", instrument="Gemini/GMOS or HST/STIS",
                     source_paper="Chen+2024 arXiv:2409.16351", source_table="Table 2",
                     notes="no PA published; VODKA target not in the Chen+2022 HST snapshot sample; z from the class string"))

    # ---- arXiv:2603.03042: 17 spectroscopic dual quasars.  These are WIDE (Gaia-resolved) pairs.
    tex = read("src_2603.03042/4.8.tex")
    comp = {}
    for r in table_rows(tex, "\\label{DQ_parameters}", "\\tablefoot"):
        r = re.sub(r"\\multirow\{2\}\{\*\}\{([^}]*)\}", r"\1", r.replace("\n", " "))
        c = [x.strip() for x in r.split("&")]
        c[0] = re.sub(r".*\\hline", "", c[0]).strip()
        if len(c) == 8 and re.match(r"J\d{4}", c[0]):
            nm = clean(c[0])
            comp.setdefault(nm[:-1], {})[nm[-1]] = dict(ra=clean(c[1]), dec=clean(c[2]), G=clean(c[3]),
                                                        z=clean(c[4]), sep=clean(c[5]))
    for nm, ab in comp.items():
        A, Bc = ab["A"], ab["B"]
        ra1, de1, ra2, de2 = [math.radians(float(x)) for x in (A["ra"], A["dec"], Bc["ra"], Bc["dec"])]
        dra = ra2 - ra1
        pa = math.degrees(math.atan2(math.sin(dra) * math.cos(de2),
                                     math.cos(de1) * math.sin(de2) - math.sin(de1) * math.cos(de2) * math.cos(dra))) % 360
        rows.append(xrow(system=nm, ra_deg=A["ra"], dec_deg=A["dec"],
                         coord_note="component A, degrees as published (B: %s, %s)" % (Bc["ra"], Bc["dec"]),
                         z=A["z"], gaia_g_a=A["G"], gaia_g_b=Bc["G"], sep_arcsec=A["sep"],
                         pa_convention="no PA published; derived column is A to B, East of North, computed from the published coordinates",
                         pa_deg_east_of_north_0_360_derived="%.1f" % pa,
                         flux_ratio_b_over_a=fr(A["G"], Bc["G"]), flux_ratio_note="derived from Gaia G mags of A and B",
                         class_published="dual quasar (z_B=%s)" % Bc["z"], class_norm="dual",
                         instrument="spectroscopy of Gaia-resolved pairs",
                         source_paper="arXiv:2603.03042", source_table="Table 1 (DQ_parameters)",
                         notes="WIDE pair resolved by Gaia; not a sub-arcsecond benchmark, useful only as a resolved control; A/B labels are the paper's and A is not always the brighter"))
    return rows


def write(path, rows, cols=None):
    cols = cols or list(rows[0].keys())
    with open(os.path.join(HERE, path), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


def main():
    rows, problems, c24, g1, gf = build_chen()
    write("chen2022_hst.csv", rows)
    extra = build_extra(c24, g1, gf)
    write("extra_doubles.csv", extra, XCOLS)
    from collections import Counter
    print("chen rows", len(rows), Counter(r["hst_outcome"] for r in rows))
    print("chen2022_class", Counter(r["chen2022_class"] for r in rows if r["chen2022_class"]))
    print("updated_class", Counter(r["updated_class"] for r in rows))
    print("updated (multiples only)", Counter(r["updated_class"] for r in rows if r["hst_outcome"] == "multiple"))
    m = [r for r in rows if r["hst_outcome"] == "multiple"]
    print("multiples with sep", sum(1 for r in m if r["sep_arcsec"]),
          "sep<0.4:", [(r["short_name"], r["sep_arcsec"], r["updated_class"], r["n_gaia_dr2_sources"]) for r in m if r["sep_arcsec"] and float(r["sep_arcsec"]) < 0.4])
    print("chen24 matched", sum(1 for r in rows if r["chen2024_spec_class"]), "of", len(c24),
          "| gross matched", sum(1 for r in rows if r["gross2024_class"]), "of", len(g1))
    print("extra rows", len(extra), Counter(r["source_paper"] for r in extra))
    print("extra class", Counter(r["class_norm"] for r in extra))
    print("extra sub-arcsec with sep<0.4:", sum(1 for r in extra if r["sep_arcsec"] and float(r["sep_arcsec"]) < 0.4),
          "| with PA published:", sum(1 for r in extra if r["pa_deg_published"]))
    print("PROBLEMS:", problems)
    for r in rows:
        if r["notes"]:
            print("  ", r["short_name"], "|", r["notes"])


if __name__ == "__main__":
    sys.exit(main())
