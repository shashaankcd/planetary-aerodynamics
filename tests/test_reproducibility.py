"""Automated reproducibility and release-hygiene test suite for both Preprint v1.0
packages (Paper 1 atmospheric screening & Paper 2 analytical/10-deg CFD verification).
"""
import base64
import csv
import json
import math
import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
VERIF_DIR = REPO_ROOT / "data" / "verified_results"
CFD_DIR = REPO_ROOT / "cfd" / "naca0012_10deg_su2_v860"

# Base64-encoded forbidden internal/path tokens so test files remain clean too
_BANNED_B64 = [
    "Zm9yZW5zaWM=", "d29ya3NwYWNl", "ZWFybGllciBwcm9qZWN0", "bGVnYWN5IHNjcmlwdA==",
    "cG9zdC1tYW5pZmVzdA==", "c3VwZXJzZWRlZA==", "ZGVwcmVjYXRlZA==",
    "dW52ZXJpZmllZCBwcm9zZQ==", "b3ZlcndyaXR0ZW4=", "cmV0cmFjdGVk",
    "MjQ2LXJ1bg==", "Y29uc3RhbnRzLnB5", "MTAuMDl4", "MTAuMDlcdGltZXM=", "MTQta25vdA==",
    "OTYsMDEz", "OTIsNjE1", "Q29kZXg=", "c3ludGhldGlj", "U3RlZmZp",
    "QnJvd25pZS1MYXB0b3A=", "MDlfQU5USUdSQVZJVFlfQVVESVQ=", "MDdfQ0hBVEc=",
    "Q0ZEX1RPT0xT", "Tk9UIEZPUiBQVUJMSUMgUkVMRUFTRQ==",
]


def read_hist(path: Path):
    with path.open("r", encoding="utf-8", newline="") as f:
        return [{k.strip(): float(v) for k, v in r.items()} for r in csv.DictReader(f, skipinitialspace=True)]


def read_surf(path: Path):
    with path.open("r", encoding="utf-8", newline="") as f:
        return [{k.strip(): float(v) for k, v in r.items()} for r in csv.DictReader(f, skipinitialspace=True)]


def test_paper1_verified_crossings_and_knudsen():
    p1 = json.loads((VERIF_DIR / "paper1_complete_verification.json").read_text(encoding="utf-8"))
    p2 = json.loads((VERIF_DIR / "paper2_analytics_verification.json").read_text(encoding="utf-8"))

    us76 = p2["earth_closure_verification"]["fine_coesa_us76_ambiance"]
    assert abs(us76["h_K_real_km"] - 76.6609) < 0.01
    assert abs(us76["residual_with_radius_term_m"]) < 1.0

    ti = p1["titan"]
    assert abs(ti["crossings"]["Macro"]["crossing_linear_km"] - 350.02) < 0.02
    assert abs(ti["crossings"]["Micro"]["crossing_linear_km"] - 504.27) < 0.02
    assert ti["descent_alt_sigma_range_km"][1] < 150.0
    assert ti["crossings"]["Macro"]["Kn_inf_N2_VHS"] < 0.01
    assert ti["crossings"]["Micro"]["Kn_inf_N2_VHS"] > 0.01

    ma = p1["mars"]["crossings"]
    assert abs(ma["Macro"]["crossing_above_landing_site_km"] - 56.65) < 0.02
    assert abs(ma["Micro"]["crossing_above_landing_site_km"] - 78.30) < 0.02
    assert ma["Micro"]["Kn_inf_CO2_VHS"] > 0.01

    pl_in = p1["pluto"]["entry"]["crossings"]
    pl_ex = p1["pluto"]["exit"]["crossings"]
    assert pl_in["Macro"]["crossing_z_km"] is None
    assert abs(pl_in["Micro"]["crossing_radius_km"] - pl_ex["Micro"]["crossing_radius_km"]) < 0.01
    assert pl_in["Micro"]["Kn_inf_N2_VHS"] > 0.01

    assert p1["earth"]["NRLMSIS2_solar_mean"]["Micro"]["Kn_at_h_K"] > 0.01
    assert p1["venus"]["day"]["crossings"]["Micro"]["Kn_inf_CO2_VHS"] > 0.01


def test_paper2_analytics_and_10deg_cfd_outputs():
    p2_full = json.loads((VERIF_DIR / "paper2_analytics_verification.json").read_text(encoding="utf-8"))
    p2 = p2_full["paper2_analytics"]
    assert abs(p2["isentropic_gamma"]["Mars_1.294"]["pct_diff_vs_1p40"] - 4.54) < 0.05
    assert abs(p2["isentropic_gamma"]["Venus_1.186"]["pct_diff_vs_1p40"] - 9.56) < 0.05
    assert abs(p2["isentropic_gamma"]["Venus_1.186"]["pct_diff_vs_1p40_at_M1p00"] - 15.06) < 0.05
    assert abs(p2["peng_robinson"]["Venus_CO2_surface"]["Z_density"] - 1.0083) < 0.001
    assert abs(p2["peng_robinson"]["Titan_N2_surface"]["Z_density"] - 0.9633) < 0.001
    assert 1.33 < p2["shock_attachment"]["tc_0.08"]["Earth_1.400"] < 1.40
    assert 1.40 < p2["shock_attachment"]["tc_0.12"]["Earth_1.400"] < 1.46
    assert abs(p2_full["surface_reference_states"]["Pluto"]["Re_10ms_1m"] - 329.26) < 0.5

    cfd_json = json.loads((VERIF_DIR / "cfd_10deg_complete_verification.json").read_text(encoding="utf-8"))

    h6 = read_hist(CFD_DIR / "L6_14336" / "history.csv")
    assert len(h6) == 1667
    assert math.isclose(h6[-1]["CL"], cfd_json["grids"]["L6"]["CL"], rel_tol=1e-9)
    assert math.isclose(h6[-1]["CD"], cfd_json["grids"]["L6"]["CD"], rel_tol=1e-9)

    h5 = []
    for i in (1, 2, 3):
        h5.extend(read_hist(CFD_DIR / "L5_57344" / "prior_stages" / f"stage{i}_history.csv"))
    h5.extend(read_hist(CFD_DIR / "L5_57344" / "history.csv"))
    assert len(h5) == 4800
    assert math.isclose(h5[-1]["CL"], cfd_json["grids"]["L5"]["CL"], rel_tol=1e-9)

    h4 = []
    for i in (1, 2, 3, 4):
        h4.extend(read_hist(CFD_DIR / "L4_229376" / "prior_stages" / f"stage{i}_history.csv"))
    h4.extend(read_hist(CFD_DIR / "L4_229376" / "history.csv"))
    assert len(h4) == 3700
    assert abs(h4[-1]["rms[Rho]"] - (-11.4369)) < 0.01
    assert abs(h4[-1]["CL"] - 1.09689) < 1e-4
    assert abs(h4[-1]["CD"] - 0.01249) < 1e-4

    s4 = read_surf(CFD_DIR / "L4_229376" / "surface_flow.csv")
    yps4 = [r["Y_Plus"] for r in s4]
    assert max(yps4) <= 1.0
    assert abs(max(yps4) - 0.72) < 0.02


_STALE_DATE_B64 = [
    "amFudWFyeSAyMDI3", "MjAyNy0wMQ==", "eWVhcjogMjAyNw==",
    "MjAyNi0xMi0wMQ==", "MjAyNjExMjU=", "MjAyNjExMjY=",
]


def test_release_hygiene_clean_public_state():
    forbidden = [base64.b64decode(b).decode("utf-8") for b in _BANNED_B64]
    stale_dates = [base64.b64decode(b).decode("utf-8") for b in _STALE_DATE_B64]
    text_exts = {".py", ".tex", ".md", ".json", ".cff", ".toml", ".txt", ".csv", ".cfg", ".dat", ".tbl", ".tab", ".TAB"}
    date_check_exts = {".py", ".tex", ".md", ".json", ".cff", ".toml"}
    hex_re = re.compile(r"\b[0-9a-fA-F]{40,70}\b")
    for p in REPO_ROOT.rglob("*"):
        if not p.is_file() or p.suffix not in text_exts:
            continue
        raw_txt = p.read_text(encoding="utf-8", errors="ignore")
        txt_low = raw_txt.lower()
        for tok in forbidden:
            assert tok.lower() not in txt_low, f"Forbidden token {tok!r} found in {p.relative_to(REPO_ROOT)}"
        if p.suffix in date_check_exts:
            for dtok in stale_dates:
                assert dtok not in txt_low, f"Stale date token {dtok!r} found in {p.relative_to(REPO_ROOT)}"
        for m in hex_re.finditer(raw_txt):
            assert len(m.group(0)) == 64, f"Non-64-char SHA-256 candidate in {p.relative_to(REPO_ROOT)}: {m.group(0)}"

    assert (REPO_ROOT / "data" / "atmospheres" / "titan_hasi" / "ERRATA.TXT").exists()
    assert (REPO_ROOT / "data" / "cfd_references" / "tmr_CLCD_Ladson_expdata.dat").exists()
    assert (REPO_ROOT / "data" / "cfd_references" / "tmr_cfl3d_cp_10deg_nopv.dat").exists()
    assert (REPO_ROOT / "data" / "cfd_references" / "tmr_cfl3d_results_sa_nopv_withN.dat").exists()
    assert (REPO_ROOT / "cfd" / "naca0012_10deg_su2_v860" / "README.md").exists()

    for psub, ptex in (
        ("paper_1", "Preprint_Paper1_Generalized_Planetary_Aerodynamic_Boundaries_v1.tex"),
        ("paper_2", "Preprint_Paper2_Cross_Planetary_Aerodynamic_Similarity_NACA0012_v1.tex"),
    ):
        pdir = REPO_ROOT / "manuscripts" / psub
        main_tex = (pdir / ptex).read_text(encoding="utf-8")
        assert "\\fbox" not in main_tex, f"Unexpected callout \\fbox in {psub}"
        assert not re.search(r"\\bibitem\[", main_tex), f"Author-year optional \\bibitem[...] found in {psub}"
        # Expand \input{figures_tables/...} in document order so citation order matches compiled text
        expanded = re.sub(
            r"\\input\{([^}]+)\}",
            lambda m: (pdir / m.group(1)).read_text(encoding="utf-8") if (pdir / m.group(1)).exists() else "",
            main_tex,
        )
        assert "---" not in expanded and "\u2014" not in expanded, f"Long em-dash found in {psub} LaTeX sources"
        bib_list = re.findall(r"\\bibitem\{([^}]+)\}", expanded)
        bibs = set(bib_list)
        assert len(bib_list) == len(bibs), f"Duplicate \\bibitem in {psub}"
        cite_order = []
        for m in re.findall(r"\\cite[a-zA-Z]*\*?(?:\[[^\]]*\])*\{([^}]+)\}", expanded):
            for k in m.split(","):
                key = k.strip()
                if key not in cite_order:
                    cite_order.append(key)
        cites = set(cite_order)
        labels = set(re.findall(r"\\label\{([^}]+)\}", expanded))
        refs = {k.strip() for m in re.findall(r"\\(?:eq|c|C)?ref\{([^}]+)\}", expanded) for k in m.split(",")}
        assert cites == bibs, f"{psub} citation mismatch: missing={cites - bibs}, uncited={bibs - cites}"
        assert bib_list == cite_order, f"{psub} bib order does not match first-appearance order: bib={bib_list} vs cite={cite_order}"
        assert not (refs - labels), f"{psub} undefined refs: {refs - labels}"
