"""Generate clean vector PDF figures and booktabs LaTeX tables for Paper 1 (v1.0)
strictly from verified primary NASA PDS / ESA PSA and Earth reference datasets
inside data/atmospheres/ and data/verified_results/.
"""
from pathlib import Path
import csv
import json
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator

REPO_ROOT = Path(__file__).resolve().parents[1]
ATMO_DIR = REPO_ROOT / "data" / "atmospheres"
RES_DIR = REPO_ROOT / "data" / "verified_results"
VERIF_JSON = RES_DIR / "paper1_complete_verification.json"
CLOSURE_JSON = RES_DIR / "paper2_analytics_verification.json"
OUT_DIR = REPO_ROOT / "manuscripts" / "paper_1" / "figures_tables"
OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.0,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

verif = json.loads(VERIF_JSON.read_text(encoding="utf-8"))
closure = json.loads(CLOSURE_JSON.read_text(encoding="utf-8"))["earth_closure_verification"]


def make_fig1_earth():
    R_E = 6371000.0
    mu_E = 3.986004418e14

    def load_msis(tag):
        p = ATMO_DIR / "earth" / f"earth_nrlmsis20_{tag}.csv"
        rows = list(csv.DictReader(p.open("r", encoding="utf-8")))
        h_km = np.array([float(r["altitude_km"]) for r in rows])
        rho = np.array([float(r["total_density_kg_m3"]) for r in rows])
        return h_km, rho

    h_km, rho_mean = load_msis("solar_mean")
    _, rho_min = load_msis("solar_min")
    _, rho_max = load_msis("solar_max")
    mask = h_km <= 220.0
    hk = h_km[mask]
    r = R_E + hk * 1000.0
    vorb = np.sqrt(mu_E / r) / 1000.0

    def veq(rho_arr, m_over_A):
        lam_L = 2.0 * m_over_A / rho_arr
        return vorb / np.sqrt(1.0 + r / lam_L)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), constrained_layout=True)

    ax1.plot(vorb, hk, "k--", lw=1.2, label=r"Circular $V_{\mathrm{orb}}(h)$")
    for m_over_A, col, lbl, vkey in [
        (100.0, "#1f5aa6", r"Macro ($m/A=100\,\mathrm{kg/m^2}, L=2.0\,\mathrm{m}$)", "Macro"),
        (5.0, "#c44e52", r"Micro ($m/A=5\,\mathrm{kg/m^2}, L=0.15\,\mathrm{m}$)", "Micro"),
    ]:
        vm = veq(rho_mean[mask], m_over_A)
        vmin = veq(rho_min[mask], m_over_A)
        vmax = veq(rho_max[mask], m_over_A)
        ax1.fill_betweenx(hk, np.minimum(vmin, vmax), np.maximum(vmin, vmax), color=col, alpha=0.18)
        ax1.plot(vm, hk, color=col, lw=1.8, label=lbl)
        hk_pt = verif["earth"]["NRLMSIS2_solar_mean"][vkey]["h_K_km"]
        vk_pt = (math.sqrt(mu_E / (R_E + hk_pt * 1000.0)) / math.sqrt(2.0)) / 1000.0
        hb_pt = verif["earth"]["NRLMSIS2_solar_mean"][vkey]["h_Berend_km"]
        vb_pt = verif["earth"]["NRLMSIS2_solar_mean"][vkey]["V_eq_Berend_m_s"] / 1000.0
        hc_pt = verif["earth"]["NRLMSIS2_solar_mean"][vkey]["h_cont_Kn0p01_km"]
        ax1.plot(vk_pt, hk_pt, "o", color=col, ms=5.5)
        ax1.plot(vb_pt, hb_pt, "s", color=col, ms=5.0)
        ax1.axhline(hc_pt, color=col, ls=":", lw=1.0, alpha=0.8)

    ax1.annotate(r"$h_K$ ($\bullet$), $h_{\mathrm{B\acute{e}rend}}$ ($\blacksquare$), $Kn_\infty=0.01$ ($\cdots$)",
                 xy=(0.04, 0.93), xycoords="axes fraction", fontsize=8.0,
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.75", alpha=0.9))
    ax1.set_xlabel(r"Horizontal Equilibrium Speed $V_{\mathrm{eq}}$ [km/s]")
    ax1.set_ylabel("Geometric Altitude $h$ [km]")
    ax1.set_xlim(0.0, 8.3)
    ax1.set_ylim(40.0, 180.0)
    ax1.grid(True, alpha=0.28)
    ax1.set_title("(a) Earth Radial-Equilibrium Airspeed (NRLMSIS 2.0)")
    ax1.legend(loc="lower right", frameon=True)

    p_us76 = ATMO_DIR / "earth" / "us_standard_atmosphere_1976_ambiance.csv"
    urows = list(csv.DictReader(p_us76.open("r", encoding="utf-8")))
    ak = [k for k in urows[0] if "alt" in k.lower() or k.lower().startswith("h")][0]
    tk = [k for k in urows[0] if k.lower().startswith("t") or "temp" in k.lower()][0]
    sc = 1000.0 if "km" in ak.lower() else 1.0
    uh_m = np.array([float(r[ak]) * sc for r in urows])
    uT = np.array([float(r[tk]) for r in urows])
    T_spl = PchipInterpolator(uh_m, uT)

    zs = np.linspace(0.0, 85000.0, 850)
    R_us76_eff = 6356766.0
    g0 = 9.80665
    R_air = 287.05287
    Hp0 = R_air * uT[0] / g0
    gz = g0 * (R_us76_eff / (R_us76_eff + zs)) ** 2
    Hp_z = R_air * T_spl(zs) / gz
    integrand = 1.0 / Hp_z - 1.0 / Hp0
    cum_int = np.array([np.trapezoid(integrand[:i + 1], zs[:i + 1]) if i > 0 else 0.0 for i in range(len(zs))])
    eh_curve_km = Hp0 * (cum_int + np.log(T_spl(zs) / uT[0])) / 1000.0

    ax2.plot(T_spl(zs), zs / 1000.0, color="#2b7a78", lw=1.8, label=r"COESA US76 $T(h)$ [K]")
    ax2.axhline(closure["fine_coesa_us76_ambiance"]["h_K_real_km"], color="#1f5aa6", ls="--", lw=1.1,
                label=rf"US76 Macro $h_K^{{\mathrm{{real}}}} = {closure['fine_coesa_us76_ambiance']['h_K_real_km']:.2f}\,\mathrm{{km}}$")
    ax2.set_xlabel("Kinetic Temperature $T(h)$ [K]", color="#2b7a78")
    ax2.set_ylabel("Geometric Altitude $h$ [km]")
    ax2.set_ylim(0.0, 86.0)
    ax2.grid(True, alpha=0.28)
    ax2_top = ax2.twiny()
    ax2_top.plot(eh_curve_km, zs / 1000.0, color="#b85d19", lw=1.8, ls="-.", label=r"Closure $E_H(h)$ [km]")
    ax2_top.set_xlabel(r"Cumulative Non-Isothermal Shift $E_H(h)$ [km]", color="#b85d19")
    ax2.set_title(r"(b) US76 Thermal Structure & Exact $E_H$ Closure")
    lines1, labels1 = ax2.get_legend_handles_labels()
    lines2, labels2 = ax2_top.get_legend_handles_labels()
    ax2.legend(lines1 + lines2, labels1 + labels2, loc="center left", bbox_to_anchor=(0.02, 0.56), frameon=True, fontsize=7.5)

    fig.savefig(OUT_DIR / "fig1_earth_equilibrium_and_closure.pdf")
    plt.close(fig)


def make_fig2_planetary_screens():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.2), constrained_layout=True)

    erows = list(csv.DictReader((ATMO_DIR / "earth" / "earth_nrlmsis20_solar_mean.csv").open("r", encoding="utf-8")))
    eh = [float(r["altitude_km"]) for r in erows if float(r["altitude_km"]) <= 550]
    erho = [float(r["total_density_kg_m3"]) for r in erows if float(r["altitude_km"]) <= 550]
    ax1.semilogx(erho, eh, color="#1f5aa6", lw=1.6, label="Earth (NRLMSIS 2.0 mean)")

    td = sorted((float(r[1]) / 1000.0, float(r[2])) for r in csv.reader((ATMO_DIR / "titan_hasi" / "HASI_L4_ACCE_DENSITY.TAB").open(), delimiter=";") if len(r) >= 3 and r[2].strip() and float(r[2]) > 0)
    td_sub = [(h, d) for h, d in td if h <= 560.0]
    ax1.semilogx([x[1] for x in td_sub], [x[0] for x in td_sub], color="#d95f02", lw=1.7, label="Titan (HASI V1.1 entry)")

    md = sorted((float(r[2]), float(r[5])) for r in csv.reader((ATMO_DIR / "mars_pathfinder" / "mars_pathfinder_edl_ddr.tab").open()) if len(r) >= 11)
    ax1.semilogx([x[1] for x in md], [x[0] for x in md], color="#c44e52", lw=1.6, label="Mars (Pathfinder EDL, above LS)")

    for p, ls in (("day", "-"), ("night", "--"), ("north", ":")):
        vd = sorted((float(r[2]), float(r[5])) for r in csv.reader((ATMO_DIR / "venus_pioneer" / f"sas_{p}_mid_atm_state.csv").open()))
        lbl = "Venus (Pioneer Day/Night/North)" if p == "day" else None
        ax1.semilogx([x[1] for x in vd], [x[0] for x in vd], color="#2ca02c", ls=ls, lw=1.5, label=lbl)

    m_N2 = 28.0134 * 1.66053906660e-27
    pd = sorted((float(r[0]), float(r[6]) * 1e19 * m_N2) for r in csv.reader((ATMO_DIR / "pluto_rex" / "nh_pluto_rex_profile_entry.tab").open()) if len(r) == 12)
    ax1.semilogx([x[1] for x in pd], [x[0] for x in pd], color="#7570b3", lw=1.7, label=r"Pluto (REX entry, pure $\mathrm{N_2}$)")

    pts_macro = [
        (200.0 / (6371000.0 + verif["earth"]["NRLMSIS2_solar_mean"]["Macro"]["h_K_km"] * 1000.0), verif["earth"]["NRLMSIS2_solar_mean"]["Macro"]["h_K_km"], "#1f5aa6"),
        (verif["titan"]["crossings"]["Macro"]["rho_at_crossing_kg_m3"], verif["titan"]["crossings"]["Macro"]["crossing_linear_km"], "#d95f02"),
        (verif["mars"]["crossings"]["Macro"]["rho_at_crossing_kg_m3"], verif["mars"]["crossings"]["Macro"]["crossing_above_landing_site_km"], "#c44e52"),
        (verif["venus"]["day"]["crossings"]["Macro"]["rho_at_crossing_kg_m3"], verif["venus"]["day"]["crossings"]["Macro"]["crossing_km"], "#2ca02c"),
    ]
    pts_micro = [
        (10.0 / (6371000.0 + verif["earth"]["NRLMSIS2_solar_mean"]["Micro"]["h_K_km"] * 1000.0), verif["earth"]["NRLMSIS2_solar_mean"]["Micro"]["h_K_km"], "#1f5aa6"),
        (verif["titan"]["crossings"]["Micro"]["rho_at_crossing_kg_m3"], verif["titan"]["crossings"]["Micro"]["crossing_linear_km"], "#d95f02"),
        (verif["mars"]["crossings"]["Micro"]["rho_at_crossing_kg_m3"], verif["mars"]["crossings"]["Micro"]["crossing_above_landing_site_km"], "#c44e52"),
        (verif["venus"]["day"]["crossings"]["Micro"]["rho_at_crossing_kg_m3"], verif["venus"]["day"]["crossings"]["Micro"]["crossing_km"], "#2ca02c"),
        (10.0 / (verif["pluto"]["entry"]["crossings"]["Micro"]["crossing_radius_km"] * 1000.0), verif["pluto"]["entry"]["crossings"]["Micro"]["crossing_z_km"], "#7570b3"),
    ]
    for rx, hy, c in pts_macro:
        ax1.plot(rx, hy, "o", color=c, ms=6.0, mec="k", mew=0.5)
    for rx, hy, c in pts_micro:
        ax1.plot(rx, hy, "^", color=c, ms=6.5, mec="k", mew=0.5)

    ax1.set_xlim(1e-9, 2e0)
    ax1.set_ylim(0.0, 560.0)
    ax1.set_xlabel(r"Mass Density $\rho$ [$\mathrm{kg/m^3}$]")
    ax1.set_ylabel("Altitude Above Product Reference [km]")
    ax1.set_title(r"(a) Primary PDS/PSA Profiles & $\Lambda_L = r$ Crossings")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="upper right", frameon=True, fontsize=7.6)
    ax1.annotate("Circles: Macro ($100\\,\\mathrm{kg/m^2}$)\nTriangles: Micro ($5\\,\\mathrm{kg/m^2}$)",
                 xy=(0.03, 0.78), xycoords="axes fraction", fontsize=7.8,
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.75", alpha=0.9))

    bodies = ["Earth\n(MSIS)", "Venus\n(Day)", "Mars\n(MPF)", "Titan\n(HASI)", "Pluto\n(REX)"]
    kn_macro = [
        verif["earth"]["NRLMSIS2_solar_mean"]["Macro"]["Kn_at_h_K"],
        verif["venus"]["day"]["crossings"]["Macro"]["Kn_inf_CO2_VHS"],
        verif["mars"]["crossings"]["Macro"]["Kn_inf_CO2_VHS"],
        verif["titan"]["crossings"]["Macro"]["Kn_inf_N2_VHS"],
        np.nan,
    ]
    kn_micro = [
        verif["earth"]["NRLMSIS2_solar_mean"]["Micro"]["Kn_at_h_K"],
        verif["venus"]["day"]["crossings"]["Micro"]["Kn_inf_CO2_VHS"],
        verif["mars"]["crossings"]["Micro"]["Kn_inf_CO2_VHS"],
        verif["titan"]["crossings"]["Micro"]["Kn_inf_N2_VHS"],
        verif["pluto"]["entry"]["crossings"]["Micro"]["Kn_inf_N2_VHS"],
    ]
    x = np.arange(len(bodies))
    w = 0.34
    ax2.bar(x[:4] - w / 2, kn_macro[:4], width=w, color="#1f5aa6", label=r"Macro ($m/A=100, L=2.0\,\mathrm{m}$)")
    ax2.bar(x + w / 2, kn_micro, width=w, color="#c44e52", label=r"Micro ($m/A=5, L=0.15\,\mathrm{m}$)")
    ax2.axhline(0.01, color="k", ls="--", lw=1.3, label=r"Continuum screen $Kn_\infty = 0.01$")
    ax2.set_yscale("log")
    ax2.set_ylim(1e-4, 1.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels(bodies)
    ax2.set_ylabel(r"VHS Freestream Knudsen Number $Kn_\infty(h_K)$")
    ax2.set_title(r"(b) Continuum Validity Screen at $\Lambda_L = r$ Crossings")
    ax2.grid(True, which="both", axis="y", alpha=0.25)
    ax2.annotate("No Macro\ncrossing", xy=(4 - w / 2, 2.2e-4), ha="center", fontsize=7.3, color="0.35")
    ax2.legend(loc="upper left", frameon=True, fontsize=7.8)

    fig.savefig(OUT_DIR / "fig2_primary_planetary_screens.pdf")
    plt.close(fig)


def make_fig3_extensions():
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(11.2, 3.6), constrained_layout=True)

    R_E = 6371000.0
    mu_E = 3.986004418e14
    om_E = 7.2921150e-5
    erows = list(csv.DictReader((ATMO_DIR / "earth" / "earth_nrlmsis20_solar_mean.csv").open("r", encoding="utf-8")))
    hs_km = np.array([float(r["altitude_km"]) for r in erows if 65.0 <= float(r["altitude_km"]) <= 90.0])
    rhos = np.array([float(r["total_density_kg_m3"]) for r in erows if 65.0 <= float(r["altitude_km"]) <= 90.0])
    r = R_E + hs_km * 1000.0
    g = mu_E / (r ** 2)
    lam = 200.0 / rhos
    for s_E, col, lbl in [(0.0, "k", "Non-rotating"), (+1.0, "#1f5aa6", "Eastward (co-rotating)"), (-1.0, "#c44e52", "Westward (counter-rot.)")]:
        vf = s_E * om_E * r
        A = 1.0 / lam + 1.0 / r
        B = 2.0 * vf / r
        C = (vf ** 2) / r - g
        vair = (-B + np.sqrt(B ** 2 - 4.0 * A * C)) / (2.0 * A)
        ax1.plot(vair / 1000.0, hs_km, color=col, lw=1.6, ls=("--" if s_E == 0 else "-"), label=lbl)
    vorb_s2 = np.sqrt(g * r / 2.0) / 1000.0
    ax1.plot(vorb_s2, hs_km, color="0.45", ls=":", lw=1.2, label=r"$V_{\mathrm{orb}}/\sqrt{2}$")
    ax1.set_xlabel(r"Equatorial Airspeed $V_{\mathrm{air}}$ [km/s]")
    ax1.set_ylabel("Altitude $h$ [km]")
    ax1.set_title("(a) Earth Rotating-Frame Split")
    ax1.grid(True, alpha=0.28)
    ax1.legend(loc="lower right", fontsize=7.3)

    h_all = []
    fracs = {k: [] for k in ("N2_m3", "O2_m3", "O_m3", "He_m3")}
    all_keys = ("N2_m3", "O2_m3", "O_m3", "He_m3", "H_m3", "Ar_m3", "N_m3")
    for rw in erows:
        z = float(rw["altitude_km"])
        if z <= 500.0:
            vals = {k: (float(rw[k]) if rw.get(k, "").strip() else 0.0) for k in all_keys}
            nt = sum(vals.values())
            if nt > 0:
                h_all.append(z)
                for k in fracs:
                    fracs[k].append(max(vals[k] / nt, 1e-7))
    for k, col, lbl in [("N2_m3", "#1f5aa6", r"$\mathrm{N_2}$"), ("O2_m3", "#2ca02c", r"$\mathrm{O_2}$"),
                        ("O_m3", "#d95f02", r"$\mathrm{O}$"), ("He_m3", "#7570b3", r"$\mathrm{He}$")]:
        ax2.semilogx(fracs[k], h_all, color=col, lw=1.6, label=lbl)
    ax2.set_xlim(1e-5, 1.0)
    ax2.set_ylim(60.0, 500.0)
    ax2.set_xlabel("Neutral Mole Fraction")
    ax2.set_ylabel("Altitude $h$ [km]")
    ax2.set_title("(b) NRLMSIS 2.0 Heterosphere")
    ax2.grid(True, which="both", alpha=0.28)
    ax2.legend(loc="lower left", fontsize=7.6)

    kns = np.logspace(-3, 2, 300)
    phi = np.clip((np.log10(kns) - (-2.0)) / (1.0 - (-2.0)), 0.0, 1.0) * (0.5 * math.pi)
    w_fm = np.sin(phi) ** 2
    cl_bridge = (1.0 - w_fm) * 1.0 + w_fm * 0.15
    ax3.semilogx(kns, 1.0 - w_fm, color="#1f5aa6", lw=1.7, label=r"Continuum weight $1-\sin^2\phi$")
    ax3.semilogx(kns, cl_bridge, color="#c44e52", lw=1.6, ls="--", label=r"Illustrative $C_L(Kn_\infty)/C_{L,\mathrm{cont}}$")
    ax3.axvline(0.01, color="k", ls=":", lw=1.2, label=r"$Kn_\infty = 0.01$ screen")
    ax3.set_xlabel(r"Freestream Knudsen Number $Kn_\infty$")
    ax3.set_ylabel("Normalized Weight / Coefficient")
    ax3.set_title("(c) Heuristic Bridging Illustration")
    ax3.grid(True, which="both", alpha=0.28)
    ax3.legend(loc="lower left", fontsize=7.2)

    fig.savefig(OUT_DIR / "fig3_extensions.pdf")
    plt.close(fig)


def make_tables():
    us76 = closure["fine_coesa_us76_ambiance"]
    m_min = verif["earth"]["NRLMSIS2_solar_min"]
    m_mean = verif["earth"]["NRLMSIS2_solar_mean"]
    m_max = verif["earth"]["NRLMSIS2_solar_max"]

    t1 = rf"""\begin{{table}}[!htbp]
\centering
\caption{{Verified Earth aerodynamic boundary diagnostics ($R_E = 6{{,}}371.0\,\mathrm{{km}}$, $C_L = 1.0$, $C_D = 2.0$) comparing analytical 161-knot COESA US76 ($0\text{{--}}86\,\mathrm{{km}}$) against 2,001-row NRLMSIS~2.0 ($0\text{{--}}1{{,}}000\,\mathrm{{km}}$) across solar activity levels.}}
\label{{tab:earth_verified}}
\footnotesize
\setlength{{\tabcolsep}}{{3.5pt}}
\begin{{tabular}}{{llrrrrrr}}
\toprule
Profile & Case & $h_K^{{\mathrm{{real}}}}$ (km) & $E_H^{{\mathrm{{direct}}}}$ (km) & $h_{{\mathrm{{B\acute{{e}}rend}}}}$ (km) & $h_{{\mathrm{{cont}}}}$ (km) & $Kn_\infty(h_K)$ & $h_{{\mathrm{{sens}}}}(10^{{-4}})$ (km) \\
\midrule
COESA US76 & Macro & {us76['h_K_real_km']:.2f} & {us76['E_H_direct_km']:.2f}$^{{\dagger}}$ & -- & -- & $9.6\times 10^{{-4}}$ & -- \\
NRLMSIS 2.0 (min) & Macro & {m_min['Macro']['h_K_km']:.2f} & {m_min['Macro']['E_H_direct_km']:.2f} & {m_min['Macro']['h_Berend_km']:.2f} & {m_min['Macro']['h_cont_Kn0p01_km']:.2f} & $9.6\times 10^{{-4}}$ & {m_min['Macro']['h_sens_1e-4_km']:.2f} \\
NRLMSIS 2.0 (mean) & Macro & {m_mean['Macro']['h_K_km']:.2f} & {m_mean['Macro']['E_H_direct_km']:.2f} & {m_mean['Macro']['h_Berend_km']:.2f} & {m_mean['Macro']['h_cont_Kn0p01_km']:.2f} & $9.7\times 10^{{-4}}$ & {m_mean['Macro']['h_sens_1e-4_km']:.2f} \\
NRLMSIS 2.0 (max) & Macro & {m_max['Macro']['h_K_km']:.2f} & {m_max['Macro']['E_H_direct_km']:.2f} & {m_max['Macro']['h_Berend_km']:.2f} & {m_max['Macro']['h_cont_Kn0p01_km']:.2f} & $9.6\times 10^{{-4}}$ & {m_max['Macro']['h_sens_1e-4_km']:.2f} \\
\addlinespace[3pt]
NRLMSIS 2.0 (min) & Micro & {m_min['Micro']['h_K_km']:.2f} & {m_min['Micro']['E_H_direct_km']:.2f} & {m_min['Micro']['h_Berend_km']:.2f} & {m_min['Micro']['h_cont_Kn0p01_km']:.2f} & $0.251$ & {m_min['Micro']['h_sens_1e-4_km']:.2f} \\
NRLMSIS 2.0 (mean) & Micro & {m_mean['Micro']['h_K_km']:.2f} & {m_mean['Micro']['E_H_direct_km']:.2f} & {m_mean['Micro']['h_Berend_km']:.2f} & {m_mean['Micro']['h_cont_Kn0p01_km']:.2f} & $0.252$ & {m_mean['Micro']['h_sens_1e-4_km']:.2f} \\
NRLMSIS 2.0 (max) & Micro & {m_max['Micro']['h_K_km']:.2f} & {m_max['Micro']['E_H_direct_km']:.2f} & {m_max['Micro']['h_Berend_km']:.2f} & {m_max['Micro']['h_cont_Kn0p01_km']:.2f} & $0.251$ & {m_max['Micro']['h_sens_1e-4_km']:.2f} \\
\bottomrule
\end{{tabular}}
\par\vspace{{3pt}}\raggedright\footnotesize $^{{\dagger}}$On COESA US76, leading-order closure gives $12.61\,\mathrm{{km}}$, and Eq.~\eqref{{eq:EH_integral}} with the spherical radius-ratio term yields $12.6258\,\mathrm{{km}}$ (matching direct $h_K^{{\mathrm{{iso}}}} - h_K^{{\mathrm{{real}}}} = 12.6252\,\mathrm{{km}}$ within $0.6\,\mathrm{{m}}$). US76 terminates at $86\,\mathrm{{km}}$ below $h_{{\mathrm{{cont}}}}, h_{{\mathrm{{B\acute{{e}}rend}}}}$, and Micro $h_K$.
\end{{table}}
"""
    (OUT_DIR / "tab1_earth_verified.tex").write_text(t1, encoding="utf-8")

    ti = verif["titan"]["crossings"]
    ma = verif["mars"]["crossings"]
    ve = verif["venus"]
    pl = verif["pluto"]["entry"]["crossings"]

    t2 = rf"""\begin{{table}}[!htbp]
\centering
\caption{{Conditional radial-equipartition screens ($\Lambda_L = R_p + h$, $C_L = 1.0$) computed by adjacent-point linear interpolation on primary NASA PDS / ESA PSA profiles. Altitudes are in km above each product's stated reference radius $R_0$; sensitivity brackets are deterministic scenarios, \emph{{not}} statistical confidence intervals.}}
\label{{tab:recovered_screens}}
\footnotesize
\setlength{{\tabcolsep}}{{3.4pt}}
\begin{{tabular}}{{llrrrl>{{ \raggedright\arraybackslash }}p{{4.3cm}}}}
\toprule
Body & Product ($R_0$, km) & $m/A$ & $h_K$ (km) & $Kn_\infty$ & Screen & Uncertainty / Sensitivity Status \\
\midrule
Titan & HASI V1.1 ($2{{,}}574.73$) & 100 & {ti['Macro']['crossing_linear_km']:.2f} & $4.0\times 10^{{-4}}$ & Pass & No entry $\sigma_h$; $\pm 10\%\,\rho$: $344.27\text{{--}}355.25$ \\
Titan & HASI V1.1 ($2{{,}}574.73$) & 5 & {ti['Micro']['crossing_linear_km']:.2f} & $0.109$ & Rarefied & No entry $\sigma_h$; $\pm 10\%\,\rho$: $501.52\text{{--}}507.77$ \\
Mars & MPF EDL ($3{{,}}389.72$) & 100 & {ma['Macro']['crossing_above_landing_site_km']:.2f} & $3.4\times 10^{{-4}}$ & Pass & $\pm 3\sigma_\rho$ env.: $56.46\text{{--}}56.84$ (above LS) \\
Mars & MPF EDL ($3{{,}}389.72$) & 5 & {ma['Micro']['crossing_above_landing_site_km']:.2f} & $0.077$ & Rarefied & $\pm 3\sigma_\rho$ env.: $78.16\text{{--}}78.43$ (above LS) \\
Venus & PV Day ($6{{,}}052.00$) & 100 & {ve['day']['crossings']['Macro']['crossing_km']:.2f} & $6.7\times 10^{{-4}}$ & Pass & No tabular $\sigma_\rho$ in PDS4 entry file \\
Venus & PV Day ($6{{,}}052.00$) & 5 & {ve['day']['crossings']['Micro']['crossing_km']:.2f} & $0.174$ & Rarefied & No tabular $\sigma_\rho$ in PDS4 entry file \\
Venus & PV Night ($6{{,}}052.00$) & 100 & {ve['night']['crossings']['Macro']['crossing_km']:.2f} & $6.3\times 10^{{-4}}$ & Pass & Night/North: $103.18\text{{--}}103.26\,\mathrm{{km}}$ \\
Venus & PV Night ($6{{,}}052.00$) & 5 & {ve['night']['crossings']['Micro']['crossing_km']:.2f} & $0.154$ & Rarefied & Night/North: $114.10\text{{--}}115.25\,\mathrm{{km}}$ \\
Venus & PV North ($6{{,}}052.00$) & 100 & {ve['north']['crossings']['Macro']['crossing_km']:.2f} & $6.6\times 10^{{-4}}$ & Pass & High-latitude entry ($59.3^\circ\,\mathrm{{N}}$) \\
Venus & PV North ($6{{,}}052.00$) & 5 & {ve['north']['crossings']['Micro']['crossing_km']:.2f} & $0.162$ & Rarefied & High-latitude entry ($59.3^\circ\,\mathrm{{N}}$) \\
Pluto & REX entry ($1{{,}}187.40$) & 100 & \multicolumn{{2}}{{c}}{{No root in $[1, 115]$}} & -- & $\rho(1\,\mathrm{{km}}) = 1.05\times 10^{{-4}} < \rho_K$ \\
Pluto & REX entry ($1{{,}}187.40$) & 5 & {pl['Micro']['crossing_z_km']:.2f} & $0.040$ & Rarefied & $\pm 1\sigma_n$: $71.39\text{{--}}84.64$; $r_K = 1{{,}}265.2\,\mathrm{{km}}$ \\
Mercury & Exosphere ($2{{,}}439.70$) & 100, 5 & \multicolumn{{2}}{{c}}{{No crossing}} & Collisionless & $\rho_0 \sim 10^{{-15}} \ll \rho_K(0)\,\mathrm{{kg/m^3}}$ \\
\bottomrule
\end{{tabular}}
\end{{table}}
"""
    (OUT_DIR / "tab2_primary_screens.tex").write_text(t2, encoding="utf-8")


if __name__ == "__main__":
    make_fig1_earth()
    make_fig2_planetary_screens()
    make_fig3_extensions()
    make_tables()
    print("Generated all Paper 1 v1.0 figures and tables cleanly.")
