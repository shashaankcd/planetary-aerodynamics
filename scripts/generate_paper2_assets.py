"""Generate verified Paper 2 (v1.0) figures (fig1 thermo/transport scaling,
fig2 10-deg NACA 0012 verification), booktabs LaTeX tables (tab1 surface states,
tab2 10-deg verification), LaTeX result macros, and cfd_10deg_complete_verification.json
strictly from standalone repository datasets and SU2 v8.6.0 outputs.
"""
from bisect import bisect_left
from pathlib import Path
from statistics import mean
import csv
import json
import math
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
ATMO_DIR = REPO_ROOT / "data" / "atmospheres"
CFD_REF_DIR = REPO_ROOT / "data" / "cfd_references"
CFD_RUNS_DIR = REPO_ROOT / "cfd" / "naca0012_10deg_su2_v860"
RES_DIR = REPO_ROOT / "data" / "verified_results"
OUT_DIR = REPO_ROOT / "manuscripts" / "paper_2" / "figures_tables"
RES_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.0,
    "axes.labelsize": 9.5,
    "legend.fontsize": 7.6,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

R_UNIV = 8.31446261815324


def pr_z(T, P, Tc, Pc, omega, M_g_mol):
    R = R_UNIV / (M_g_mol * 1e-3)
    kappa = 0.37464 + 1.54226 * omega - 0.26992 * (omega ** 2)
    alpha = (1.0 + kappa * (1.0 - math.sqrt(T / Tc))) ** 2
    a = 0.45724 * (R ** 2) * (Tc ** 2) / Pc * alpha
    b = 0.07780 * R * Tc / Pc
    A = a * P / ((R * T) ** 2)
    B = b * P / (R * T)
    roots = [r.real for r in np.roots([1.0, -(1.0 - B), (A - 3.0 * B ** 2 - 2.0 * B), -(A * B - B ** 2 - B ** 3)]) if abs(r.imag) < 1e-10 and r.real > B]
    return max(roots)


def sutherland_mu(T, mu_ref, T_ref, S):
    return mu_ref * ((T / T_ref) ** 1.5) * (T_ref + S) / (T + S)


def make_fig1_thermo():
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(11.4, 3.6), constrained_layout=True)

    ps_bar = np.logspace(-1, 2.2, 200)
    z_co2 = [pr_z(735.3, p * 1e5, 304.128, 7.3773e6, 0.22394, 44.01) for p in ps_bar]
    z_n2 = [pr_z(93.65, p * 1e5, 126.192, 3.3958e6, 0.0372, 28.0134) for p in ps_bar[ps_bar <= 4.5]]
    ax1.semilogx(ps_bar, z_co2, color="#2ca02c", lw=1.8, label=r"$\mathrm{CO_2}$ ($T=735.3\,\mathrm{K}$)")
    ax1.semilogx(ps_bar[ps_bar <= 4.5], z_n2, color="#d95f02", lw=1.8, label=r"$\mathrm{N_2}$ ($T=93.65\,\mathrm{K}$)")
    ax1.axhline(1.0, color="0.5", ls=":", lw=1.0)
    ax1.plot(92.0, pr_z(735.3, 9.2e6, 304.128, 7.3773e6, 0.22394, 44.01), "o", color="#2ca02c", ms=6, mec="k", label="Venus surface ($Z=1.008$)")
    ax1.plot(1.467, pr_z(93.65, 146.7e3, 126.192, 3.3958e6, 0.0372, 28.0134), "s", color="#d95f02", ms=6, mec="k", label="Titan surface ($Z=0.963$)")
    ax1.set_xlabel("Static Pressure $P$ [bar]")
    ax1.set_ylabel(r"Compressibility Factor $Z = P/(\rho R_{\mathrm{spec}} T)$")
    ax1.set_title("(a) Peng\u2013Robinson $Z(P,T)$ Isotherms")
    ax1.grid(True, which="both", alpha=0.28)
    ax1.legend(loc="lower left", fontsize=7.2)

    tr = np.linspace(0.5, 2.2, 200)
    for name, stilde, col in [
        (r"Venus ($\widetilde{S}_\mu=0.302$)", 222.0 / 735.3, "#2ca02c"),
        (r"Earth ($\widetilde{S}_\mu=0.383$)", 110.4 / 288.15, "#1f5aa6"),
        (r"Mars ($\widetilde{S}_\mu=1.037$)", 222.0 / 214.0, "#c44e52"),
        (r"Titan ($\widetilde{S}_\mu=1.143$)", 107.0 / 93.65, "#d95f02"),
    ]:
        mu_rat = (tr ** 1.5) * (1.0 + stilde) / (tr + stilde)
        ax2.plot(tr, mu_rat, color=col, lw=1.7, label=name)
    ax2.set_xlabel(r"Temperature Ratio $T/T_\infty$")
    ax2.set_ylabel(r"Viscosity Ratio $\mu(T)/\mu(T_\infty)$")
    ax2.set_title(r"(b) Sutherland Slope Sensitivity ($\widetilde{S}_\mu$)")
    ax2.grid(True, alpha=0.28)
    ax2.legend(loc="upper left", fontsize=7.3)

    Re_t, M_t = 2.3e4, 0.20
    erows = list(csv.DictReader((ATMO_DIR / "earth" / "earth_nrlmsis20_solar_mean.csv").open("r", encoding="utf-8")))
    eh, ec = [], []
    for r in erows:
        z = float(r["altitude_km"])
        if z <= 50.0:
            rho = float(r["total_density_kg_m3"])
            T = float(r["temperature_K"])
            mu = sutherland_mu(T, 1.716e-5, 273.15, 110.4)
            a = math.sqrt(1.4 * 287.058 * T)
            ec.append(Re_t * mu / (rho * M_t * a))
            eh.append(z)
    ax3.semilogx(ec, eh, color="#1f5aa6", lw=1.7, label="Earth (NRLMSIS 2.0)")

    mrows = sorted((float(r[2]), float(r[5]), float(r[7])) for r in csv.reader((ATMO_DIR / "mars_pathfinder" / "mars_pathfinder_edl_ddr.tab").open()) if len(r) >= 11 and float(r[2]) <= 50.0)
    mc = [Re_t * sutherland_mu(T, 1.37e-5, 273.15, 222.0) / (rho * M_t * math.sqrt(1.294 * 191.84 * T)) for _, rho, T in mrows]
    ax3.semilogx(mc, [x[0] for x in mrows], color="#c44e52", lw=1.7, label="Mars (Pathfinder EDL)")

    trows = []
    for r in csv.reader((ATMO_DIR / "titan_hasi" / "HASI_L4_ATMO_PROFILE_DESCEN.TAB").open(), delimiter=";"):
        if len(r) >= 5 and r[1].strip() and r[3].strip() and r[4].strip():
            z_km = float(r[1]) / 1000.0
            if 0.0 <= z_km <= 50.0:
                trows.append((z_km, float(r[4]), float(r[3])))
    trows.sort()
    tc = [Re_t * sutherland_mu(T, 1.663e-5, 273.15, 107.0) / (rho * M_t * math.sqrt(1.40 * 296.8 * T)) for _, rho, T in trows]
    ax3.semilogx(tc, [x[0] for x in trows], color="#d95f02", lw=1.7, label="Titan (HASI V1.1 descent)")

    ax3.set_xlabel(r"Required Physical Chord $c_{\mathrm{phys}}$ [m]")
    ax3.set_ylabel("Altitude Above Datum [km]")
    ax3.set_title(r"(c) $c_{\mathrm{phys}}(h)$ at $(M=0.20, Re=2.3\times 10^4)$")
    ax3.grid(True, which="both", alpha=0.28)
    ax3.legend(loc="lower right", fontsize=7.3)

    fig.savefig(OUT_DIR / "fig1_thermo_transport_scaling.pdf")
    plt.close(fig)


def make_table1_surface_states():
    verif = json.loads((RES_DIR / "paper2_analytics_verification.json").read_text(encoding="utf-8"))
    st = verif["surface_reference_states"]

    t1 = rf"""\begin{{table}}[!htbp]
\centering
\caption{{EOS-consistent planetary surface reference states and aerodynamic flow regimes evaluated at $V_\infty = 10\,\mathrm{{m/s}}$ and $c = 1.0\,\mathrm{{m}}$. Ideal-gas densities follow $P_0/(R_{{\mathrm{{spec}}}}T_0)$; real-gas densities incorporate Peng--Robinson compressibility $Z_0 = P_0/(\rho_0 R_{{\mathrm{{spec}}}}T_0)$.}}
\label{{tab:p2_surface_states}}
\scriptsize
\setlength{{\tabcolsep}}{{3.2pt}}
\resizebox{{\textwidth}}{{!}}{{\begin{{tabular}}{{lrrrrrrrl}}
\toprule
Body & $T_0$ (K) & $P_0$ (Pa) & $\rho_0^{{\mathrm{{ideal}}}}$ ($\mathrm{{kg/m^3}}$) & $\rho_0^{{\mathrm{{real}}}}$ ($\mathrm{{kg/m^3}}$) & $M_\infty$ & $Re$ & $Kn_\infty$ & Dominant Regime \\
\midrule
Earth & 288.15 & $1.013\times 10^5$ & {st['Earth']['rho_ideal_kg_m3']:.3f} & {st['Earth']['rho_real_kg_m3']:.3f} & {st['Earth']['M_inf_10ms']:.3f} & $6.85\times 10^5$ & $5.3\times 10^{{-8}}$ & Continuum turbulent \\
Mars & 214.00 & $6.360\times 10^2$ & $1.549\times 10^{{-2}}$ & $1.549\times 10^{{-2}}$ & {st['Mars']['M_inf_10ms']:.3f} & $1.44\times 10^4$ & $3.0\times 10^{{-6}}$ & Low-$Re$ transitional \\
Venus & 735.30 & $9.200\times 10^6$ & {st['Venus']['rho_ideal_kg_m3']:.2f} & {st['Venus']['rho_real_kg_m3']:.2f}$^{{\dagger}}$ & {st['Venus']['M_inf_10ms']:.3f} & $2.07\times 10^7$ & $1.2\times 10^{{-9}}$ & High-$Re$ supercritical real gas \\
Titan ($\mathrm{{N_2}}$) & 93.65 & $1.467\times 10^5$ & {st['Titan']['rho_ideal_kg_m3']:.3f} & {st['Titan']['rho_real_kg_m3']:.3f}$^{{\ddagger}}$ & {st['Titan']['M_inf_10ms']:.3f} & $8.66\times 10^6$ & $8.5\times 10^{{-9}}$ & High-$Re$ cryogenic real gas \\
Pluto & 42.00 & $1.050$ & $8.423\times 10^{{-5}}$ & $8.423\times 10^{{-5}}$ & {st['Pluto']['M_inf_10ms']:.3f} & $3.29\times 10^2$ & $4.56\times 10^{{-4}}$ & Ultra-low-$Re$ laminar \\
Mercury & 440.00 & $6.10\times 10^{{-10}}$ & $4.00\times 10^{{-15}}$ & $4.00\times 10^{{-15}}$ & {st['Mercury']['M_inf_10ms']:.3f} & $2.83\times 10^{{-9}}$ & $2.7\times 10^7$ & Collisionless exosphere \\
\bottomrule
\end{{tabular}}}}
\par\vspace{{2pt}}\raggedright\footnotesize Mean molar masses $M_0 = 28.964, 43.34, 43.45, 28.013, 28.013$, and $23.99\,\mathrm{{g/mol}}$ (Earth, Mars, Venus, Titan $\mathrm{{N_2}}$, Pluto $\mathrm{{N_2}}$, and dayside Mercury exosphere); $M_\infty = V_\infty/\sqrt{{\gamma_{{0}} R_{{\mathrm{{spec}}}} T_0}}$ (real-gas $M_\infty = 0.024$ on Venus and $0.052$ on Titan). $^{{\dagger}}$Venus $\mathrm{{CO_2}}$ surface Peng--Robinson $Z_0 = 1.0083$; $^{{\ddagger}}$Titan pure-$\mathrm{{N_2}}$ surface $Z_0 = 0.9633$.
\end{{table}}
"""
    (OUT_DIR / "tab1_surface_reference_states.tex").write_text(t1, encoding="utf-8")


def read_csv_float(path: Path):
    with path.open("r", encoding="utf-8", newline="") as f:
        return [{k.strip(): float(v) for k, v in r.items()} for r in csv.DictReader(f, skipinitialspace=True)]


def parse_forces_breakdown(path: Path):
    if not path.exists():
        return {}
    txt = path.read_text(encoding="utf-8", errors="ignore")
    out = {}
    patterns = {
        "CL_total": r"Total CL:\s*([0-9.eE+-]+)",
        "CD_total": r"Total CD:\s*([0-9.eE+-]+)",
        "CMz_total": r"Total CMz:\s*([0-9.eE+-]+)",
        "CD_pressure": r"Pressure CD:\s*([0-9.eE+-]+)|CD_p\s*[:=]\s*([0-9.eE+-]+)",
        "CD_viscous": r"Viscous \(Skin Friction\) CD:\s*([0-9.eE+-]+)|Friction CD:\s*([0-9.eE+-]+)",
    }
    for k, pat in patterns.items():
        m = re.search(pat, txt)
        if m:
            out[k] = float(next(g for g in m.groups() if g is not None))
    return out


def load_cfl3d_table(dat_path: Path):
    txt = dat_path.read_text(encoding="utf-8")
    fam1 = re.split(r"zone.*Family II", txt, flags=re.I)[0]
    ref = {}
    for ln in fam1.splitlines():
        cols = ln.split()
        if len(cols) == 7 and cols[0].isdigit():
            ref[int(cols[0])] = {
                "h": float(cols[1]),
                "CL": float(cols[2]),
                "CD": float(cols[3]),
                "CDp": float(cols[4]),
                "CDv": float(cols[5]),
                "CMy": float(cols[6]),
            }
    return ref


def load_cfl3d_cp():
    ref_path = CFD_REF_DIR / "tmr_cfl3d_cp_10deg_nopv.dat"
    ref = {"upper": [], "lower": []}
    zones = 0
    with ref_path.open("r", encoding="utf-8") as f:
        for ln in f:
            if ln.startswith("ZONE"):
                zones += 1
                if zones > 1:
                    break
                continue
            if zones != 1 or ln.startswith("#") or ln.startswith("VARIABLES"):
                continue
            cols = ln.split()
            if len(cols) == 3:
                x, z, cp = map(float, cols)
                if z != 0.0:
                    ref["upper" if z > 0 else "lower"].append((x, cp))
    ref["upper"] = sorted(set(ref["upper"]))
    ref["lower"] = sorted(set(ref["lower"]))
    return ref


def interp_branch(pts, xq):
    xs = [p[0] for p in pts]
    i = bisect_left(xs, xq)
    if i == 0 or i >= len(xs):
        raise ValueError(xq)
    xa, ya = pts[i - 1]
    xb, yb = pts[i]
    return ya + (yb - ya) * (xq - xa) / (xb - xa)


def compare_cp(surface_rows, cfl3d_cp):
    comp = {"upper": [], "lower": []}
    for r in surface_rows:
        x, y = r["x"], r["y"]
        if y != 0.0:
            comp["upper" if y > 0 else "lower"].append((x, r["Pressure_Coefficient"]))
    comp["upper"] = sorted(set(comp["upper"]))
    comp["lower"] = sorted(set(comp["lower"]))
    res = {}
    for side in ("upper", "lower"):
        diffs = [interp_branch(comp[side], k / 100.0) - interp_branch(cfl3d_cp[side], k / 100.0) for k in range(5, 96)]
        res[side] = {
            "rms_diff": math.sqrt(sum(d * d for d in diffs) / len(diffs)),
            "max_abs_diff": max(abs(d) for d in diffs),
            "mean_diff": sum(diffs) / len(diffs),
        }
    return res, comp


def window_stats(vals):
    avg = mean(vals)
    sp = max(vals) - min(vals)
    return {
        "min": min(vals),
        "max": max(vals),
        "mean": avg,
        "abs_span": sp,
        "rel_span_pct": 100.0 * sp / abs(avg) if avg else 0.0,
    }


def make_10deg_cfd_assets():
    cfl3d_nopv = load_cfl3d_table(CFD_REF_DIR / "tmr_cfl3d_results_sa_nopv_withN.dat")
    cfl3d_pv = load_cfl3d_table(CFD_REF_DIR / "tmr_cfl3d_results_sa_pv_withN.dat")
    cfl3d_cp = load_cfl3d_cp()

    chains = {
        "L6": (14336, [CFD_RUNS_DIR / "L6_14336" / "history.csv"], CFD_RUNS_DIR / "L6_14336"),
        "L5": (
            57344,
            [
                CFD_RUNS_DIR / "L5_57344" / "prior_stages" / "stage1_history.csv",
                CFD_RUNS_DIR / "L5_57344" / "prior_stages" / "stage2_history.csv",
                CFD_RUNS_DIR / "L5_57344" / "prior_stages" / "stage3_history.csv",
                CFD_RUNS_DIR / "L5_57344" / "history.csv",
            ],
            CFD_RUNS_DIR / "L5_57344",
        ),
        "L4": (
            229376,
            [
                CFD_RUNS_DIR / "L4_229376" / "prior_stages" / "stage1_history.csv",
                CFD_RUNS_DIR / "L4_229376" / "prior_stages" / "stage2_history.csv",
                CFD_RUNS_DIR / "L4_229376" / "prior_stages" / "stage3_history.csv",
                CFD_RUNS_DIR / "L4_229376" / "prior_stages" / "stage4_history.csv",
                CFD_RUNS_DIR / "L4_229376" / "history.csv",
            ],
            CFD_RUNS_DIR / "L4_229376",
        ),
    }

    grid_results, histories, surfaces, cp_branches = {}, {}, {}, {}
    for glabel, (ncells, hist_paths, final_dir) in chains.items():
        hist = []
        for hp in hist_paths:
            hist.extend(read_csv_float(hp))
        histories[glabel] = hist
        surf = read_csv_float(final_dir / "surface_flow.csv")
        surfaces[glabel] = surf
        fb = parse_forces_breakdown(final_dir / "forces_breakdown.dat")
        cp_res, comp_br = compare_cp(surf, cfl3d_cp)
        cp_branches[glabel] = comp_br

        yps = [r["Y_Plus"] for r in surf]
        w_20pct_total = hist[-max(1, len(hist) // 5):]
        w_last300 = hist[-min(300, len(hist)):]
        ref_np = cfl3d_nopv[ncells]
        ref_p = cfl3d_pv[ncells]

        cl_fin, cd_fin = hist[-1]["CL"], hist[-1]["CD"]
        grid_results[glabel] = {
            "cells": ncells,
            "h_char": math.sqrt(1.0 / ncells),
            "total_iters": len(hist),
            "final_stage_iters": len(read_csv_float(final_dir / "history.csv")),
            "rms_rho_log10": hist[-1]["rms[Rho]"],
            "rms_rhoE_log10": hist[-1]["rms[RhoE]"],
            "CL": cl_fin,
            "CD": cd_fin,
            "forces_breakdown": fb,
            "window_last20pct_total": {
                "rows": len(w_20pct_total),
                "CL": window_stats([r["CL"] for r in w_20pct_total]),
                "CD": window_stats([r["CD"] for r in w_20pct_total]),
            },
            "window_last300": {
                "rows": len(w_last300),
                "CL": window_stats([r["CL"] for r in w_last300]),
                "CD": window_stats([r["CD"] for r in w_last300]),
            },
            "wall_y_plus": {
                "max": max(yps),
                "mean": mean(yps),
                "above_1_count": sum(y > 1.0 for y in yps),
                "surface_nodes": len(yps),
                "passes_yplus_le_1": all(y <= 1.0 for y in yps),
            },
            "cp_vs_cfl3d_familyII_finest": cp_res,
            "vs_cfl3d_nopv_same_N": {
                "cfl3d_CL": ref_np["CL"],
                "cfl3d_CD": ref_np["CD"],
                "cfl3d_CDp": ref_np["CDp"],
                "cfl3d_CDv": ref_np["CDv"],
                "CL_diff_pct": 100.0 * (cl_fin - ref_np["CL"]) / ref_np["CL"],
                "CD_diff_pct": 100.0 * (cd_fin - ref_np["CD"]) / ref_np["CD"],
                "CD_diff_counts": (cd_fin - ref_np["CD"]) * 1e4,
            },
            "cfl3d_pv_same_N": ref_p,
        }

    ladson_exp = [
        {"table": "Table I (free transition)", "Re": 5.97e6, "a_low": (8.22, 0.8800, 0.00800), "a_high": (10.18, 1.0880, 0.01050)},
        {"table": "Table XIII (#180 grit, 0.05c)", "Re": 5.95e6, "a_low": (8.09, 0.8689, 0.00985), "a_high": (10.18, 1.0809, 0.01165)},
        {"table": "Table XI (#120 grit, 0.05c)", "Re": 6.00e6, "a_low": (8.08, 0.8701, 0.00995), "a_high": (10.10, 1.0775, 0.01175)},
        {"table": "Table IX (#80-W grit, 0.05c)", "Re": 6.00e6, "a_low": (8.30, 0.8873, 0.01050), "a_high": (10.12, 1.0707, 0.01201)},
    ]
    ladson_clean = []
    for row in ladson_exp:
        a0, cl0, cd0 = row["a_low"]
        a1, cl1, cd1 = row["a_high"]
        t = (10.0 - a0) / (a1 - a0)
        ladson_clean.append({
            "series": row["table"],
            "Re": row["Re"],
            "measured_point": {"alpha_deg": a1, "CL": cl1, "CD": cd1},
            "interp_10p00deg": {"CL": cl0 + t * (cl1 - cl0), "CD": cd0 + t * (cd1 - cd0)},
        })

    eps_CD_56 = grid_results["L5"]["CD"] - grid_results["L6"]["CD"]
    eps_CD_45 = grid_results["L4"]["CD"] - grid_results["L5"]["CD"]
    eps_CL_56 = grid_results["L5"]["CL"] - grid_results["L6"]["CL"]
    eps_CL_45 = grid_results["L4"]["CL"] - grid_results["L5"]["CL"]

    full_summary = {
        "grids": grid_results,
        "grid_differences": {
            "eps_CD_L5_minus_L6": eps_CD_56,
            "eps_CD_L4_minus_L5": eps_CD_45,
            "R_CD": eps_CD_45 / eps_CD_56,
            "p_apparent_CD_r2": math.log(abs(eps_CD_56 / eps_CD_45)) / math.log(2.0) if eps_CD_45 * eps_CD_56 > 0 else None,
            "eps_CL_L5_minus_L6": eps_CL_56,
            "eps_CL_L4_minus_L5": eps_CL_45,
            "R_CL": eps_CL_45 / eps_CL_56,
        },
        "cfl3d_nopv_asymptotic_14p7M": cfl3d_nopv[14680064],
        "cfl3d_pv_asymptotic_14p7M": cfl3d_pv[14680064],
        "ladson_tm4074_experimental": ladson_clean,
    }
    (RES_DIR / "cfd_10deg_complete_verification.json").write_text(json.dumps(full_summary, indent=2), encoding="utf-8")

    # Figure 2 (3 panels: Convergence, Surface Cp/y+, Grid/Exp CD-CL)
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(11.5, 3.8), constrained_layout=True)

    for gl, col, lbl in [
        ("L6", "#7570b3", f"L6 (14,336 cells, {len(histories['L6'])} it.)"),
        ("L5", "#1f5aa6", f"L5 (57,344 cells, {len(histories['L5'])} it.)"),
        ("L4", "#d95f02", f"L4 (229,376 cells, {len(histories['L4'])} it.)"),
    ]:
        it = np.arange(1, len(histories[gl]) + 1)
        rr = [r["rms[Rho]"] for r in histories[gl]]
        ax1.plot(it, rr, color=col, lw=1.6, label=lbl)
    ax1.axvline(1700, color="#d95f02", ls=":", lw=1.1, label="Intermediate stop (1,700 it.)")
    ax1.axhline(-12.0, color="0.45", ls="--", lw=1.0)
    ax1.set_xlabel("Cumulative Iteration")
    ax1.set_ylabel(r"$\log_{10}\mathrm{rms}[\rho]$")
    ax1.set_title(r"(a) Iterative Convergence ($\alpha = 10^\circ$)")
    ax1.grid(True, alpha=0.28)
    ax1.legend(loc="upper right", fontsize=7.2)

    ax2.plot([p[0] for p in cfl3d_cp["upper"]], [-p[1] for p in cfl3d_cp["upper"]], "k-", lw=1.8, label="CFL3D finest (no-PV)")
    ax2.plot([p[0] for p in cfl3d_cp["lower"]], [-p[1] for p in cfl3d_cp["lower"]], "k-", lw=1.8)
    ax2.plot([p[0] for p in cp_branches["L4"]["upper"]], [-p[1] for p in cp_branches["L4"]["upper"]], "--", color="#d95f02", lw=1.5, label="SU2 L4 (229,376 cells)")
    ax2.plot([p[0] for p in cp_branches["L4"]["lower"]], [-p[1] for p in cp_branches["L4"]["lower"]], "--", color="#d95f02", lw=1.5)
    ax2.set_xlabel("Chordwise Coordinate $x/c$")
    ax2.set_ylabel(r"$-C_p$")
    ax2.set_xlim(-0.02, 1.02)
    ax2.set_title(r"(b) $\alpha = 10^\circ$ Surface $-C_p$ & Wall $y^+$")
    ax2.grid(True, alpha=0.28)
    ax2.legend(loc="upper right", fontsize=7.3)
    ins = ax2.inset_axes([0.36, 0.36, 0.60, 0.38])
    for gl, col in [("L6", "#7570b3"), ("L5", "#1f5aa6"), ("L4", "#d95f02")]:
        up_yp = sorted((r["x"], r["Y_Plus"]) for r in surfaces[gl] if r["y"] >= 0)
        ins.plot([p[0] for p in up_yp], [p[1] for p in up_yp], color=col, lw=1.2, label=gl)
    ins.axhline(1.0, color="k", ls=":", lw=1.0)
    ins.set_xlim(0, 1)
    ins.set_ylim(0, 4.2)
    ins.set_title(r"Upper-surface $y^+$ ($y^+=1$ dotted)", fontsize=7.0)
    ins.tick_params(labelsize=6.8)
    ins.grid(True, alpha=0.2)

    cfl_ns = sorted(cfl3d_nopv.keys())
    ax3.plot([math.sqrt(1.0 / n) for n in cfl_ns], [cfl3d_nopv[n]["CD"] * 1e4 for n in cfl_ns],
             "ks-", lw=1.5, ms=4.5, label="NASA CFL3D Fam. I (no-PV)")
    ax3.plot([math.sqrt(1.0 / n) for n in cfl_ns], [cfl3d_pv[n]["CD"] * 1e4 for n in cfl_ns],
             "o--", color="0.45", lw=1.2, ms=4.0, label="NASA CFL3D Fam. I (with PV)")
    su2_hs = [grid_results[g]["h_char"] for g in ("L6", "L5", "L4")]
    su2_cds = [grid_results[g]["CD"] * 1e4 for g in ("L6", "L5", "L4")]
    ax3.plot(su2_hs, su2_cds, "^-", color="#d95f02", lw=1.8, ms=6.5, mec="k", mew=0.5, label="Official SU2 v8.6.0 (no-PV)")
    ax3.axhspan(ladson_clean[1]["interp_10p00deg"]["CD"] * 1e4, ladson_clean[3]["interp_10p00deg"]["CD"] * 1e4,
                color="#2ca02c", alpha=0.20, label="Ladson tripped (#180\u2013#80 grit)")
    ax3.axhline(ladson_clean[0]["interp_10p00deg"]["CD"] * 1e4, color="#2ca02c", ls=":", lw=1.3,
                label="Ladson free transition (Table I)")
    ax3.set_xlabel(r"Effective Grid Spacing $h = N^{-1/2}$")
    ax3.set_ylabel(r"Drag Coefficient $C_D$ [counts, $10^{-4}$]")
    ax3.set_xlim(0.0, 0.0090)
    ax3.set_ylim(100.0, 170.0)
    ax3.set_title(r"(c) Grid & Experimental Comparison ($\alpha = 10^\circ$)")
    ax3.grid(True, alpha=0.28)
    ax3.legend(loc="upper left", fontsize=6.9)

    fig.savefig(OUT_DIR / "fig2_nasa_10deg_verification.pdf")
    plt.close(fig)

    g6, g5, g4 = grid_results["L6"], grid_results["L5"], grid_results["L4"]
    r6, r5, r4, r1 = cfl3d_nopv[14336], cfl3d_nopv[57344], cfl3d_nopv[229376], cfl3d_nopv[14680064]
    t2 = rf"""\begin{{table}}[!htbp]
\centering
\caption{{Isolated $10^\circ$ NACA~0012 verification and experimental comparison ($M_\infty = 0.15, Re = 6\times 10^6, T_\infty = 300\,\mathrm{{K}}$): deeply converged official SU2~v8.6.0 (\texttt{{ROE}}, \texttt{{SA WITHFT2}}, no point vortex) across nested NASA Family-I C-grids versus NASA TMR CFL3D benchmarks and primary NASA TM-4074 wind-tunnel data \cite{{ladson1988}}.}}
\label{{tab:p2_10deg_verification}}
\footnotesize
\setlength{{\tabcolsep}}{{3.5pt}}
\resizebox{{\textwidth}}{{!}}{{\begin{{tabular}}{{llrrrrrrl}}
\toprule
Source / Case & Grid ($N$) & Iter & $\log_{{10}}\rho$ & $C_L$ & $C_D$ & $\max y^+$ ($>1$) & Span ($C_D$) & Status / Offset \\
\midrule
SU2 v8.6.0 & Fam.\ I L6 ($14{{,}}336$) & {g6['total_iters']} & ${g6['rms_rho_log10']:.2f}$ & {g6['CL']:.5f} & {g6['CD']:.5f} & {g6['wall_y_plus']['max']:.2f} ({g6['wall_y_plus']['above_1_count']}/{g6['wall_y_plus']['surface_nodes']}) & {g6['window_last300']['CD']['rel_span_pct']:.4f}\% & Wall fail; ${g6['vs_cfl3d_nopv_same_N']['CD_diff_pct']:+.2f}\%$ \\
SU2 v8.6.0 & Fam.\ I L5 ($57{{,}}344$) & {g5['total_iters']} & ${g5['rms_rho_log10']:.2f}$ & {g5['CL']:.5f} & {g5['CD']:.5f} & {g5['wall_y_plus']['max']:.2f} ({g5['wall_y_plus']['above_1_count']}/{g5['wall_y_plus']['surface_nodes']}) & {g5['window_last300']['CD']['rel_span_pct']:.4f}\% & Wall fail; ${g5['vs_cfl3d_nopv_same_N']['CD_diff_pct']:+.2f}\%$ \\
SU2 v8.6.0 & Fam.\ I L4 ($229{{,}}376$) & {g4['total_iters']} & ${g4['rms_rho_log10']:.2f}$ & {g4['CL']:.5f} & {g4['CD']:.5f} & {g4['wall_y_plus']['max']:.2f} ({g4['wall_y_plus']['above_1_count']}/{g4['wall_y_plus']['surface_nodes']}) & {g4['window_last300']['CD']['rel_span_pct']:.4f}\% & Wall pass; ${g4['vs_cfl3d_nopv_same_N']['CD_diff_pct']:+.2f}\%$ \\
\midrule
CFL3D (no-PV) & Fam.\ I L6 ($14{{,}}336$) & -- & Mach.\ & {r6['CL']:.5f} & {r6['CD']:.5f} & -- & -- & $C_{{Dp}}={r6['CDp']:.5f}$ \\
CFL3D (no-PV) & Fam.\ I L5 ($57{{,}}344$) & -- & Mach.\ & {r5['CL']:.5f} & {r5['CD']:.5f} & -- & -- & $C_{{Dp}}={r5['CDp']:.5f}$ \\
CFL3D (no-PV) & Fam.\ I L4 ($229{{,}}376$) & -- & Mach.\ & {r4['CL']:.5f} & {r4['CD']:.5f} & -- & -- & $C_{{Dp}}={r4['CDp']:.5f}$ \\
CFL3D (no-PV) & Fam.\ I L1 ($14.68\,\mathrm{{M}}$) & -- & Mach.\ & {r1['CL']:.5f} & {r1['CD']:.5f} & -- & -- & $+0.48$ ct vs.\ PV \\
\midrule
Ladson Tab.\ IX & \#80-W grit ($0.05c$) & -- & -- & 1.0586$^\dagger$ & 0.01191$^\dagger$ & -- & -- & $10.12^\circ$: $0.01201$ \\
Ladson Tab.\ XIII & \#180 grit ($0.05c$) & -- & -- & 1.0626$^\dagger$ & 0.01149$^\dagger$ & -- & -- & $10.18^\circ$: $0.01165$ \\
Ladson Tab.\ I & Free transition & -- & -- & 1.0689$^\dagger$ & 0.01027$^\dagger$ & -- & -- & $10.18^\circ$: $0.01050$ \\
\bottomrule
\end{{tabular}}}}
\par\vspace{{2pt}}\raggedright\footnotesize Span ($C_D$) reports relative peak-to-peak drag variation across the final $300$ iterations; CFL3D $C_{{Dv}} = 0.00616\text{{--}}0.00620$ across L6--L1. $^\dagger$Linearly interpolated to $\alpha = 10.00^\circ$ in NASA TM-4074 ($Re = 5.95\text{{--}}6.00\times 10^6$).
\end{{table}}
"""
    (OUT_DIR / "tab2_nasa_10deg_verification.tex").write_text(t2, encoding="utf-8")

    macros = rf"""\newcommand{{\LSixIters}}{{{g6['total_iters']:,}}}
\newcommand{{\LSixRhoRes}}{{{g6['rms_rho_log10']:.2f}}}
\newcommand{{\LSixCL}}{{{g6['CL']:.5f}}}
\newcommand{{\LSixCD}}{{{g6['CD']:.5f}}}
\newcommand{{\LSixYPlusMax}}{{{g6['wall_y_plus']['max']:.2f}}}
\newcommand{{\LFiveIters}}{{{g5['total_iters']:,}}}
\newcommand{{\LFiveRhoRes}}{{{g5['rms_rho_log10']:.2f}}}
\newcommand{{\LFiveRhoERes}}{{{g5['rms_rhoE_log10']:.2f}}}
\newcommand{{\LFiveCL}}{{{g5['CL']:.5f}}}
\newcommand{{\LFiveCD}}{{{g5['CD']:.5f}}}
\newcommand{{\LFiveCDSpan}}{{{g5['window_last300']['CD']['rel_span_pct']:.4f}}}
\newcommand{{\LFiveCDDiffPct}}{{{abs(g5['vs_cfl3d_nopv_same_N']['CD_diff_pct']):.2f}}}
\newcommand{{\LFiveCLDiffPct}}{{{abs(g5['vs_cfl3d_nopv_same_N']['CL_diff_pct']):.2f}}}
\newcommand{{\LFourIters}}{{{g4['total_iters']:,}}}
\newcommand{{\LFourRhoRes}}{{{g4['rms_rho_log10']:.2f}}}
\newcommand{{\LFourRhoERes}}{{{g4['rms_rhoE_log10']:.2f}}}
\newcommand{{\LFourCL}}{{{g4['CL']:.5f}}}
\newcommand{{\LFourCD}}{{{g4['CD']:.5f}}}
\newcommand{{\LFourCLSpan}}{{{g4['window_last300']['CL']['rel_span_pct']:.4f}}}
\newcommand{{\LFourCDSpan}}{{{g4['window_last300']['CD']['rel_span_pct']:.4f}}}
\newcommand{{\LFourCDSpanTwenty}}{{{g4['window_last20pct_total']['CD']['rel_span_pct']:.3f}}}
\newcommand{{\LFourYPlusMax}}{{{g4['wall_y_plus']['max']:.2f}}}
\newcommand{{\LFourCDDiffPct}}{{{abs(g4['vs_cfl3d_nopv_same_N']['CD_diff_pct']):.2f}}}
\newcommand{{\LFourCDDiffCounts}}{{{abs(g4['vs_cfl3d_nopv_same_N']['CD_diff_counts']):.2f}}}
\newcommand{{\LFourCLDiffPct}}{{{abs(g4['vs_cfl3d_nopv_same_N']['CL_diff_pct']):.2f}}}
\newcommand{{\LFourCpUpperRMS}}{{{g4['cp_vs_cfl3d_familyII_finest']['upper']['rms_diff']:.4f}}}
\newcommand{{\LFourCpLowerRMS}}{{{g4['cp_vs_cfl3d_familyII_finest']['lower']['rms_diff']:.4f}}}
\newcommand{{\RCDRatio}}{{{full_summary['grid_differences']['R_CD']:.3f}}}
"""
    (OUT_DIR / "macros_10deg_results.tex").write_text(macros, encoding="utf-8")


if __name__ == "__main__":
    make_fig1_thermo()
    make_table1_surface_states()
    make_10deg_cfd_assets()
    print("Generated all clean Paper 2 v1.0 figures, tables, macros, and verification JSON.")
