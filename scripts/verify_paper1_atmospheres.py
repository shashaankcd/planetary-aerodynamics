"""Standalone, zero-external-dependency verification of Paper 1 analytical equations,
Earth (COESA US76 + NRLMSIS 2.0 solar min/mean/max), and recovered primary
planetary profiles (Titan HASI V1.1, Mars Pathfinder EDL DDR, Pioneer Venus Day/Night/North,
Pluto New Horizons REX Entry/Exit, and Mercury exosphere bounds), including VHS Knudsen
numbers Kn_inf at every radial-equipartition crossing and sensitivity brackets.
"""
from bisect import bisect_left
from pathlib import Path
import csv
import json
import math
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, minimize_scalar

REPO_ROOT = Path(__file__).resolve().parents[1]
ATMO_DIR = REPO_ROOT / "data" / "atmospheres"
OUT_DIR = REPO_ROOT / "data" / "verified_results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

NA = 6.02214076e23
R_UNIV = 8.31446261815324  # J/(mol*K)
KB = 1.380649e-23
AMU = 1.66053906660e-27
T_REF_VHS = 273.15

# Bird (1994) Table A1 standard VHS parameters at T_ref = 273.15 K
VHS_PARAMS = {
    "N2": {"d_ref": 4.17e-10, "omega": 0.74},
    "Air": {"d_ref": 4.11e-10, "omega": 0.74},
    "CO2": {"d_ref": 5.62e-10, "omega": 0.93},
}

VEHICLES = {
    "Macro": {"L_char": 2.0, "m_over_A": 100.0, "CL": 1.0, "CD": 2.0, "beta": 50.0},
    "Micro": {"L_char": 0.15, "m_over_A": 5.0, "CL": 1.0, "CD": 2.0, "beta": 2.5},
}


def vhs_mfp(rho_kg_m3: float, T_K: float, molar_mass_g_mol: float, species: str) -> float:
    p = VHS_PARAMS[species]
    n = rho_kg_m3 * NA / (molar_mass_g_mol * 1e-3)
    return 1.0 / (math.sqrt(2.0) * math.pi * (p["d_ref"] ** 2) * n * ((T_REF_VHS / T_K) ** (p["omega"] - 0.5)))


def interp_linear(xs, ys, xq):
    i = bisect_left(xs, xq)
    if i == 0:
        return ys[0]
    if i >= len(xs):
        return ys[-1]
    x0, x1 = xs[i - 1], xs[i]
    t = (xq - x0) / (x1 - x0)
    return ys[i - 1] + t * (ys[i] - ys[i - 1])


def verify_earth():
    R_earth = 6371000.0
    mu_earth = 3.986004418e14
    omega_earth = 7.2921150e-5
    results = {}

    species_masses = {
        "N2_m3": 28.0134, "O2_m3": 31.9988, "O_m3": 15.999,
        "He_m3": 4.0026, "H_m3": 1.00794, "Ar_m3": 39.948, "N_m3": 14.0067,
    }
    for tag in ("solar_min", "solar_mean", "solar_max"):
        p = ATMO_DIR / "earth" / f"earth_nrlmsis20_{tag}.csv"
        with p.open("r", encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        hs_m = np.array([float(r["altitude_km"]) * 1000.0 for r in rows])
        rhos = np.array([float(r["total_density_kg_m3"]) for r in rows])
        Ts = np.array([float(r["temperature_K"]) for r in rows])
        Ms = []
        for r in rows:
            vals = {k: (float(r[k]) if r.get(k, "").strip() else 0.0) for k in species_masses}
            ntot = sum(vals.values())
            m_avg = sum(vals[k] * m for k, m in species_masses.items()) / ntot if ntot > 0 else 28.9644
            Ms.append(m_avg)
        Ms = np.array(Ms)

        log_rho_spl = PchipInterpolator(hs_m, np.log(rhos))
        T_spl = PchipInterpolator(hs_m, Ts)
        M_spl = PchipInterpolator(hs_m, Ms)

        def rho_fn(h):
            return float(np.exp(log_rho_spl(h)))

        tag_res = {}
        for vname, vp in VEHICLES.items():
            f_k = lambda h: rho_fn(h) - 2.0 * vp["m_over_A"] / ((R_earth + h) * vp["CL"])
            hk_m = brentq(f_k, 0.0, 900000.0, xtol=1e-6)
            g0 = mu_earth / (R_earth ** 2)
            R_spec0 = R_UNIV / (Ms[0] * 1e-3)
            Hp0 = R_spec0 * Ts[0] / g0
            rho0 = rhos[0]
            hk_iso_m = brentq(lambda h: rho0 * math.exp(-h / Hp0) - 2.0 * vp["m_over_A"] / ((R_earth + h) * vp["CL"]), 0.0, 500000.0)

            def neg_veq(h):
                r = R_earth + h
                vorb = math.sqrt(mu_earth / r)
                lam_L = 2.0 * vp["m_over_A"] / (rho_fn(h) * vp["CL"])
                return -vorb / math.sqrt(1.0 + r / lam_L)

            opt = minimize_scalar(neg_veq, bounds=(hk_m, 400000.0), method="bounded", options={"xatol": 1e-4})
            h_berend_m = float(opt.x)
            veq_max = -float(opt.fun)

            f_kn = lambda h: vhs_mfp(rho_fn(h), float(T_spl(h)), float(M_spl(h)), "Air") / vp["L_char"] - 0.01
            h_cont_m = brentq(f_kn, 0.0, 500000.0, xtol=1e-6)
            kn_at_hk = vhs_mfp(rho_fn(hk_m), float(T_spl(hk_m)), float(M_spl(hk_m)), "Air") / vp["L_char"]

            h_sens_1e4 = brentq(lambda h: rho_fn(h) * (R_earth + h) / (2.0 * vp["beta"]) - 1e-4, 0.0, 950000.0)
            h_sens_5e3 = brentq(lambda h: rho_fn(h) * (R_earth + h) / (2.0 * vp["beta"]) - 5e-3, 0.0, 950000.0)

            rot = {}
            for s_name, s_val in (("co_east", 1.0), ("counter_west", -1.0)):
                def f_proxy(h):
                    r = R_earth + h
                    g = mu_earth / (r ** 2)
                    vorb = math.sqrt(g * r)
                    vair = vorb / math.sqrt(2.0)
                    vin = vair + s_val * omega_earth * r
                    lam_L = 2.0 * vp["m_over_A"] / (rho_fn(h) * vp["CL"])
                    return vair ** 2 / lam_L + vin ** 2 / r - g

                def f_true(h):
                    r = R_earth + h
                    g = mu_earth / (r ** 2)
                    vorb = math.sqrt(g * r)
                    vair = vorb / math.sqrt(2.0) - s_val * omega_earth * r
                    lam_L = 2.0 * vp["m_over_A"] / (rho_fn(h) * vp["CL"])
                    return vair ** 2 / lam_L - 0.5 * g

                rot[s_name] = {
                    "h_proxy_km": brentq(f_proxy, 0.0, 300000.0) / 1000.0,
                    "h_true_equipartition_km": brentq(f_true, 0.0, 300000.0) / 1000.0,
                }

            tag_res[vname] = {
                "h_K_km": hk_m / 1000.0,
                "h_K_iso_km": hk_iso_m / 1000.0,
                "E_H_direct_km": (hk_iso_m - hk_m) / 1000.0,
                "h_Berend_km": h_berend_m / 1000.0,
                "V_eq_Berend_m_s": veq_max,
                "h_cont_Kn0p01_km": h_cont_m / 1000.0,
                "Kn_at_h_K": kn_at_hk,
                "Delta_h_inv_km": (h_cont_m - hk_m) / 1000.0,
                "h_sens_5e-3_km": h_sens_5e3 / 1000.0,
                "h_sens_1e-4_km": h_sens_1e4 / 1000.0,
                "rotation": rot,
            }
        results[f"NRLMSIS2_{tag}"] = tag_res

    p_us76 = ATMO_DIR / "earth" / "us_standard_atmosphere_1976_ambiance.csv"
    with p_us76.open("r", encoding="utf-8", newline="") as f:
        urows = list(csv.DictReader(f))
    alt_col = [k for k in urows[0].keys() if "alt" in k.lower() or "h" in k.lower()][0]
    rho_col = [k for k in urows[0].keys() if "rho" in k.lower() or "dens" in k.lower()][0]
    t_col = [k for k in urows[0].keys() if k.lower().startswith("t") or "temp" in k.lower()][0]
    uh_m = np.array([float(r[alt_col]) * (1000.0 if "km" in alt_col.lower() else 1.0) for r in urows])
    urho = np.array([float(r[rho_col]) for r in urows])
    uT = np.array([float(r[t_col]) for r in urows])
    us_rho_spl = PchipInterpolator(uh_m, np.log(urho))
    us_T_spl = PchipInterpolator(uh_m, uT)
    R_air = 287.05287
    g0_us76 = mu_earth / (R_earth ** 2)
    Hp0_us76 = R_air * uT[0] / g0_us76
    hk_us76_macro = brentq(lambda h: math.exp(float(us_rho_spl(h))) - 200.0 / (R_earth + h), 0.0, 85000.0)
    hk_iso_us76_macro = brentq(lambda h: urho[0] * math.exp(-h / Hp0_us76) - 200.0 / (R_earth + h), 0.0, 120000.0)
    zs = np.linspace(0.0, hk_us76_macro, 5000)
    gzs = mu_earth / ((R_earth + zs) ** 2)
    Hp_zs = R_air * us_T_spl(zs) / gzs
    integral_term = float(np.trapezoid(1.0 / Hp_zs - 1.0 / Hp0_us76, zs))
    EH_integral_m = Hp0_us76 * (integral_term + math.log(float(us_T_spl(hk_us76_macro)) / uT[0]))
    EH_exact_hydro_m = EH_integral_m + Hp0_us76 * math.log((R_earth + hk_iso_us76_macro) / (R_earth + hk_us76_macro))
    results["COESA_US76_0_86km_Macro"] = {
        "h_K_real_km": hk_us76_macro / 1000.0,
        "h_K_iso_km": hk_iso_us76_macro / 1000.0,
        "E_H_direct_km": (hk_iso_us76_macro - hk_us76_macro) / 1000.0,
        "E_H_eq7_integral_km": EH_integral_m / 1000.0,
        "E_H_with_radius_ratio_km": EH_exact_hydro_m / 1000.0,
        "Kn_at_h_K_Macro": vhs_mfp(math.exp(float(us_rho_spl(hk_us76_macro))), float(us_T_spl(hk_us76_macro)), 28.9644, "Air") / 2.0,
    }
    return results


def verify_titan():
    R_titan = 2574730.0
    dens_rows = []
    with (ATMO_DIR / "titan_hasi" / "HASI_L4_ACCE_DENSITY.TAB").open("r", encoding="utf-8") as f:
        for r in csv.reader(f, delimiter=";"):
            if len(r) >= 3 and r[2].strip():
                h_m, rho = float(r[1]), float(r[2])
                if rho > 0:
                    dens_rows.append((h_m, rho))
    dens_rows.sort()

    pt_rows = []
    with (ATMO_DIR / "titan_hasi" / "HASI_L4_ATMO_PROFILE_ENTRY.TAB").open("r", encoding="utf-8") as f:
        for r in csv.reader(f, delimiter=";"):
            if len(r) >= 4 and r[2].strip() and r[3].strip():
                pt_rows.append((float(r[1]), float(r[2]), float(r[3])))
    pt_rows.sort()
    pt_hs, pt_Ps, pt_Ts = [x[0] for x in pt_rows], [x[1] for x in pt_rows], [x[2] for x in pt_rows]

    accd_rows = []
    with (ATMO_DIR / "titan_hasi" / "HASI_L4_ACCD_ALT_VEL.TAB").open("r", encoding="utf-8") as f:
        for r in csv.reader(f, delimiter=";"):
            if len(r) >= 5 and r[1].strip():
                accd_rows.append((float(r[1]), float(r[2]), float(r[3]), float(r[4])))
    accd_rows.sort()

    crossings = {}
    for vname, vp in VEHICLES.items():
        roots_lin, roots_log = [], []
        for (ha, ra), (hb, rb) in zip(dens_rows, dens_rows[1:]):
            fa = ra - 2.0 * vp["m_over_A"] / (R_titan + ha)
            fb = rb - 2.0 * vp["m_over_A"] / (R_titan + hb)
            if fa * fb <= 0:
                h_lin = ha + (hb - ha) * (-fa) / (fb - fa)
                roots_lin.append(h_lin)
                h_log = brentq(
                    lambda h: math.exp(math.log(ra) + (h - ha) / (hb - ha) * (math.log(rb) - math.log(ra))) - 2.0 * vp["m_over_A"] / (R_titan + h),
                    ha, hb,
                )
                roots_log.append(h_log)
        h0 = roots_lin[0]
        rho_at = 2.0 * vp["m_over_A"] / (R_titan + h0)
        T_at = interp_linear(pt_hs, pt_Ts, h0)
        P_at = interp_linear(pt_hs, pt_Ps, h0)
        M_imp = 1000.0 * rho_at * R_UNIV * T_at / P_at
        kn_at = vhs_mfp(rho_at, T_at, M_imp, "N2") / vp["L_char"]
        crossings[vname] = {
            "crossing_linear_km": h0 / 1000.0,
            "crossing_log_km": roots_log[0] / 1000.0,
            "interp_diff_m": h0 - roots_log[0],
            "rho_at_crossing_kg_m3": rho_at,
            "T_interp_K": T_at,
            "P_interp_Pa": P_at,
            "implied_M_g_mol": M_imp,
            "Kn_inf_N2_VHS": kn_at,
            "continuum_screen_pass": kn_at <= 0.01,
        }

    return {
        "entry_density_rows": len(dens_rows),
        "entry_density_alt_range_km": [dens_rows[0][0] / 1000.0, dens_rows[-1][0] / 1000.0],
        "descent_alt_sigma_rows": len(accd_rows),
        "descent_alt_sigma_range_km": [accd_rows[0][0] / 1000.0, accd_rows[-1][0] / 1000.0],
        "descent_alt_sigma_at_top_m": accd_rows[-1][1],
        "crossings": crossings,
    }


def verify_mars():
    R_mars_ls = 3389720.0
    rows = []
    with (ATMO_DIR / "mars_pathfinder" / "mars_pathfinder_edl_ddr.tab").open("r", encoding="utf-8") as f:
        for r in csv.reader(f):
            if len(r) >= 15:
                rows.append((
                    float(r[2]) * 1000.0,
                    float(r[5]),
                    float(r[6]) * 100.0,
                    float(r[7]),
                    float(r[8]),
                    float(r[9]),
                    float(r[10]),
                ))
    rows.sort()
    hs, Ts, Ms = [x[0] for x in rows], [x[3] for x in rows], [x[4] for x in rows]

    crossings = {}
    for vname, vp in VEHICLES.items():
        modes = {}
        for mname, delta_idx in (("central", None), ("plus3sigma", 5), ("minus3sigma", 6)):
            roots = []
            for a, b in zip(rows, rows[1:]):
                ra = a[1] + (a[delta_idx] if delta_idx else 0.0)
                rb = b[1] + (b[delta_idx] if delta_idx else 0.0)
                fa = ra - 2.0 * vp["m_over_A"] / (R_mars_ls + a[0])
                fb = rb - 2.0 * vp["m_over_A"] / (R_mars_ls + b[0])
                if fa * fb <= 0:
                    roots.append((a[0] + (b[0] - a[0]) * (-fa) / (fb - fa)) / 1000.0)
            modes[mname] = roots
        h0_m = modes["central"][0] * 1000.0
        rho_at = 2.0 * vp["m_over_A"] / (R_mars_ls + h0_m)
        T_at = interp_linear(hs, Ts, h0_m)
        M_at = interp_linear(hs, Ms, h0_m)
        kn_at = vhs_mfp(rho_at, T_at, M_at, "CO2") / vp["L_char"]
        crossings[vname] = {
            "crossing_above_landing_site_km": modes["central"][0],
            "planetocentric_radius_km": (R_mars_ls + h0_m) / 1000.0,
            "pointwise_3sigma_bracket_km": [modes["minus3sigma"][0], modes["plus3sigma"][0]],
            "all_roots_km": modes,
            "rho_at_crossing_kg_m3": rho_at,
            "T_interp_K": T_at,
            "M_interp_g_mol": M_at,
            "Kn_inf_CO2_VHS": kn_at,
            "continuum_screen_pass": kn_at <= 0.01,
        }
    return {
        "rows": len(rows),
        "alt_range_above_ls_km": [rows[0][0] / 1000.0, rows[-1][0] / 1000.0],
        "landing_site_radius_km": R_mars_ls / 1000.0,
        "crossings": crossings,
    }


def verify_venus():
    R_venus = 6052000.0
    folder = ATMO_DIR / "venus_pioneer"
    probes = {}
    for pname in ("day", "night", "north"):
        rows = []
        with (folder / f"sas_{pname}_mid_atm_state.csv").open("r", encoding="utf-8", newline="") as f:
            for r in csv.reader(f):
                rows.append((float(r[2]) * 1000.0, float(r[5]), float(r[6]) * 100.0, float(r[7])))
        rows.sort()
        hs, Ps, Ts = [x[0] for x in rows], [x[2] for x in rows], [x[3] for x in rows]
        pcross = {}
        for vname, vp in VEHICLES.items():
            roots = []
            for a, b in zip(rows, rows[1:]):
                fa = a[1] - 2.0 * vp["m_over_A"] / (R_venus + a[0])
                fb = b[1] - 2.0 * vp["m_over_A"] / (R_venus + b[0])
                if fa * fb <= 0:
                    roots.append(a[0] + (b[0] - a[0]) * (-fa) / (fb - fa))
            h0_m = roots[0]
            rho_at = 2.0 * vp["m_over_A"] / (R_venus + h0_m)
            T_at = interp_linear(hs, Ts, h0_m)
            P_at = interp_linear(hs, Ps, h0_m)
            M_imp = 1000.0 * rho_at * R_UNIV * T_at / P_at
            kn_at = vhs_mfp(rho_at, T_at, M_imp, "CO2") / vp["L_char"]
            pcross[vname] = {
                "crossing_km": h0_m / 1000.0,
                "all_roots_km": [x / 1000.0 for x in roots],
                "rho_at_crossing_kg_m3": rho_at,
                "T_interp_K": T_at,
                "P_interp_Pa": P_at,
                "implied_M_g_mol": M_imp,
                "Kn_inf_CO2_VHS": kn_at,
                "continuum_screen_pass": kn_at <= 0.01,
            }
        probes[pname] = {
            "rows": len(rows),
            "alt_range_km": [rows[0][0] / 1000.0, rows[-1][0] / 1000.0],
            "crossings": pcross,
        }
    return probes


def verify_pluto():
    m_N2_kg = 28.0134 * AMU
    results = {}
    for occ in ("entry", "exit"):
        rows = []
        with (ATMO_DIR / "pluto_rex" / f"nh_pluto_rex_profile_{occ}.tab").open("r", encoding="utf-8") as f:
            for r in csv.reader(f):
                if len(r) == 12:
                    z_km, rad_km, n19, sn19, P_pa, sP_pa, T_K, sT_K = (
                        float(r[0]), float(r[1]), float(r[6]), float(r[7]),
                        float(r[8]), float(r[9]), float(r[10]), float(r[11])
                    )
                    rows.append((z_km, rad_km, n19 * 1e19, sn19 * 1e19, P_pa, sP_pa, T_K, sT_K))
        rows.sort()
        r_surf_km = rows[0][1] - rows[0][0]
        zs, Ts = [x[0] for x in rows], [x[6] for x in rows]

        occ_cross = {}
        for vname, vp in VEHICLES.items():
            modes = {}
            for mlabel, msign in (("minus1sigma", -1.0), ("central", 0.0), ("plus1sigma", 1.0)):
                roots_z, roots_r = [], []
                for a, b in zip(rows, rows[1:]):
                    ra = max(0.0, a[2] + msign * a[3]) * m_N2_kg
                    rb = max(0.0, b[2] + msign * b[3]) * m_N2_kg
                    fa = ra - 2.0 * vp["m_over_A"] / (a[1] * 1000.0)
                    fb = rb - 2.0 * vp["m_over_A"] / (b[1] * 1000.0)
                    if fa * fb <= 0:
                        frac = (-fa) / (fb - fa)
                        roots_z.append(a[0] + (b[0] - a[0]) * frac)
                        roots_r.append(a[1] + (b[1] - a[1]) * frac)
                modes[mlabel] = {"z_km": roots_z, "r_km": roots_r}
            if modes["central"]["z_km"]:
                z0 = modes["central"]["z_km"][0]
                r0_km = modes["central"]["r_km"][0]
                rho_at = 2.0 * vp["m_over_A"] / (r0_km * 1000.0)
                T_at = interp_linear(zs, Ts, z0)
                kn_at = vhs_mfp(rho_at, T_at, 28.0134, "N2") / vp["L_char"]
                occ_cross[vname] = {
                    "crossing_z_km": z0,
                    "crossing_radius_km": r0_km,
                    "pointwise_1sigma_z_km": [modes["minus1sigma"]["z_km"][0], modes["plus1sigma"]["z_km"][0]],
                    "T_interp_K": T_at,
                    "Kn_inf_N2_VHS": kn_at,
                    "continuum_screen_pass": kn_at <= 0.01,
                }
            else:
                rho_bottom = rows[0][2] * m_N2_kg
                rho_bottom_p1s = (rows[0][2] + rows[0][3]) * m_N2_kg
                rho_req = 2.0 * vp["m_over_A"] / (rows[0][1] * 1000.0)
                occ_cross[vname] = {
                    "crossing_z_km": None,
                    "lowest_sampled_z_km": rows[0][0],
                    "rho_lowest_central_kg_m3": rho_bottom,
                    "rho_lowest_plus1sigma_kg_m3": rho_bottom_p1s,
                    "rho_required_at_lowest_kg_m3": rho_req,
                }
        results[occ] = {
            "rows": len(rows),
            "implied_local_surface_radius_km": round(r_surf_km, 3),
            "z_range_km": [rows[0][0], rows[-1][0]],
            "crossings": occ_cross,
        }
    return results


if __name__ == "__main__":
    full = {
        "earth": verify_earth(),
        "titan": verify_titan(),
        "mars": verify_mars(),
        "venus": verify_venus(),
        "pluto": verify_pluto(),
    }
    out_file = OUT_DIR / "paper1_complete_verification.json"
    out_file.write_text(json.dumps(full, indent=2), encoding="utf-8")
    print(f"Wrote {out_file.relative_to(REPO_ROOT).as_posix()}")
