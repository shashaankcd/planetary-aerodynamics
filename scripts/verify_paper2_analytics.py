"""Standalone verification of:
  1. Earth US76 exact hydrostatic non-isothermal closure integral E_H
  2. Paper 2 analytical equations:
     - Isentropic gamma pressure-Mach gradient dCp/dM
     - Sutherland dimensionless viscosity ratio S_tilde_mu
     - Peng-Robinson cubic EOS Z(P,T) & real-gas sound speed factor Z_eff
     - Oblique shock attachment Mach number M_attach(gamma, t/c, alpha=4 deg)
  3. EOS-consistent planetary surface reference states (V_inf = 10 m/s, c = 1.0 m)
"""
import csv
import json
import math
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

REPO_ROOT = Path(__file__).resolve().parents[1]
ATMO_DIR = REPO_ROOT / "data" / "atmospheres"
OUT_DIR = REPO_ROOT / "data" / "verified_results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

R_UNIV = 8.31446261815324
NA = 6.02214076e23
T_REF_VHS = 273.15


def check_earth_closure_exact():
    R_us76_eff = 6356766.0
    R_mean = 6371000.0
    g0_std = 9.80665
    R_air = 287.05287

    fpath = ATMO_DIR / "earth" / "us_standard_atmosphere_1976_ambiance.csv"
    with fpath.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    ak = [k for k in rows[0] if "alt" in k.lower() or k.lower().startswith("h")][0]
    rk = [k for k in rows[0] if "rho" in k.lower() or "dens" in k.lower()][0]
    tk = [k for k in rows[0] if k.lower().startswith("t") or "temp" in k.lower()][0]
    scale = 1000.0 if "km" in ak.lower() else 1.0
    hs = np.array([float(r[ak]) * scale for r in rows])
    rhos = np.array([float(r[rk]) for r in rows])
    Ts = np.array([float(r[tk]) for r in rows])

    rho_spl = PchipInterpolator(hs, np.log(rhos))
    T_spl = PchipInterpolator(hs, Ts)

    hk_real = brentq(lambda h: math.exp(float(rho_spl(h))) - 200.0 / (R_mean + h), 0.0, 86000.0)
    Hp0 = R_air * Ts[0] / g0_std
    hk_iso = brentq(lambda h: rhos[0] * math.exp(-h / Hp0) - 200.0 / (R_mean + h), 0.0, 120000.0)
    zs = np.linspace(0.0, hk_real, 8000)
    gz_us76 = g0_std * (R_us76_eff / (R_us76_eff + zs)) ** 2
    Hp_z = R_air * T_spl(zs) / gz_us76
    eh_eq7 = Hp0 * (float(np.trapezoid(1.0 / Hp_z - 1.0 / Hp0, zs)) + math.log(float(T_spl(hk_real)) / Ts[0]))
    eh_exact = eh_eq7 + Hp0 * math.log((R_mean + hk_iso) / (R_mean + hk_real))
    return {
        "fine_coesa_us76_ambiance": {
            "knots": len(rows),
            "h_K_real_km": hk_real / 1000.0,
            "h_K_iso_km": hk_iso / 1000.0,
            "E_H_direct_km": (hk_iso - hk_real) / 1000.0,
            "E_H_eq7_approx_km": eh_eq7 / 1000.0,
            "E_H_with_radius_term_km": eh_exact / 1000.0,
            "residual_with_radius_term_m": (hk_iso - hk_real) - eh_exact,
        }
    }


def peng_robinson_state(T, P, Tc, Pc, omega, M_g_mol, cp_ideal_J_kgK):
    R = R_UNIV / (M_g_mol * 1e-3)
    kappa = 0.37464 + 1.54226 * omega - 0.26992 * (omega ** 2)
    Tr = T / Tc
    alpha = (1.0 + kappa * (1.0 - math.sqrt(Tr))) ** 2
    a_c = 0.45724 * (R ** 2) * (Tc ** 2) / Pc
    a = a_c * alpha
    b = 0.07780 * R * Tc / Pc
    A = a * P / ((R * T) ** 2)
    B = b * P / (R * T)
    coeffs = [1.0, -(1.0 - B), (A - 3.0 * B ** 2 - 2.0 * B), -(A * B - B ** 2 - B ** 3)]
    roots = [r.real for r in np.roots(coeffs) if abs(r.imag) < 1e-10 and r.real > B]
    Z = max(roots)
    v = Z * R * T / P
    da_dT = -a_c * kappa * math.sqrt(alpha / (T * Tc))
    d2a_dT2 = a_c * kappa * (1.0 + kappa) / (2.0 * T * math.sqrt(T * Tc))
    denom = v ** 2 + 2.0 * b * v - b ** 2
    dP_dv_T = -R * T / ((v - b) ** 2) + 2.0 * a * (v + b) / (denom ** 2)
    dP_dT_v = R / (v - b) - da_dT / denom
    sqrt2 = math.sqrt(2.0)
    log_term = math.log((v + (1.0 + sqrt2) * b) / (v + (1.0 - sqrt2) * b))
    cv_ideal = cp_ideal_J_kgK - R
    cv = cv_ideal + (T * d2a_dT2 / (2.0 * sqrt2 * b)) * log_term
    cp = cv - T * (dP_dT_v ** 2) / dP_dv_T
    gamma_real = cp / cv
    a_sound = math.sqrt(-v ** 2 * gamma_real * dP_dv_T)
    gamma_id = cp_ideal_J_kgK / cv_ideal
    Z_eff_id_gamma = (a_sound ** 2) / (gamma_id * R * T)
    return {
        "Z_density": Z,
        "rho_real_kg_m3": 1.0 / v,
        "rho_ideal_kg_m3": P / (R * T),
        "gamma_real": gamma_real,
        "a_real_m_s": a_sound,
        "a_ideal_m_s": math.sqrt(gamma_id * R * T),
        "Z_eff_using_ideal_gamma": Z_eff_id_gamma,
        "chord_factor_Z_over_sqrt_Zeff": Z / math.sqrt(Z_eff_id_gamma),
    }


def check_paper2_analytics():
    M_inf, M_loc = 0.50, 0.80
    gamma_vals = {"Earth_1.400": 1.400, "Titan_1.384": 1.384, "Mars_1.294": 1.294, "Venus_1.186": 1.186}
    gamma_res = {}
    base_dcp = None
    base_dcp_m1 = None
    for k, g in gamma_vals.items():
        p_ratio = ((1.0 + 0.5 * (g - 1.0) * M_inf ** 2) / (1.0 + 0.5 * (g - 1.0) * M_loc ** 2)) ** (g / (g - 1.0))
        dp_over_p_dM = -g * M_loc / (1.0 + 0.5 * (g - 1.0) * M_loc ** 2)
        dCp_dM = -(2.0 * M_loc / ((M_inf ** 2) * (1.0 + 0.5 * (g - 1.0) * M_loc ** 2))) * p_ratio
        p_ratio_m1 = ((1.0 + 0.5 * (g - 1.0) * M_inf ** 2) / (1.0 + 0.5 * (g - 1.0) * 1.00 ** 2)) ** (g / (g - 1.0))
        dCp_dM_m1 = -(2.0 * 1.00 / ((M_inf ** 2) * (1.0 + 0.5 * (g - 1.0) * 1.00 ** 2))) * p_ratio_m1
        if base_dcp is None:
            base_dcp = abs(dCp_dM)
            base_dcp_m1 = abs(dCp_dM_m1)
        gamma_res[k] = {
            "P_over_Pinf": p_ratio,
            "dlnP_dM": dp_over_p_dM,
            "dCp_dM": dCp_dM,
            "pct_diff_vs_1p40": 100.0 * (abs(dCp_dM) - base_dcp) / base_dcp,
            "dCp_dM_at_M1p00": dCp_dM_m1,
            "pct_diff_vs_1p40_at_M1p00": 100.0 * (abs(dCp_dM_m1) - base_dcp_m1) / base_dcp_m1,
        }

    suth = {
        "Venus": {"T0": 735.30, "S_mu": 222.0, "S_tilde": 222.0 / 735.30},
        "Earth": {"T0": 288.15, "S_mu": 110.4, "S_tilde": 110.4 / 288.15},
        "Mars": {"T0": 214.00, "S_mu": 222.0, "S_tilde": 222.0 / 214.00},
        "Titan": {"T0": 93.65, "S_mu": 107.0, "S_tilde": 107.0 / 93.65},
        "Pluto": {"T0": 42.00, "S_mu": 107.0, "S_tilde": 107.0 / 42.00},
    }

    pr = {
        "Venus_CO2_surface": peng_robinson_state(735.30, 9.20e6, 304.128, 7.3773e6, 0.22394, 43.45, 1180.0),
        "Titan_N2_surface": peng_robinson_state(93.65, 146.7e3, 126.192, 3.3958e6, 0.0372, 28.0134, 1040.0),
    }

    attach = {}
    for tc in (0.08, 0.12):
        theta_rad = math.radians(4.0) + math.atan(tc)
        attach[f"tc_{tc:.2f}"] = {"theta_max_deg": math.degrees(theta_rad)}
        for gname, g in gamma_vals.items():
            def max_deflection_minus_req(M):
                b_min = math.asin(1.0 / M) + 1e-6
                bs = np.linspace(b_min, 0.5 * math.pi - 1e-6, 2000)
                tan_th = 2.0 * (1.0 / np.tan(bs)) * ((M ** 2 * np.sin(bs) ** 2 - 1.0) / (M ** 2 * (g + np.cos(2.0 * bs)) + 2.0))
                return float(np.max(np.arctan(tan_th))) - theta_rad
            attach[f"tc_{tc:.2f}"][gname] = brentq(max_deflection_minus_req, 1.05, 3.0)

    return {"isentropic_gamma": gamma_res, "sutherland": suth, "peng_robinson": pr, "shock_attachment": attach}


def compute_surface_reference_states(pr_states):
    V_ref = 10.0
    c_ref = 1.0

    def mu_suth(T, mu0, T0, S):
        return mu0 * ((T / T0) ** 1.5) * (T0 + S) / (T + S)

    def kn_vhs(rho, T, M_g, d_ref, om):
        n = rho * NA / (M_g * 1e-3)
        lam = 1.0 / (math.sqrt(2.0) * math.pi * (d_ref ** 2) * n * ((T_REF_VHS / T) ** (om - 0.5)))
        return lam / c_ref

    specs = [
        ("Earth", 288.15, 101325.0, 28.9644, 1.400, 1.0, 1.716e-5, 273.15, 110.4, 4.11e-10, 0.74, "Continuum turbulent"),
        ("Mars", 214.00, 636.0, 43.34, 1.294, 1.0, 1.370e-5, 273.15, 222.0, 5.62e-10, 0.93, "Low-Re transitional"),
        ("Venus", 735.30, 9.20e6, 43.45, 1.186, pr_states["Venus_CO2_surface"]["Z_density"], 1.370e-5, 273.15, 222.0, 5.62e-10, 0.93, "Supercritical real gas"),
        ("Titan", 93.65, 146.7e3, 28.0134, 1.400, pr_states["Titan_N2_surface"]["Z_density"], 1.663e-5, 273.15, 107.0, 4.17e-10, 0.74, "Cryogenic dense real gas"),
        ("Pluto", 42.00, 1.050, 28.0134, 1.400, 1.0, 1.663e-5, 273.15, 107.0, 4.17e-10, 0.74, "Ultra-low-Re laminar"),
        ("Mercury", 440.00, 6.10e-10, 23.99, 5.0 / 3.0, 1.0, 1.158e-5, 273.15, 110.0, 2.881e-10, 0.50, "Collisionless exosphere"),
    ]
    rows = {}
    for name, T, P, M, gam, Z, mu0, T0, S, d_ref, om, regime in specs:
        R_spec = R_UNIV / (M * 1e-3)
        rho_id = P / (R_spec * T)
        rho_re = rho_id / Z
        mu = mu_suth(T, mu0, T0, S)
        a_id = math.sqrt(gam * R_spec * T)
        M_inf = V_ref / a_id
        Re_val = rho_re * V_ref * c_ref / mu
        kn = kn_vhs(rho_re, T, M, d_ref, om)
        rows[name] = {
            "T0_K": T,
            "P0_Pa": P,
            "M0_g_mol": M,
            "rho_ideal_kg_m3": rho_id,
            "rho_real_kg_m3": rho_re,
            "Z0": Z,
            "M_inf_10ms": M_inf,
            "Re_10ms_1m": Re_val,
            "Kn_inf_1m": kn,
            "regime": regime,
        }
    return rows


def main():
    analytics = check_paper2_analytics()
    res = {
        "earth_closure_verification": check_earth_closure_exact(),
        "paper2_analytics": analytics,
        "surface_reference_states": compute_surface_reference_states(analytics["peng_robinson"]),
    }
    out_file = OUT_DIR / "paper2_analytics_verification.json"
    out_file.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"Wrote {out_file.relative_to(REPO_ROOT).as_posix()}")


if __name__ == "__main__":
    main()
