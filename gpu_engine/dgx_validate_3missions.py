"""
dgx_validate_3missions.py
=========================
Scientific 3-Mission On-Orbit Flight Validation Suite (ZERO mission-specific hacks).
Tests the EXACT same First-Principles Coupled 14-DOF H100 CUDA engine (full 10x10 EGM96,
Bowring WGS-84 geodetic altitude, 4-channel multi-species NRLMSISE-00, coupled 6-DOF
Quaternion + Newton-Euler rotational dynamics, 3D Sentman FMF, McInnes optical SRP)
against 3 real LEO drag-sail flight missions:
  1. CanX-7      (UTIAS-SFL)      : 3U, 3.75 kg,  4.0 m^2 Kapton, 689.0 km, 98.20 deg, 2017-05-04 -> 1813 days
  2. InflateSail (Surrey / QB50)  : 3U, 3.20 kg, 10.0 m^2 PEN,    505.0 km, 97.44 deg, 2017-06-23 ->   72 days
  3. NanoSail-D2 (NASA MSFC/ARC)  : 3U, 4.20 kg, 10.0 m^2 CP1,    650.0 km, 72.00 deg, 2011-01-20 ->  240 days
"""

import os
import sys
import math
import time
import ctypes
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from physics_config import (
    RE_KM, MU_KM3_S2, J2, datetime_to_jd,
    get_spacecraft_params, compute_initial_attitude_quat,
)
from atmo_grid_builder import build_or_load_atmo_grid
from damage_models import apply_damage_to_config
from dgx_monte_carlo import RunConfig, compile_cuda_if_needed, bind_cuda_library

# =========================================================================
# 3-MISSION VALIDATION CONFIGURATION HEADER (ZERO SIGMA — DETERMINISTIC)
# =========================================================================
N_RUNS_PER_MISSION  = 100
BASE_GRAVITY_ORDER  = 10
RKF_TOLERANCE       = 1e-10
ATMO_MODEL          = "nrlmsis21"            # "nrlmsis21" (USNRL 2023, default) or "nrlmsise00" (legacy)
GRID_DT_DAYS        = 1.0
GRID_N_LAT          = 37
GRID_N_LST          = 24

# Uniform First-Principles Structural & Deployment Defaults Across All Missions
BASE_SAIL_CANT_DEG  = 5.0
BASE_CREASE_FACTOR  = 0.94
BASE_QUAD_ASYM      = 0.01
BASE_K_WARP         = 2.0e6
BASE_ALPHA_ACC      = 0.93
BASE_K_EDDY         = 20.0
BASE_C_STRUCT       = 1.0e-7
BASE_INIT_EULER_DEG = (35.0, -25.0, 15.0)
BASE_W0_DEG_S       = (1.2, -0.9, 0.7)

MISSIONS = [
    {
        "name": "CanX-7 (UTIAS-SFL)",
        "sat": "3U", "mass": 3.60, "area": 4.0, "material": "Kapton", "r_cp": 0.17,   # Cotten et al. 2017 (Upilex-S polyimide, 3.60 kg no margin)
        "alt_km": 689.0, "inc_deg": 98.19,
        "deploy_date": (2017, 5, 4), "grid_date": (2017, 5, 4),
        "grid_years": 7.0, "max_years": 7.0,
        "actual_days": 1813.0,
    },
    {
        "name": "InflateSail (Surrey/QB50)",
        "sat": "3U", "mass": 3.20, "area": 10.0, "material": "PEN", "r_cp": 1.00,    # SmallSat 2019: 3.2 kg, 10 m^2, 1.0 m mast
        "init_euler_deg": (75.0, 40.0, -30.0), "w0_deg_s": (-3.4, 1.5, 1.2),         # Underwood et al. (2019) passive ejection & -3.4 deg/s spin
        "alt_km": 506.0, "perigee_km": 494.0, "apogee_km": 518.0, "inc_deg": 97.4408,
        "deploy_date": (2017, 6, 23), "grid_date": (2017, 5, 4),
        "grid_years": 7.0, "max_years": 1.0,
        "actual_days": 72.0,
    },
    {
        "name": "NanoSail-D2 (NASA MSFC/ARC)",
        "sat": "3U", "mass": 4.00, "area": 10.0, "material": "CP1", "r_cp": 0.17,    # 4.00 kg total mass, 7.5 um CP-1
        "film_thick_m": 7.5e-6,
        "alt_km": 650.0, "inc_deg": 71.97,                                           # ESA eoPortal official 640-650 km circular deployment orbit
        "deploy_date": (2011, 1, 20), "grid_date": (2011, 1, 20),
        "grid_years": 1.5, "max_years": 1.5,
        "actual_days": 240.0,
    },
    {
        "name": "PW-Sat2 (Warsaw Univ. Tech)",
        "sat": "2U", "mass": 2.66, "area": 4.0, "material": "Mylar", "r_cp": 0.12,   # CDR PDF: 2.66 kg, 4.0 m^2 Mylar 6 um
        "film_thick_m": 6.0e-6,
        "damage_profile": "pwsat2_day3_thermal",
        "alt_km": 571.0, "perigee_km": 560.0, "apogee_km": 582.0, "inc_deg": 97.77,
        "deploy_date": (2018, 12, 29), "grid_date": (2017, 5, 4),
        "grid_years": 7.0, "max_years": 4.0,
        "actual_days": 787.0,
    },
]
# =========================================================================


def main():
    gpu_dir = os.path.dirname(os.path.abspath(__file__))
    repo_root = os.path.dirname(gpu_dir)
    so_path = compile_cuda_if_needed(gpu_dir)
    lib = bind_cuda_library(so_path)

    results = []
    traj_store = {}
    out_dir = os.path.join(gpu_dir, "results")
    os.makedirs(out_dir, exist_ok=True)
    print("=" * 84)
    print("4-MISSION COUPLED 14-DOF ON-ORBIT VALIDATION SUITE (NVIDIA H100, tol=1e-10)")
    print("=" * 84)

    for m in MISSIONS:
        grid_jd0 = datetime_to_jd(*m["grid_date"])
        deploy_jd0 = datetime_to_jd(*m["deploy_date"])
        grid = build_or_load_atmo_grid(
            repo_root, grid_jd0, m["grid_years"],
            dt_days=GRID_DT_DAYS, n_lat=GRID_N_LAT, n_lst=GRID_N_LST,
            model_name=ATMO_MODEL,
        )
        r_cp = m.get("r_cp", 0.17)
        sc = get_spacecraft_params(
            m["sat"], m["mass"], m["area"], m["material"],
            r_cp_m=r_cp, film_thick_override=m.get("film_thick_m")
        )
        inc = math.radians(m["inc_deg"])
        if "perigee_km" in m and "apogee_km" in m:
            r_p = RE_KM + m["perigee_km"]
            r_a = RE_KM + m["apogee_km"]
            a_sma = 0.5 * (r_p + r_a)
            r_eq = r_p
            v_mag = math.sqrt(MU_KM3_S2 * (2.0 / r_p - 1.0 / a_sma)) * (
                1.0 + 0.75 * J2 * ((RE_KM / a_sma) ** 2) * (1.0 - 0.5 * (math.sin(inc) ** 2))
            )
        else:
            r_eq = RE_KM + m["alt_km"]
            v_mag = math.sqrt(MU_KM3_S2 / r_eq) * (
                1.0 + 0.75 * J2 * ((RE_KM / r_eq) ** 2) * (1.0 - 0.5 * (math.sin(inc) ** 2))
            )
        r0_vec = (r_eq, 0.0, 0.0)
        v0_vec = (0.0, v_mag * math.cos(inc), v_mag * math.sin(inc))
        euler0 = m.get("init_euler_deg", BASE_INIT_EULER_DEG)
        w0_deg = m.get("w0_deg_s", BASE_W0_DEG_S)
        q0_vec = compute_initial_attitude_quat(r0_vec, v0_vec, euler0)

        configs = (RunConfig * N_RUNS_PER_MISSION)()
        for i in range(N_RUNS_PER_MISSION):
            c = configs[i]
            c.r0[0], c.r0[1], c.r0[2] = r0_vec
            c.v0[0], c.v0[1], c.v0[2] = v0_vec
            c.q0[0], c.q0[1], c.q0[2], c.q0[3] = q0_vec[0], q0_vec[1], q0_vec[2], q0_vec[3]
            c.w0[0] = math.radians(w0_deg[0])
            c.w0[1] = math.radians(w0_deg[1])
            c.w0[2] = math.radians(w0_deg[2])
            c.jd0 = deploy_jd0
            c.tf_sec = m["max_years"] * 365.25 * 86400.0
            c.tol = RKF_TOLERANCE
            c.mass = sc["mass"]
            c.I_xx, c.I_yy, c.I_zz = sc["I_xx"], sc["I_yy"], sc["I_zz"]
            c.x_bus = sc["x_bus"]
            c.face_x, c.face_y, c.face_z = sc["face_x"], sc["face_y"], sc["face_z"]
            c.sail_area0 = sc["sail_area"]
            c.E_eff = sc["E_mod"]
            c.rho_spec = sc["rho_spec"]
            c.rho_diff = sc["rho_diff"]
            c.trans = sc["trans"]
            c.uv_darkening = sc["uv_darkening"]
            c.atox_rate_coeff = -sc["sail_area"] * (1e-6 * sc["atox_yield"] / sc["thickness"])
            c.weather_mult = 1.0
            c.m_dipole = 0.08 * (sc["mass"] / 3.75)
            c.r_cp = r_cp
            c.sail_cant_rad = math.radians(BASE_SAIL_CANT_DEG)
            c.crease_factor = BASE_CREASE_FACTOR
            c.quad_asym = BASE_QUAD_ASYM
            c.k_warp = BASE_K_WARP
            c.alpha_acc = BASE_ALPHA_ACC
            c.k_eddy = BASE_K_EDDY
            c.c_struct = BASE_C_STRUCT
            apply_damage_to_config(
                c,
                m.get("damage_profile", "intact"),
                m.get("tear_time_days"),
                m.get("quad_tear_frac"),
            )
            c.gravity_order = BASE_GRAVITY_ORDER

        n_samp = 3000
        out_deorbit = np.zeros(N_RUNS_PER_MISSION, dtype=np.float64)
        out_t = np.zeros((N_RUNS_PER_MISSION, n_samp), dtype=np.float64)
        out_alt = np.zeros((N_RUNS_PER_MISSION, n_samp), dtype=np.float64)
        out_area = np.zeros((N_RUNS_PER_MISSION, n_samp), dtype=np.float64)
        out_aeff = np.zeros((N_RUNS_PER_MISSION, n_samp), dtype=np.float64)
        print(f"\n[VALIDATING | {ATMO_MODEL.upper()}] {m['name']} ({m['alt_km']} km, {m['area']} m^2, {m['mass']} kg, I=[{sc['I_xx']:.3f},{sc['I_yy']:.3f}])...")
        t0 = time.time()
        rc = lib.launch_rkf45_batch(
            N_RUNS_PER_MISSION, configs,
            grid["n_days"], grid["n_alt"], grid["n_lat"], grid["n_lst"],
            grid["jd0"], grid["dt_days"],
            grid["alt_nodes"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            grid["rho_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            grid["temp_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            grid["no_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            grid["rspec_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            n_samp, out_deorbit.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_alt.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_area.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_aeff.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        elapsed = time.time() - t0
        if rc != 0:
            raise RuntimeError(f"CUDA error {rc} on {m['name']}")

        sim_yrs = float(np.mean(out_deorbit))
        sim_days = sim_yrs * 365.25
        spread = float(np.max(out_deorbit) - np.min(out_deorbit))
        err_days = sim_days - m["actual_days"]
        err_pct = 100.0 * err_days / m["actual_days"]
        act = out_alt[0] > 100.0
        mean_aeff = float(np.mean(out_aeff[0][act])) if np.any(act) else float(np.mean(out_aeff[0]))
        final_area = float(out_area[0, -1])

        # Store high-res active trajectory for publication-grade 600 DPI plots
        short_key = m["name"].split(" (")[0].replace("-", "_").replace(" ", "_")
        traj_store[short_key] = {
            "name": m["name"],
            "t_days": (out_t[0][act] * 365.25).copy(),
            "alt_km": out_alt[0][act].copy(),
            "area_m2": out_area[0][act].copy(),
            "aeff_m2": out_aeff[0][act].copy(),
            "actual_days": m["actual_days"],
            "sim_days": sim_days,
            "err_pct": err_pct,
            "mean_aeff": mean_aeff,
            "final_area": final_area,
            "tear_days": m.get("tear_time_days", 3.0 if m.get("damage_profile") == "pwsat2_day3_thermal" else -1.0),
        }

        print(
            f"  -> Completed in {elapsed:.1f}s | Sim: {sim_days:.2f} days ({sim_yrs:.4f} yr) | "
            f"Actual: {m['actual_days']:.1f} days | Signed Err: {err_days:+.2f} days ({err_pct:+.2f}%) | "
            f"<A_eff>: {mean_aeff:.3f} m^2 | ATOX End: {final_area:.4f} m^2 | Spread: {spread:.2e}"
        )
        results.append({
            "Mission": m["name"],
            "Atmo_Model": ATMO_MODEL.upper(),
            "Altitude_km": m["alt_km"],
            "Mass_kg": m["mass"],
            "Sail_Area_m2": m["area"],
            "Mean_Aeff_m2": round(mean_aeff, 3),
            "Final_Area_m2": round(final_area, 4),
            "Actual_Days": m["actual_days"],
            "Sim_Days": round(sim_days, 2),
            "Actual_Years": round(m["actual_days"] / 365.25, 4),
            "Sim_Years": round(sim_yrs, 4),
            "Signed_Error_Days": round(err_days, 2),
            "Signed_Error_Pct": round(err_pct, 3),
            "Thread_Spread_Yr": spread,
        })

    df = pd.DataFrame(results)
    csv_path = os.path.join(out_dir, "H100_3Mission_Flight_Validation.csv")
    df.to_csv(csv_path, index=False)

    # Save raw high-resolution trajectories (NPZ) for custom paper figures
    npz_payload = {}
    for k, d in traj_store.items():
        npz_payload[f"{k}_t_days"] = d["t_days"]
        npz_payload[f"{k}_alt_km"] = d["alt_km"]
        npz_payload[f"{k}_area_m2"] = d["area_m2"]
        npz_payload[f"{k}_aeff_m2"] = d["aeff_m2"]
    npz_path = os.path.join(out_dir, "Validation_4Missions_Trajectories.npz")
    np.savez(npz_path, **npz_payload)

    # Generate three 600 DPI publication-grade 2x2 validation figures
    items = list(traj_store.values())
    n_plots = len(items)
    nrows, ncols = (1, 1) if n_plots == 1 else ((1, 2) if n_plots == 2 else (2, 2))
    fig_sz = (9, 5.5) if n_plots == 1 else (14, 9.5)

    def _make_grid_plot(field, ylabel, color, suptitle, out_name, show_actual=False, show_mean=False):
        fig, axes = plt.subplots(nrows, ncols, figsize=fig_sz, dpi=600)
        axes_flat = np.atleast_1d(axes).ravel()
        for ax, d in zip(axes_flat, items):
            ax.plot(d["t_days"], d[field], color=color, linewidth=1.1, alpha=0.92, label="H100 14-DOF (NRLMSIS 2.1)")
            if d["tear_days"] >= 0.0:
                ax.axvline(d["tear_days"], color="#e67e22", linestyle=":", linewidth=1.3, label=f"Tear Onset (Day {d['tear_days']:.0f})")
            if show_actual:
                ax.axvline(d["actual_days"], color="#111111", linestyle="--", linewidth=1.3, label=f"Actual Flight ({d['actual_days']:.0f} d)")
                ax.axhline(100.0, color="#7f8c8d", linestyle="-.", linewidth=0.8, alpha=0.6)
            if show_mean:
                ax.axhline(d["mean_aeff"], color="#c0392b", linestyle="--", linewidth=1.1, label=f"Mean A_eff = {d['mean_aeff']:.3f} m$^2$")
            ax.set_title(
                f"{d['name']}\nSim: {d['sim_days']:.2f} d vs Actual: {d['actual_days']:.1f} d ({d['err_pct']:+.2f}%)",
                fontsize=10.5, fontweight="bold"
            )
            ax.set_xlabel("Time Since Sail Deployment (Days)", fontsize=9.5)
            ax.set_ylabel(ylabel, fontsize=9.5)
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8, loc="best")
        for ax in axes_flat[n_plots:]:
            ax.axis("off")
        fig.suptitle(suptitle, fontsize=13.5, fontweight="bold")
        fig.tight_layout(rect=[0, 0.01, 1, 0.96])
        path = os.path.join(out_dir, out_name)
        fig.savefig(path, dpi=600, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved: {path}")

    _make_grid_plot(
        "alt_km", "WGS-84 Geodetic Altitude (km)", "#1f5aa6",
        "4-Mission Coupled 14-DOF Validation: WGS-84 Altitude Decay (USNRL NRLMSIS 2.1, tol=1e-10)",
        "Validation_4Missions_Altitude_600dpi.png", show_actual=True
    )
    _make_grid_plot(
        "area_m2", "Un-eroded Membrane Area (m$^2$)", "#c0392b",
        "4-Mission Coupled 14-DOF Validation: Drag-Sail Health (Kinetic ATOX Erosion)",
        "Validation_4Missions_SailHealth_ATOX_600dpi.png"
    )
    _make_grid_plot(
        "aeff_m2", "Effective Projected Drag Area A$_{eff}$ (m$^2$)", "#0e8a48",
        "4-Mission Coupled 14-DOF Validation: Effective Drag Area (6-DOF Quaternion Dynamics)",
        "Validation_4Missions_EffectiveArea_600dpi.png", show_mean=True
    )

    print("\n" + "=" * 84)
    print(df.to_string(index=False))
    print("=" * 84)
    print(f"Saved: {csv_path}")
    print(f"Saved: {npz_path}")


if __name__ == "__main__":
    main()
