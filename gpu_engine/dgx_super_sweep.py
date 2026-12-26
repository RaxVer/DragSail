"""
dgx_super_sweep.py
==================
MAXIMUM H100 SATURATION SWEEP (ALL 60 SMs ACTIVE — COUPLED 14-DOF NEWTON-EULER).
Evaluates 1,500+ simultaneous coupled 14-DOF RKF45 trajectories across:
  - 4 CubeSat form factors (1U, 3U, 6U, 12U)
  - 5 Sail materials (Kapton, Mylar, CP1, Teflon, PEN)
  - 5 Sail areas (1.0, 2.0, 4.0, 6.0, 10.0 m^2)
  - 15 Initial altitudes (450 to 870 km, 30 km steps)
Generates the complete FCC 5-Year Regulatory Compliance Atlas for the research paper.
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
# 1. FULL H100 SUPER-SWEEP CONFIGURATION HEADER (FLIGHT-PROVEN SPECS)
# =========================================================================
SATELLITES          = ["3U", "6U", "12U"]
MATERIALS           = ["Kapton", "Mylar", "CP1", "Teflon", "PEN"]
# Every area corresponds to a real flown or ESA-qualified drag-sail product:
# 1.0 (CanX-7 mod), 2.1 (ARTICA), 4.0 (CanX-7/PW-Sat2), 5.0 (ADEO-N), 10.0 (NanoSail-D2), 16.0 (DeOrbitSail), 25.0 (ADEO-M)
SAIL_AREAS_M2       = [1.0, 2.1, 4.0, 5.0, 10.0, 16.0, 25.0]
ALTITUDES_KM        = [450.0 + 25.0 * k for k in range(17)]    # 450..850 km (25 km steps)
BASE_INCLINATION    = 98.2                                     # deg (SSO)
BASE_LAUNCH_DATE    = (2017, 5, 4)                             # Reuses cached 7-yr NRLMSIS 2.1 grid!
MAX_DURATION_YEARS  = 7.0
BASE_GRAVITY_ORDER  = 10
RKF_TOLERANCE       = 1e-10
ATMO_MODEL          = "nrlmsis21"
GRID_DT_DAYS        = 1.0
GRID_N_LAT          = 37
GRID_N_LST          = 24

BASE_R_CP_M         = 0.17
BASE_SAIL_CANT_DEG  = 5.0
BASE_CREASE_FACTOR  = 0.94
BASE_QUAD_ASYM      = 0.01
BASE_K_WARP         = 2.0e6
BASE_ALPHA_ACC      = 0.93
BASE_K_EDDY         = 20.0
BASE_C_STRUCT       = 1.0e-7
BASE_INIT_EULER_DEG = (35.0, -25.0, 15.0)
BASE_W0_DEG_S       = (1.2, -0.9, 0.7)
# =========================================================================


def main():
    gpu_dir = os.path.dirname(os.path.abspath(__file__))
    repo_root = os.path.dirname(gpu_dir)
    so_path = compile_cuda_if_needed(gpu_dir)
    lib = bind_cuda_library(so_path)

    jd0 = datetime_to_jd(*BASE_LAUNCH_DATE)
    grid = build_or_load_atmo_grid(
        repo_root, jd0, MAX_DURATION_YEARS,
        dt_days=GRID_DT_DAYS, n_lat=GRID_N_LAT, n_lst=GRID_N_LST,
        model_name=ATMO_MODEL,
    )
    inc = math.radians(BASE_INCLINATION)

    meta = [
        (sat, mat, area, alt)
        for sat in SATELLITES
        for mat in MATERIALS
        for area in SAIL_AREAS_M2
        for alt in ALTITUDES_KM
    ]
    n_runs = len(meta)
    configs = (RunConfig * n_runs)()

    for i, (sat, mat, area, h) in enumerate(meta):
        sc = get_spacecraft_params(sat, None, area, mat, r_cp_m=BASE_R_CP_M)
        r_eq = RE_KM + h
        v_mag = math.sqrt(MU_KM3_S2 / r_eq) * (
            1.0 + 0.75 * J2 * ((RE_KM / r_eq) ** 2) * (1.0 - 0.5 * (math.sin(inc) ** 2))
        )
        r0_vec = (r_eq, 0.0, 0.0)
        v0_vec = (0.0, v_mag * math.cos(inc), v_mag * math.sin(inc))
        q0_vec = compute_initial_attitude_quat(r0_vec, v0_vec, BASE_INIT_EULER_DEG)

        c = configs[i]
        c.r0[0], c.r0[1], c.r0[2] = r0_vec
        c.v0[0], c.v0[1], c.v0[2] = v0_vec
        c.q0[0], c.q0[1], c.q0[2], c.q0[3] = q0_vec[0], q0_vec[1], q0_vec[2], q0_vec[3]
        c.w0[0] = math.radians(BASE_W0_DEG_S[0])
        c.w0[1] = math.radians(BASE_W0_DEG_S[1])
        c.w0[2] = math.radians(BASE_W0_DEG_S[2])
        c.jd0 = jd0
        c.tf_sec = MAX_DURATION_YEARS * 365.25 * 86400.0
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
        c.r_cp = BASE_R_CP_M
        c.sail_cant_rad = math.radians(BASE_SAIL_CANT_DEG)
        c.crease_factor = BASE_CREASE_FACTOR
        c.quad_asym = BASE_QUAD_ASYM
        c.k_warp = BASE_K_WARP
        c.alpha_acc = BASE_ALPHA_ACC
        c.k_eddy = BASE_K_EDDY
        c.c_struct = BASE_C_STRUCT
        apply_damage_to_config(c, "intact")
        c.gravity_order = BASE_GRAVITY_ORDER

    out_deorbit = np.zeros(n_runs, dtype=np.float64)
    print(f"[H100 SUPER-SWEEP] Launching {n_runs} simultaneous coupled 14-DOF RKF45 trajectories across ALL SMs...")
    t0 = time.time()
    rc = lib.launch_rkf45_batch(
        n_runs, configs,
        grid["n_days"], grid["n_alt"], grid["n_lat"], grid["n_lst"],
        grid["jd0"], grid["dt_days"],
        grid["alt_nodes"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        grid["rho_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["temp_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["no_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["rspec_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        0,
        out_deorbit.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        None, None, None, None,
    )
    elapsed = time.time() - t0
    if rc != 0:
        raise RuntimeError(f"CUDA kernel failed with error code {rc}")
    print("=" * 68)
    print(f"H100 SUPER-SWEEP COMPLETE: {n_runs} trajectories in {elapsed:.2f} s ({n_runs/elapsed:.2f} full missions/sec!)")
    print("=" * 68)

    df = pd.DataFrame([
        {
            "Satellite": sat,
            "Material": mat,
            "Sail_Area_m2": area,
            "Altitude_km": alt,
            "Deorbit_Years": round(float(yrs), 5),
            "Deorbit_Days": round(float(yrs * 365.25), 2),
            "FCC_5Yr_Compliant": bool(yrs <= 5.0),
        }
        for (sat, mat, area, alt), yrs in zip(meta, out_deorbit)
    ])
    out_dir = os.path.join(gpu_dir, "results")
    os.makedirs(out_dir, exist_ok=True)
    csv_path = os.path.join(out_dir, "H100_FCC_5Yr_SuperSweep.csv")
    df.to_csv(csv_path, index=False)

    n_sats = len(SATELLITES)
    fig, axes = plt.subplots(1, n_sats, figsize=(6.2 * n_sats, 5.8), dpi=300, sharey=True)
    axes_list = np.atleast_1d(axes).ravel()
    for ax, sat in zip(axes_list, SATELLITES):
        sub = df[(df["Satellite"] == sat) & (df["Material"] == "Kapton")]
        piv = sub.pivot(index="Sail_Area_m2", columns="Altitude_km", values="Deorbit_Years")
        im = ax.imshow(piv.values, aspect="auto", origin="lower", cmap="RdYlGn_r", vmin=0.5, vmax=7.0)
        ax.set_xticks(range(len(piv.columns)))
        ax.set_xticklabels([f"{int(c)}" for c in piv.columns], rotation=45, fontsize=7.5)
        ax.set_yticks(range(len(piv.index)))
        ax.set_yticklabels([f"{r:g}" for r in piv.index], fontsize=9)
        ax.set_title(f"{sat} CubeSat (Kapton, Coupled 14-DOF)", fontweight="bold")
        for iy in range(len(piv.index)):
            for ix in range(len(piv.columns)):
                val = piv.values[iy, ix]
                lbl = f"{val:.1f}" if val < MAX_DURATION_YEARS - 0.05 else f">{MAX_DURATION_YEARS:.0f}"
                ax.text(ix, iy, lbl, ha="center", va="center", fontsize=6.0, color="black")
    fig.supxlabel("Initial Deployment Altitude (km)", fontsize=12)
    fig.supylabel("Deployed Drag Sail Area (m$^2$)", fontsize=12)
    fig.suptitle(f"FCC 5-Year Deorbit Compliance Atlas — {n_runs}-Run Coupled 14-DOF H100 (NRLMSIS 2.1)", fontsize=13.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0.03, 0.92, 0.93])
    cbar_ax = fig.add_axes([0.935, 0.16, 0.018, 0.68])
    fig.colorbar(im, cax=cbar_ax, label="Deorbit Lifetime (Years)")
    fig.savefig(os.path.join(out_dir, "H100_FCC_5Yr_Compliance_Atlas.png"), dpi=300)
    plt.close(fig)
    print(f"[H100 OUTPUT] Saved {csv_path} & H100_FCC_5Yr_Compliance_Atlas.png")


if __name__ == "__main__":
    main()
