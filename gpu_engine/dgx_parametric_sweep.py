"""
dgx_parametric_sweep.py
=======================
NVIDIA H100 GPU-Accelerated Coupled 14-DOF Parametric 5-Year FCC Compliance Matrix Sweep.
Evaluates CubeSat form factors (1U, 3U, 6U, 12U) x sail materials x initial
altitudes in a single simultaneous CUDA batch for the research paper.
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
from dgx_monte_carlo import RunConfig, compile_cuda_if_needed, bind_cuda_library

# =========================================================================
# 1. PARAMETRIC SWEEP CONFIGURATION HEADER (EDITABLE — ZERO LIMITERS)
# =========================================================================
SATELLITES          = ["1U", "3U", "6U", "12U"]
MATERIALS           = ["Kapton", "Mylar", "CP1", "Teflon", "PEN"]
ALTITUDES_KM        = [500.0, 550.0, 600.0, 650.0, 689.0, 725.0, 750.0, 800.0]
BASE_SAIL_AREA      = 4.0                     # m^2
BASE_INCLINATION    = 98.2                    # deg (SSO)
BASE_LAUNCH_DATE    = (2017, 5, 4)            # Epoch
MAX_DURATION_YEARS  = 12.0                    # Cutoff window
BASE_GRAVITY_ORDER  = 10                      # Full 10x10 EGM96 spherical harmonics
RKF_TOLERANCE       = 1e-10                   # Supercomputer RKF45 precision
ATMO_MODEL          = "nrlmsis21"             # "nrlmsis21" (USNRL 2023) or "nrlmsise00"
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
        (sat, mat, alt)
        for sat in SATELLITES
        for mat in MATERIALS
        for alt in ALTITUDES_KM
    ]
    n_runs = len(meta)
    configs = (RunConfig * n_runs)()

    for i, (sat, mat, h) in enumerate(meta):
        sc = get_spacecraft_params(sat, None, BASE_SAIL_AREA, mat, r_cp_m=BASE_R_CP_M)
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
        c.tear_time_sec = -1.0
        for q in range(4):
            c.quad_tear_frac[q] = 0.0
        c.gravity_order = BASE_GRAVITY_ORDER

    out_deorbit = np.zeros(n_runs, dtype=np.float64)
    print(f"[DGX H100 SWEEP] Launching {n_runs} coupled 14-DOF parametric combinations simultaneously...")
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
    if rc != 0:
        raise RuntimeError(f"CUDA kernel failed with code {rc}")
    print(f"[DGX H100 SWEEP] Completed {n_runs} trajectories in {time.time() - t0:.2f} seconds!")

    rows = []
    for (sat, mat, alt), yrs in zip(meta, out_deorbit):
        rows.append({
            "Satellite": sat,
            "Material": mat,
            "Altitude_km": alt,
            "Sail_Area_m2": BASE_SAIL_AREA,
            "Deorbit_Years": round(float(yrs), 4),
            "FCC_5Yr_Compliant": bool(yrs <= 5.0),
        })
    df = pd.DataFrame(rows)
    out_dir = os.path.join(gpu_dir, "results")
    os.makedirs(out_dir, exist_ok=True)
    csv_path = os.path.join(out_dir, "DGX_Parametric_5Yr_Compliance_Matrix.csv")
    df.to_csv(csv_path, index=False)
    print(df.to_string(index=False))

    fig, ax = plt.subplots(figsize=(9, 6), dpi=300)
    for sat in SATELLITES:
        sub = df[(df["Satellite"] == sat) & (df["Material"] == "Kapton")]
        ax.plot(sub["Altitude_km"], sub["Deorbit_Years"], marker="o", linewidth=2, label=f"{sat} (Kapton 4 m$^2$)")
    ax.axhline(5.0, color="red", linestyle="--", linewidth=1.5, label="FCC 5-Year Mandate")
    ax.set_title("FCC 5-Year Compliance Envelope Across CubeSat Form Factors (Coupled 14-DOF H100)")
    ax.set_xlabel("Initial Deployment Altitude (km)")
    ax.set_ylabel("Deorbit Lifetime (Years)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.savefig(os.path.join(out_dir, "DGX_FCC_5Yr_Compliance_Curves.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"[DGX OUTPUT] Saved compliance matrix & plot to {out_dir}")


if __name__ == "__main__":
    main()
