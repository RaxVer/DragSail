"""
dgx_parametric_sweep.py
=======================
NVIDIA H100 GPU-Accelerated Parametric 5-Year FCC Compliance Matrix Sweep.
Evaluates CubeSat form factors (1U, 3U, 6U, 12U) x 4 sail materials x initial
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
from physics_config import RE_KM, MU_KM3_S2, J2, datetime_to_jd, get_spacecraft_params
from atmo_grid_builder import build_or_load_atmo_grid
from dgx_monte_carlo import RunConfig, compile_cuda_if_needed

# =========================================================================
# 1. PARAMETRIC SWEEP CONFIGURATION HEADER (EDITABLE — ZERO LIMITERS)
# =========================================================================
SATELLITES         = ["1U", "3U", "6U", "12U"]
MATERIALS          = ["Kapton", "Mylar", "CP1", "Teflon"]
ALTITUDES_KM       = [500.0, 550.0, 600.0, 650.0, 689.0, 725.0, 750.0, 800.0]
BASE_SAIL_AREA     = 4.0               # m^2
BASE_INCLINATION   = 98.2              # deg (SSO)
BASE_LAUNCH_DATE   = (2017, 5, 4)      # Epoch
MAX_DURATION_YEARS = 12.0              # Cutoff window
BASE_GRAVITY_ORDER = 10                # Full 10x10 EGM96 spherical harmonics
RKF_TOLERANCE      = 1e-10             # Supercomputer RKF45 precision
GRID_DT_DAYS       = 1.0
GRID_N_LAT         = 37
GRID_N_LST         = 24
# =========================================================================


def main():
    gpu_dir = os.path.dirname(os.path.abspath(__file__))
    repo_root = os.path.dirname(gpu_dir)
    so_path = compile_cuda_if_needed(gpu_dir)

    lib = ctypes.CDLL(so_path)
    lib.launch_rkf45_batch.restype = ctypes.c_int
    lib.launch_rkf45_batch.argtypes = [
        ctypes.c_int, ctypes.POINTER(RunConfig),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_float),
        ctypes.POINTER(ctypes.c_float), ctypes.POINTER(ctypes.c_float),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]

    jd0 = datetime_to_jd(*BASE_LAUNCH_DATE)
    grid = build_or_load_atmo_grid(
        repo_root, jd0, MAX_DURATION_YEARS,
        dt_days=GRID_DT_DAYS, n_lat=GRID_N_LAT, n_lst=GRID_N_LST
    )
    inc = math.radians(BASE_INCLINATION)

    meta = []
    for sat in SATELLITES:
        for mat in MATERIALS:
            for alt in ALTITUDES_KM:
                meta.append((sat, mat, alt))

    n_runs = len(meta)
    configs = (RunConfig * n_runs)()

    for i, (sat, mat, h) in enumerate(meta):
        sc = get_spacecraft_params(sat, None, BASE_SAIL_AREA, mat)
        r_eq = RE_KM + h
        v_mag = math.sqrt(MU_KM3_S2 / r_eq) * (1.0 + 0.398 * J2 * ((RE_KM / r_eq) ** 2) * (math.sin(inc) ** 2))
        c = configs[i]
        c.r0[0], c.r0[1], c.r0[2] = r_eq, 0.0, 0.0
        c.v0[0], c.v0[1], c.v0[2] = 0.0, v_mag * math.cos(inc), v_mag * math.sin(inc)
        c.jd0 = jd0
        c.tf_sec = MAX_DURATION_YEARS * 365.25 * 86400.0
        c.tol = RKF_TOLERANCE
        c.mass = sc["mass"]
        c.dI_gg = sc["dI_gg"]
        c.face_x, c.face_y, c.face_z = sc["face_x"], sc["face_y"], sc["face_z"]
        c.Cr = sc["Cr"]
        c.sail_area0 = sc["sail_area"]
        c.E_eff = sc["E_mod"]
        c.uv_darkening = sc["uv_darkening"]
        c.atox_rate_coeff = -sc["sail_area"] * (1e-6 * sc["atox_yield"] / sc["thickness"])
        c.weather_mult = 1.0
        c.m_dipole = 0.08 * (sc["mass"] / 3.75)
        c.r_cp = 0.17
        c.dihedral_factor = 0.90
        c.k_warp = 2.0e6
        c.tau_capture_mult = 3.0
        c.polar_lib_amp = 0.11
        c.srp_base_frac = 0.40
        c.cd_nom = 2.2
        c.aerostable = 1
        c.gravity_order = BASE_GRAVITY_ORDER

    out_deorbit = np.zeros(n_runs, dtype=np.float64)
    print(f"[DGX H100 SWEEP] Launching {n_runs} parametric combinations simultaneously on H100 GPU...")
    t0 = time.time()
    rc = lib.launch_rkf45_batch(
        n_runs, configs,
        grid["n_days"], grid["n_alt"], grid["n_lat"], grid["n_lst"],
        grid["jd0"], grid["dt_days"],
        grid["alt_nodes"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        grid["rho_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["temp_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["no_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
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
    ax.set_title("FCC 5-Year Compliance Envelope Across CubeSat Form Factors (DGX H100)")
    ax.set_xlabel("Initial Deployment Altitude (km)")
    ax.set_ylabel("Deorbit Lifetime (Years)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.savefig(os.path.join(out_dir, "DGX_FCC_5Yr_Compliance_Curves.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"[DGX OUTPUT] Saved compliance matrix & plot to {out_dir}")


if __name__ == "__main__":
    main()
