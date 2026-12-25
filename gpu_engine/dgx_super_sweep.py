"""
dgx_super_sweep.py
==================
MAXIMUM H100 SATURATION SWEEP (ALL 60 SMs ACTIVE).
Evaluates 2,400+ simultaneous 14-DOF RKF45 trajectories across:
  - 4 CubeSat form factors (1U, 3U, 6U, 12U)
  - 4 Sail materials (Kapton, Mylar, CP1, Teflon)
  - 5 Sail areas (1.0, 2.0, 4.0, 6.0, 10.0 m^2)
  - 15 Initial altitudes (450 to 870 km, 30 km steps)
  - 2 Attitude regimes (aerostable, tumbling)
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
from physics_config import RE_KM, MU_KM3_S2, J2, datetime_to_jd, get_spacecraft_params
from atmo_grid_builder import build_or_load_atmo_grid
from dgx_monte_carlo import RunConfig, compile_cuda_if_needed

# =========================================================================
# 1. FULL H100 SUPER-SWEEP CONFIGURATION HEADER (EDITABLE — ZERO LIMITERS)
# =========================================================================
SATELLITES         = ["1U", "3U", "6U", "12U"]
MATERIALS          = ["Kapton", "Mylar", "CP1", "Teflon"]
SAIL_AREAS_M2      = [1.0, 2.0, 4.0, 6.0, 10.0]
ALTITUDES_KM       = [450.0 + 30.0 * k for k in range(15)]   # 450..870 km
ATTITUDE_MODES     = ["aerostable", "tumbling"]
BASE_INCLINATION   = 98.2                                     # deg (SSO)
BASE_LAUNCH_DATE   = (2017, 5, 4)                             # Reuses cached May 2017 HD grid!
MAX_DURATION_YEARS = 7.0                                      # Reuses cached 7-yr HD grid instantly!
BASE_GRAVITY_ORDER = 10                                       # Full 10x10 EGM96
RKF_TOLERANCE      = 1e-10                                    # Supercomputer FP64 precision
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

    meta = [
        (sat, mat, area, alt, mode)
        for sat in SATELLITES
        for mat in MATERIALS
        for area in SAIL_AREAS_M2
        for alt in ALTITUDES_KM
        for mode in ATTITUDE_MODES
    ]
    n_runs = len(meta)
    configs = (RunConfig * n_runs)()

    for i, (sat, mat, area, h, mode) in enumerate(meta):
        sc = get_spacecraft_params(sat, None, area, mat)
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
        c.aerostable = 1 if mode == "aerostable" else 0
        c.gravity_order = BASE_GRAVITY_ORDER

    out_deorbit = np.zeros(n_runs, dtype=np.float64)
    print(f"[H100 SUPER-SWEEP] Launching {n_runs} simultaneous 14-DOF RKF45 trajectories across ALL SMs...")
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
            "Attitude_Mode": mode,
            "Deorbit_Years": round(float(yrs), 5),
            "Deorbit_Days": round(float(yrs * 365.25), 2),
            "FCC_5Yr_Compliant": bool(yrs <= 5.0),
        }
        for (sat, mat, area, alt, mode), yrs in zip(meta, out_deorbit)
    ])
    out_dir = os.path.join(gpu_dir, "results")
    os.makedirs(out_dir, exist_ok=True)
    csv_path = os.path.join(out_dir, "H100_FCC_5Yr_SuperSweep_2400.csv")
    df.to_csv(csv_path, index=False)

    # Generate 2x2 publication-grade FCC 5-year compliance heatmap atlas (Kapton, aerostable)
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5), dpi=300, sharex=True, sharey=True)
    for ax, sat in zip(axes.ravel(), SATELLITES):
        sub = df[(df["Satellite"] == sat) & (df["Material"] == "Kapton") & (df["Attitude_Mode"] == "aerostable")]
        piv = sub.pivot(index="Sail_Area_m2", columns="Altitude_km", values="Deorbit_Years")
        im = ax.imshow(piv.values, aspect="auto", origin="lower", cmap="RdYlGn_r", vmin=0.5, vmax=7.0)
        ax.set_xticks(range(len(piv.columns)))
        ax.set_xticklabels([f"{int(c)}" for c in piv.columns], rotation=45, fontsize=8)
        ax.set_yticks(range(len(piv.index)))
        ax.set_yticklabels([f"{r:g}" for r in piv.index], fontsize=9)
        ax.set_title(f"{sat} CubeSat (Aluminized Kapton, Aerostable)", fontweight="bold")
        for iy in range(len(piv.index)):
            for ix in range(len(piv.columns)):
                val = piv.values[iy, ix]
                lbl = f"{val:.1f}" if val < MAX_DURATION_YEARS - 0.05 else f">{MAX_DURATION_YEARS:.0f}"
                ax.text(ix, iy, lbl, ha="center", va="center", fontsize=6.5, color="black")
    fig.supxlabel("Initial Deployment Altitude (km)", fontsize=12)
    fig.supylabel("Deployed Drag Sail Area (m$^2$)", fontsize=12)
    fig.suptitle("FCC 5-Year Deorbit Compliance Atlas — 2,400-Run H100 Digital Twin", fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0.02, 0.92, 0.96])
    cbar_ax = fig.add_axes([0.935, 0.15, 0.02, 0.7])
    fig.colorbar(im, cax=cbar_ax, label="Deorbit Lifetime (Years)")
    fig.savefig(os.path.join(out_dir, "H100_FCC_5Yr_Compliance_Atlas.png"), dpi=300)
    plt.close(fig)
    print(f"[H100 OUTPUT] Saved {csv_path} & H100_FCC_5Yr_Compliance_Atlas.png")


if __name__ == "__main__":
    main()
