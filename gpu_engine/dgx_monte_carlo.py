"""
dgx_monte_carlo.py
==================
NVIDIA H100 GPU-Accelerated 14-DOF DragSail Monte Carlo Launcher.
Edit ONLY the Baseline Configuration Header below to customize any campaign.
"""

import os
import sys
import math
import time
import ctypes
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from physics_config import (
    RE_KM, MU_KM3_S2, J2, datetime_to_jd, get_spacecraft_params
)
from atmo_grid_builder import build_or_load_atmo_grid

# =========================================================================
# 1. BASELINE CONFIGURATION HEADER (EDITABLE — ZERO LIMITERS)
# =========================================================================
BASE_ALTITUDE       = 689.0            # Initial deployment altitude (km)
BASE_INCLINATION    = 98.2             # Orbital inclination (deg) [CanX-7 SSO: 98.2]
BASE_SATELLITE      = "3U"             # Form factor: "1U", "3U", "6U", "12U"
BASE_MASS           = 3.75             # Total satellite mass (kg) [CanX-7: 3.75]
BASE_AREA           = 4.0              # Deployed drag sail area (m^2) [CanX-7: 4.0]
BASE_MATERIAL       = "Kapton"         # Sail material: "Kapton", "Mylar", "CP1", "Teflon"
BASE_ATTITUDE_MODE  = "aerostable"     # "aerostable" (First-Principles Torque Capture)
BASE_LAUNCH_DATE    = (2017, 5, 4)     # Sail deployment epoch (Year, Month, Day)
MAX_DURATION_YEARS  = 10.0             # Maximum simulation window (years)
BASE_GRAVITY_ORDER  = 4                # Zonal gravity order: 2 (J2) or 4 (J2+J3+J4)
RKF_TOLERANCE       = 1e-9             # RKF45 truncation tolerance (1e-9 = ~48 s step)

# Monte Carlo 1-Sigma Dispersions (Set all 3 to 0.0 for deterministic single-point test)
SIGMA_ALTITUDE_KM   = 1.5              # +/- 1.5 km deployment dispersion
SIGMA_STIFFNESS_PCT = 0.10             # +/- 10% membrane stiffness dispersion
SIGMA_WEATHER_PCT   = 0.05             # +/- 5% NRLMSISE-00 density dispersion

# DGX H100 Batch Settings (No Limiters!)
N_RUNS              = 200              # Simultaneous trajectories on H100 GPU
N_SAMPLES_PLOT      = 1000             # Logged trajectory points per run
# =========================================================================


class RunConfig(ctypes.Structure):
    _fields_ = [
        ("r0", ctypes.c_double * 3),
        ("v0", ctypes.c_double * 3),
        ("jd0", ctypes.c_double),
        ("tf_sec", ctypes.c_double),
        ("tol", ctypes.c_double),
        ("mass", ctypes.c_double),
        ("dI_gg", ctypes.c_double),
        ("face_x", ctypes.c_double),
        ("face_y", ctypes.c_double),
        ("face_z", ctypes.c_double),
        ("Cr", ctypes.c_double),
        ("sail_area0", ctypes.c_double),
        ("E_eff", ctypes.c_double),
        ("uv_darkening", ctypes.c_double),
        ("atox_rate_coeff", ctypes.c_double),
        ("weather_mult", ctypes.c_double),
        ("m_dipole", ctypes.c_double),
        ("aerostable", ctypes.c_int),
        ("gravity_order", ctypes.c_int),
    ]


def compile_cuda_if_needed(gpu_dir: str) -> str:
    cu_path = os.path.join(gpu_dir, "dgx_cuda_solver.cu")
    so_path = os.path.join(gpu_dir, "libdgx_cuda.so")
    if not os.path.exists(so_path) or os.path.getmtime(cu_path) > os.path.getmtime(so_path):
        print("[DGX NVCC] Compiling dgx_cuda_solver.cu for NVIDIA H100 (sm_90)...")
        cmd = ["nvcc", "-O3", "-arch=sm_90", "-shared", "-Xcompiler", "-fPIC", cu_path, "-o", so_path]
        subprocess.run(cmd, check=True)
        print("[DGX NVCC] Compilation successful:", so_path)
    return so_path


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
    grid = build_or_load_atmo_grid(repo_root, jd0, MAX_DURATION_YEARS, dt_days=1.0)
    sc = get_spacecraft_params(BASE_SATELLITE, BASE_MASS, BASE_AREA, BASE_MATERIAL)
    inc = math.radians(BASE_INCLINATION)

    configs = (RunConfig * N_RUNS)()
    alt_vars = np.zeros(N_RUNS)
    warp_mults = np.ones(N_RUNS)
    weath_mults = np.ones(N_RUNS)

    for i in range(N_RUNS):
        rng = np.random.Generator(np.random.MT19937(10000 + i + 1))
        alt_var = SIGMA_ALTITUDE_KM * rng.standard_normal()
        warp_m = 1.0 + SIGMA_STIFFNESS_PCT * rng.standard_normal()
        weath_m = 1.0 + SIGMA_WEATHER_PCT * rng.standard_normal()
        alt_vars[i] = alt_var
        warp_mults[i] = warp_m
        weath_mults[i] = weath_m

        h = BASE_ALTITUDE + alt_var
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
        c.E_eff = sc["E_mod"] * warp_m
        c.uv_darkening = sc["uv_darkening"]
        c.atox_rate_coeff = -sc["sail_area"] * (1e-6 * sc["atox_yield"] / sc["thickness"])
        c.weather_mult = weath_m
        c.m_dipole = 0.08 * (sc["mass"] / 3.75)
        c.aerostable = 1 if BASE_ATTITUDE_MODE.lower() == "aerostable" else 0
        c.gravity_order = BASE_GRAVITY_ORDER

    out_deorbit = np.zeros(N_RUNS, dtype=np.float64)
    out_t = np.zeros((N_RUNS, N_SAMPLES_PLOT), dtype=np.float64)
    out_alt = np.zeros((N_RUNS, N_SAMPLES_PLOT), dtype=np.float64)
    out_area = np.zeros((N_RUNS, N_SAMPLES_PLOT), dtype=np.float64)
    out_aeff = np.zeros((N_RUNS, N_SAMPLES_PLOT), dtype=np.float64)

    print(f"[DGX H100] Launching {N_RUNS} simultaneous 14-DOF RKF45 trajectories (tol={RKF_TOLERANCE:.0e})...")
    t_start = time.time()
    rc = lib.launch_rkf45_batch(
        N_RUNS, configs,
        grid["n_days"], grid["n_alt"], grid["n_lat"], grid["n_lst"],
        grid["jd0"], grid["dt_days"],
        grid["alt_nodes"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        grid["rho_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["temp_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["no_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        N_SAMPLES_PLOT,
        out_deorbit.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_alt.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_area.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_aeff.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    elapsed = time.time() - t_start
    if rc != 0:
        raise RuntimeError(f"CUDA kernel failed with error code {rc}")

    print("=" * 60)
    print(f"DGX H100 MONTE CARLO COMPLETE in {elapsed:.2f} seconds ({N_RUNS} runs)")
    print("=" * 60)
    print(f"Mean Deorbit Time     : {np.mean(out_deorbit):.4f} years ({np.mean(out_deorbit)*365.25:.1f} days)")
    print(f"Std Dev Deorbit Time  : {np.std(out_deorbit, ddof=1) if N_RUNS > 1 else 0.0:.4f} years")
    print(f"95% Confidence Bounds : {np.percentile(out_deorbit, 2.5):.4f} to {np.percentile(out_deorbit, 97.5):.4f} years")

    out_dir = os.path.join(gpu_dir, "results")
    os.makedirs(out_dir, exist_ok=True)
    prefix = os.path.join(out_dir, f"DGX_MC_{BASE_SATELLITE}_{BASE_MATERIAL}_{int(round(BASE_ALTITUDE))}km_{BASE_MASS:g}kg_N{N_RUNS}")

    df = pd.DataFrame({
        "Run_ID": np.arange(1, N_RUNS + 1),
        "Initial_Altitude_km": BASE_ALTITUDE + alt_vars,
        "Alt_Perturbation_km": alt_vars,
        "Stiffness_Multiplier": warp_mults,
        "Weather_Multiplier": weath_mults,
        "Deorbit_Time_Years": out_deorbit,
        "Deorbit_Time_Days": out_deorbit * 365.25,
    })
    df.to_csv(prefix + "_Summary.csv", index=False)
    np.savez(prefix + "_Results.npz", deorbit_years=out_deorbit, t=out_t, alt=out_alt, area=out_area, aeff=out_aeff)

    # 1. Altitude Decay Spaghetti Plot (300 DPI)
    fig, ax = plt.subplots(figsize=(9, 6), dpi=300)
    for i in range(N_RUNS):
        ax.plot(out_t[i], out_alt[i], color="blue", alpha=0.25, linewidth=0.7)
    ax.set_title(f"DGX H100 Monte Carlo ({N_RUNS} Runs): Altitude Decay ({BASE_SATELLITE}, {BASE_MATERIAL}, {int(round(BASE_ALTITUDE))} km)")
    ax.set_xlabel("Time (Years)")
    ax.set_ylabel("Altitude (km)")
    ax.grid(True, alpha=0.3)
    fig.savefig(prefix + "_Altitude.png", bbox_inches="tight", dpi=300)
    plt.close(fig)

    # 2. Dual-Panel Membrane Health (ATOX) & Effective Drag Area (A_eff) Plot (300 DPI)
    fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.5), dpi=300)
    for i in range(N_RUNS):
        ax1.plot(out_t[i], out_area[i], color="#d91a1a", alpha=0.30, linewidth=0.7)
        ax2.plot(out_t[i], out_aeff[i], color="#008c40", alpha=0.30, linewidth=0.7)
    ax1.set_title(f"Physical Membrane Health (ATOX Erosion)\n({BASE_SATELLITE}, {BASE_MATERIAL}, {int(round(BASE_ALTITUDE))} km)")
    ax1.set_xlabel("Time (Years)")
    ax1.set_ylabel("Un-eroded Membrane Area (m$^2$)")
    ax1.grid(True, alpha=0.3)

    ax2.set_title(f"Attitude-Projected Effective Drag Area ($A_{{eff}}$)\n({BASE_SATELLITE} - First-Principles Torque Capture)")
    ax2.set_xlabel("Time (Years)")
    ax2.set_ylabel("Effective Projected Drag Area (m$^2$)")
    ax2.grid(True, alpha=0.3)
    fig2.savefig(prefix + "_Area.png", bbox_inches="tight", dpi=300)
    plt.close(fig2)
    print(f"[DGX OUTPUT] Saved CSV, NPZ, _Altitude.png, and dual-panel _Area.png to {out_dir}")


if __name__ == "__main__":
    main()
