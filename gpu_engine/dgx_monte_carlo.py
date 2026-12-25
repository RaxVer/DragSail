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
# 1. BASELINE CONFIGURATION HEADER (100% EDITABLE — NOTHING HARDCODED)
# =========================================================================
MISSION_NAME         = "CanX-7 (UTIAS-SFL)"
ACTUAL_FLIGHT_DAYS   = 1813.0           # Reference only (does NOT affect physics)

BASE_ALTITUDE        = 689.0            # Initial deployment altitude (km)
BASE_INCLINATION     = 98.2             # Orbital inclination (deg)
BASE_SATELLITE       = "3U"             # Form factor: "1U", "3U", "6U", "12U"
BASE_MASS            = 3.75             # Total satellite mass (kg)
BASE_AREA            = 4.0              # Deployed drag sail area (m^2)
BASE_MATERIAL        = "Kapton"         # Material: "Kapton", "Mylar", "CP1", "Teflon"
BASE_FILM_THICK_M    = None             # Override thickness (m), or None for material default
BASE_ATTITUDE_MODE   = "aerostable"     # "aerostable" or "tumbling"
BASE_LAUNCH_DATE     = (2017, 5, 4)     # Deployment epoch (Year, Month, Day) UTC
MAX_DURATION_YEARS   = 7.0              # Maximum simulation window (years)
BASE_GRAVITY_ORDER   = 10               # Full EGM96 degree & order (2..10)
RKF_TOLERANCE        = 1e-10            # Adaptive RKF45 tolerance

# Spacecraft & Sail Physics Parameters (previously hardcoded — now fully editable!)
BASE_R_CP_M          = 0.17             # CoM-to-CoP lever arm (m) [CanX-7: 0.17 | InflateSail: 1.0]
BASE_DIHEDRAL_FACTOR = 0.90             # 4-panel cant/crease projection factor [0.0..1.0]
BASE_K_WARP          = 2.0e6            # Membrane billowing stiffness factor
BASE_M_DIPOLE        = None             # Residual magnetic dipole (A*m^2), or None = 0.08*(m/3.75)
BASE_TAU_CAP_MULT    = 3.0              # Quadratic rotational-energy capture barrier multiplier
BASE_POLAR_LIB_AMP   = 0.11             # High-latitude polar magnetic pitching amplitude
BASE_SRP_BASE_FRAC   = 0.40             # Secular SRP angular momentum storage fraction
BASE_CD_NOM          = 2.2              # Nominal C_D used in torque equilibrium solver

# High-Definition 4D NRLMSISE-00 Atmospheric Tensor Dimensions
GRID_DT_DAYS         = 1.0              # Temporal grid cadence (days; matches exact 1-day NOAA)
GRID_N_LAT           = 37               # Latitude resolution (37 = every 5 deg)
GRID_N_LST           = 24               # Local Solar Time resolution (24 = every 1 hr)

# Monte Carlo 1-Sigma Dispersions (0.0 = exact deterministic verification)
SIGMA_ALTITUDE_KM    = 0.0
SIGMA_STIFFNESS_PCT  = 0.0
SIGMA_WEATHER_PCT    = 0.0

# DGX H100 Batch Settings
N_RUNS               = 100              # Simultaneous trajectories on H100 GPU
N_SAMPLES_PLOT       = 1500             # Logged trajectory points per run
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
        ("r_cp", ctypes.c_double),
        ("dihedral_factor", ctypes.c_double),
        ("k_warp", ctypes.c_double),
        ("tau_capture_mult", ctypes.c_double),
        ("polar_lib_amp", ctypes.c_double),
        ("srp_base_frac", ctypes.c_double),
        ("cd_nom", ctypes.c_double),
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
    grid = build_or_load_atmo_grid(
        repo_root, jd0, MAX_DURATION_YEARS,
        dt_days=GRID_DT_DAYS, n_lat=GRID_N_LAT, n_lst=GRID_N_LST
    )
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
        film_thick = BASE_FILM_THICK_M if BASE_FILM_THICK_M is not None else sc["thickness"]
        m_dip = BASE_M_DIPOLE if BASE_M_DIPOLE is not None else (0.08 * (sc["mass"] / 3.75))
        c.atox_rate_coeff = -sc["sail_area"] * (1e-6 * sc["atox_yield"] / film_thick)
        c.weather_mult = weath_m
        c.m_dipole = m_dip
        c.r_cp = BASE_R_CP_M
        c.dihedral_factor = BASE_DIHEDRAL_FACTOR
        c.k_warp = BASE_K_WARP
        c.tau_capture_mult = BASE_TAU_CAP_MULT
        c.polar_lib_amp = BASE_POLAR_LIB_AMP
        c.srp_base_frac = BASE_SRP_BASE_FRAC
        c.cd_nom = BASE_CD_NOM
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

    print("=" * 68)
    print(f"DGX H100 BATCH COMPLETE in {elapsed:.2f} seconds ({N_RUNS} simultaneous runs)")
    print("=" * 68)
    mean_yrs = float(np.mean(out_deorbit))
    spread_yrs = float(np.max(out_deorbit) - np.min(out_deorbit))
    ref_yrs = ACTUAL_FLIGHT_DAYS / 365.25
    err_pct = 100.0 * (mean_yrs - ref_yrs) / ref_yrs
    print(f"Mission                 : {MISSION_NAME}")
    print(f"Mean Deorbit Time       : {mean_yrs:.6f} years ({mean_yrs * 365.25:.2f} days)")
    print(f"Std Dev Deorbit Time    : {np.std(out_deorbit, ddof=1) if N_RUNS > 1 else 0.0:.6f} years")
    print(f"Max Thread-to-Thread Δ  : {spread_yrs:.12e} years (0.0 = bit-exact determinism)")
    print(f"95% Confidence Bounds   : {np.percentile(out_deorbit, 2.5):.6f} to {np.percentile(out_deorbit, 97.5):.6f} years")
    print(f"Flight Benchmark Ref    : {ref_yrs:.6f} years ({ACTUAL_FLIGHT_DAYS:.2f} days)")
    print(f"Signed Benchmark Err    : {(mean_yrs - ref_yrs)*365.25:+.2f} days ({err_pct:+.3f}%)")
    print(f"Initial A_eff -> Peak   : {out_aeff[0, 0]:.3f} m^2 -> {np.max(out_aeff[0]):.3f} m^2")
    print(f"Final Sail Area (ATOX)  : {out_area[0, -1]:.6f} m^2")
    print("=" * 68)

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
