"""
dgx_monte_carlo.py
==================
NVIDIA H100 GPU-Accelerated First-Principles Coupled 14-DOF DragSail Launcher.
Edit ONLY the Baseline Configuration Header below to customize any mission or Monte Carlo batch.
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
    RE_KM, MU_KM3_S2, J2, datetime_to_jd,
    get_spacecraft_params, compute_initial_attitude_quat,
)
from atmo_grid_builder import build_or_load_atmo_grid
from damage_models import apply_damage_to_config

# =========================================================================
# 1. BASELINE CONFIGURATION HEADER (100% EDITABLE — ZERO MAGIC THRESHOLDS)
# =========================================================================
MISSION_NAME         = "InflateSail (Surrey/QB50)"
ACTUAL_FLIGHT_DAYS   = 72.0                  # Reference only (does NOT affect physics)

BASE_ALTITUDE        = 505.0                 # Initial mean orbital altitude a0 - Re (km)
BASE_INCLINATION     = 97.44                 # Orbital inclination (deg)
BASE_SATELLITE       = "3U"                  # Form factor: "1U", "3U", "6U", "12U"
BASE_MASS            = 3.2                   # Total satellite mass (kg)
BASE_AREA            = 9.61                  # Exact 3.1m x 3.1m deployed drag sail area (m^2)
BASE_MATERIAL        = "PEN"                 # Material: "Kapton", "Mylar", "CP1", "Teflon", "PEN"
BASE_FILM_THICK_M    = None                  # Override thickness (m), or None for material default (PEN: 12.0e-6)
BASE_LAUNCH_DATE     = (2017, 6, 23)         # Deployment epoch (Year, Month, Day) UTC
MAX_DURATION_YEARS   = 0.50                  # Simulation window (years; 0.5 yr = 183 days for fast grid build)
BASE_GRAVITY_ORDER   = 10                    # Full EGM96 degree & order (2..10)
RKF_TOLERANCE        = 1e-10                 # Adaptive RKF45 error tolerance

# Coupled 6-DOF Attitude & Structural Physics Parameters (100% First-Principles)
BASE_R_CP_M          = 1.0                   # CoM-to-sail-plane aft distance (m) [CanX-7: 0.17 | InflateSail: 1.0]
BASE_SAIL_CANT_DEG   = 5.0                   # Shuttlecock backward boom sweep / dihedral angle (deg)
BASE_CREASE_FACTOR   = 0.94                  # Folding-crease / seam geometric planform efficiency [0..1]
BASE_QUAD_ASYM       = 0.01                  # Inter-quadrant wrinkle/tension asymmetry (~1%, Cotten et al. 2017)
BASE_K_WARP          = 2.0e6                 # Membrane dynamic-pressure billowing compliance factor
BASE_ALPHA_ACC       = 0.93                  # Moe & Moe (2005) thermal energy accommodation coefficient [0..1]
BASE_M_DIPOLE        = None                  # Residual magnetic dipole (A*m^2), or None = 0.08*(m/3.75)
BASE_K_EDDY          = 20.0                  # 6061-T6 Al chassis Foucault eddy-current tensor coeff (N*m*s/T^2)
BASE_C_STRUCT        = 1.0e-7                # Viscoelastic boom/mast structural damping (N*m*s/rad)
BASE_INIT_EULER_DEG  = (75.0, 40.0, -30.0)   # Deployment attitude offset wrt wind triad (roll, pitch, yaw deg)
BASE_W0_DEG_S        = (-3.4, 1.5, 1.2)      # Post-deployment body angular rates (Underwood et al. 2019: -3.4 deg/s X-spin)

# Structural Foil-Tearing / Asymmetric Quadrant Damage (modular: see damage_models.py)
BASE_DAMAGE_PROFILE  = "intact"              # "intact", "pwsat2_day3_thermal", "single_quad_loss", "symmetric_half_tear"
BASE_TEAR_TIME_DAYS  = None                  # Optional override (days; None = use profile default, < 0 = intact)
BASE_QUAD_TEAR_FRAC  = None                  # Optional override (4-tuple Q0..Q3 loss [0..1]; None = use profile)

# High-Definition 4-Channel Multi-Species Thermospheric Tensor Dimensions
ATMO_MODEL           = "nrlmsis21"           # "nrlmsis21" (USNRL 2023, default) or "nrlmsise00" (legacy)
GRID_DT_DAYS         = 1.0                   # Temporal cadence (days; matches exact 1-day NOAA database)
GRID_N_LAT           = 37                    # Geodetic latitude nodes (37 = every 5 deg)
GRID_N_LST           = 24                    # Local Solar Time nodes (24 = every 1 hr)

# Monte Carlo 1-Sigma Dispersions (0.0 = exact deterministic verification)
SIGMA_ALTITUDE_KM    = 0.0
SIGMA_STIFFNESS_PCT  = 0.0
SIGMA_WEATHER_PCT    = 0.0
SIGMA_W0_DEG_S       = 0.0

# DGX H100 Batch Settings
N_RUNS               = 100                   # Simultaneous 14-DOF trajectories on H100 GPU
N_SAMPLES_PLOT       = 1500                  # Logged trajectory points per run
# =========================================================================


class RunConfig(ctypes.Structure):
    _fields_ = [
        ("r0", ctypes.c_double * 3),
        ("v0", ctypes.c_double * 3),
        ("q0", ctypes.c_double * 4),
        ("w0", ctypes.c_double * 3),
        ("jd0", ctypes.c_double),
        ("tf_sec", ctypes.c_double),
        ("tol", ctypes.c_double),
        ("mass", ctypes.c_double),
        ("I_xx", ctypes.c_double),
        ("I_yy", ctypes.c_double),
        ("I_zz", ctypes.c_double),
        ("x_bus", ctypes.c_double),
        ("face_x", ctypes.c_double),
        ("face_y", ctypes.c_double),
        ("face_z", ctypes.c_double),
        ("sail_area0", ctypes.c_double),
        ("E_eff", ctypes.c_double),
        ("rho_spec", ctypes.c_double),
        ("rho_diff", ctypes.c_double),
        ("trans", ctypes.c_double),
        ("uv_darkening", ctypes.c_double),
        ("atox_rate_coeff", ctypes.c_double),
        ("weather_mult", ctypes.c_double),
        ("m_dipole", ctypes.c_double),
        ("r_cp", ctypes.c_double),
        ("sail_cant_rad", ctypes.c_double),
        ("crease_factor", ctypes.c_double),
        ("quad_asym", ctypes.c_double),
        ("k_warp", ctypes.c_double),
        ("alpha_acc", ctypes.c_double),
        ("k_eddy", ctypes.c_double),
        ("c_struct", ctypes.c_double),
        ("tear_time_sec", ctypes.c_double),
        ("quad_tear_frac", ctypes.c_double * 4),
        ("gravity_order", ctypes.c_int),
    ]


def compile_cuda_if_needed(gpu_dir: str) -> str:
    cu_path = os.path.join(gpu_dir, "dgx_cuda_solver.cu")
    cuh_path = os.path.join(gpu_dir, "damage_kernel.cuh")
    so_path = os.path.join(gpu_dir, "libdgx_cuda.so")
    src_mtime = max(
        os.path.getmtime(cu_path),
        os.path.getmtime(cuh_path) if os.path.exists(cuh_path) else 0.0,
    )
    if not os.path.exists(so_path) or src_mtime > os.path.getmtime(so_path):
        print("[DGX NVCC] Compiling coupled 14-DOF dgx_cuda_solver.cu for NVIDIA H100 (sm_90)...")
        cmd = ["nvcc", "-O3", "-arch=sm_90", "-shared", "-Xcompiler", "-fPIC", "-I", gpu_dir, cu_path, "-o", so_path]
        subprocess.run(cmd, check=True)
        print("[DGX NVCC] Compilation successful:", so_path)
    return so_path


def bind_cuda_library(so_path: str):
    lib = ctypes.CDLL(so_path)
    lib.launch_rkf45_batch.restype = ctypes.c_int
    lib.launch_rkf45_batch.argtypes = [
        ctypes.c_int, ctypes.POINTER(RunConfig),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_float),
        ctypes.POINTER(ctypes.c_float), ctypes.POINTER(ctypes.c_float),
        ctypes.POINTER(ctypes.c_float),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    return lib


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
    sc = get_spacecraft_params(
        BASE_SATELLITE, BASE_MASS, BASE_AREA, BASE_MATERIAL,
        r_cp_m=BASE_R_CP_M, film_thick_override=BASE_FILM_THICK_M
    )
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
        w_disp = SIGMA_W0_DEG_S * rng.standard_normal(3)
        alt_vars[i] = alt_var
        warp_mults[i] = warp_m
        weath_mults[i] = weath_m

        h = BASE_ALTITUDE + alt_var
        r_eq = RE_KM + h
        # Exact analytical Brouwer first-order J2 ascending-node velocity so <r - Re> == h for any inclination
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
        c.w0[0] = math.radians(BASE_W0_DEG_S[0] + w_disp[0])
        c.w0[1] = math.radians(BASE_W0_DEG_S[1] + w_disp[1])
        c.w0[2] = math.radians(BASE_W0_DEG_S[2] + w_disp[2])
        c.jd0 = jd0
        c.tf_sec = MAX_DURATION_YEARS * 365.25 * 86400.0
        c.tol = RKF_TOLERANCE
        c.mass = sc["mass"]
        c.I_xx, c.I_yy, c.I_zz = sc["I_xx"], sc["I_yy"], sc["I_zz"]
        c.x_bus = sc["x_bus"]
        c.face_x, c.face_y, c.face_z = sc["face_x"], sc["face_y"], sc["face_z"]
        c.sail_area0 = sc["sail_area"]
        c.E_eff = sc["E_mod"] * warp_m
        c.rho_spec = sc["rho_spec"]
        c.rho_diff = sc["rho_diff"]
        c.trans = sc["trans"]
        c.uv_darkening = sc["uv_darkening"]
        c.atox_rate_coeff = -sc["sail_area"] * (1e-6 * sc["atox_yield"] / sc["thickness"])
        c.weather_mult = weath_m
        c.m_dipole = BASE_M_DIPOLE if BASE_M_DIPOLE is not None else (0.08 * (sc["mass"] / 3.75))
        c.r_cp = BASE_R_CP_M
        c.sail_cant_rad = math.radians(BASE_SAIL_CANT_DEG)
        c.crease_factor = BASE_CREASE_FACTOR
        c.quad_asym = BASE_QUAD_ASYM
        c.k_warp = BASE_K_WARP
        c.alpha_acc = BASE_ALPHA_ACC
        c.k_eddy = BASE_K_EDDY
        c.c_struct = BASE_C_STRUCT
        apply_damage_to_config(c, BASE_DAMAGE_PROFILE, BASE_TEAR_TIME_DAYS, BASE_QUAD_TEAR_FRAC)
        c.gravity_order = BASE_GRAVITY_ORDER

    out_deorbit = np.zeros(N_RUNS, dtype=np.float64)
    out_t = np.zeros((N_RUNS, N_SAMPLES_PLOT), dtype=np.float64)
    out_alt = np.zeros((N_RUNS, N_SAMPLES_PLOT), dtype=np.float64)
    out_area = np.zeros((N_RUNS, N_SAMPLES_PLOT), dtype=np.float64)
    out_aeff = np.zeros((N_RUNS, N_SAMPLES_PLOT), dtype=np.float64)

    print(
        f"[DGX H100] Launching {N_RUNS} coupled 14-DOF Newton-Euler RKF45 trajectories "
        f"(I=[{sc['I_xx']:.3f}, {sc['I_yy']:.3f}, {sc['I_zz']:.3f}] kg*m^2, tol={RKF_TOLERANCE:.0e})..."
    )
    t_start = time.time()
    rc = lib.launch_rkf45_batch(
        N_RUNS, configs,
        grid["n_days"], grid["n_alt"], grid["n_lat"], grid["n_lst"],
        grid["jd0"], grid["dt_days"],
        grid["alt_nodes"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        grid["rho_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["temp_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["no_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["rspec_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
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
    print(f"Inertia Tensor [Ixx,Iyy]: [{sc['I_xx']:.4f}, {sc['I_yy']:.4f}, {sc['I_zz']:.4f}] kg*m^2")
    print(f"Mean Deorbit Time       : {mean_yrs:.6f} years ({mean_yrs * 365.25:.2f} days)")
    print(f"Std Dev Deorbit Time    : {np.std(out_deorbit, ddof=1) if N_RUNS > 1 else 0.0:.6f} years")
    print(f"Max Thread-to-Thread Δ  : {spread_yrs:.12e} years (0.0 = bit-exact determinism)")
    print(f"95% Confidence Bounds   : {np.percentile(out_deorbit, 2.5):.6f} to {np.percentile(out_deorbit, 97.5):.6f} years")
    print(f"Flight Benchmark Ref    : {ref_yrs:.6f} years ({ACTUAL_FLIGHT_DAYS:.2f} days)")
    print(f"Signed Benchmark Err    : {(mean_yrs - ref_yrs)*365.25:+.2f} days ({err_pct:+.3f}%)")
    active_mask = out_alt[0] > 100.0
    aeff_active = out_aeff[0][active_mask] if np.any(active_mask) else out_aeff[0]
    print(f"Initial A_eff -> Mean   : {out_aeff[0, 0]:.3f} m^2 -> {np.mean(aeff_active):.3f} m^2 (Peak {np.max(aeff_active):.3f} m^2, above 100 km)")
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

    # 1. WGS-84 Geodetic Altitude Decay Plot (300 DPI)
    fig, ax = plt.subplots(figsize=(9, 6), dpi=300)
    for i in range(N_RUNS):
        ax.plot(out_t[i], out_alt[i], color="blue", alpha=0.25, linewidth=0.7)
    ax.set_title(f"DGX H100 Coupled 14-DOF ({N_RUNS} Runs): WGS-84 Geodetic Altitude ({BASE_SATELLITE}, {BASE_MATERIAL}, {int(round(BASE_ALTITUDE))} km)")
    ax.set_xlabel("Time (Years)")
    ax.set_ylabel("WGS-84 Geodetic Altitude (km)")
    ax.grid(True, alpha=0.3)
    fig.savefig(prefix + "_Altitude.png", bbox_inches="tight", dpi=300)
    plt.close(fig)

    # 2. Dual-Panel Membrane Health (ATOX) & Coupled 6-DOF Effective Drag Area (A_eff) Plot (300 DPI)
    fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.5), dpi=300)
    for i in range(N_RUNS):
        ax1.plot(out_t[i], out_area[i], color="#d91a1a", alpha=0.30, linewidth=0.7)
        ax2.plot(out_t[i], out_aeff[i], color="#008c40", alpha=0.30, linewidth=0.7)
    ax1.set_title(f"Physical Membrane Health (Kinetic ATOX Erosion)\n({BASE_SATELLITE}, {BASE_MATERIAL}, {int(round(BASE_ALTITUDE))} km)")
    ax1.set_xlabel("Time (Years)")
    ax1.set_ylabel("Un-eroded Membrane Area (m$^2$)")
    ax1.grid(True, alpha=0.3)

    ax2.set_title(f"Coupled 6-DOF Quaternion Effective Drag Area ($A_{{eff}}$)\n({BASE_SATELLITE} - Exact Newton-Euler Dynamics)")
    ax2.set_xlabel("Time (Years)")
    ax2.set_ylabel("Effective Wind-Projected Area (m$^2$)")
    ax2.grid(True, alpha=0.3)
    fig2.savefig(prefix + "_Area.png", bbox_inches="tight", dpi=300)
    plt.close(fig2)
    print(f"[DGX OUTPUT] Saved CSV, NPZ, _Altitude.png, and dual-panel _Area.png to {out_dir}")


if __name__ == "__main__":
    main()
