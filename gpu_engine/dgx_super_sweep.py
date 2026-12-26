"""
dgx_super_sweep.py
==================
MAXIMUM H100 SATURATION SWEEP (ALL 60/60 SMs ACTIVE — COUPLED 14-DOF NEWTON-EULER).
Evaluates all combinations of:
  - 3 CubeSat form factors (3U, 6U, 12U)
  - 5 Sail materials (Kapton, Mylar, CP1, Teflon, PEN)
  - 7 Sail areas (1.0, 2.0, 4.0, 5.0, 6.0, 8.0, 10.0 m^2)
  - 21 Initial altitudes (300 to 800 km, 25 km steps)
Total = 2,205 trajectories with:
  - Analytical lower-bound pre-filter (skips physically impossible >8.5 yr runs)
  - 5.5-year cutoff window: <=5.0 yr "Compliant", 5.0-5.5 yr "To Be Reviewed", >5.5 yr "Non-Compliant"
  - Full 16-channel telemetry export (H100_SuperSweep_FlightLogs.npz + .bin + Meta CSV)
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
from dgx_monte_carlo import RunConfig, compile_cuda_if_needed

# =========================================================================
# 1. FULL H100 SUPER-SWEEP CONFIGURATION HEADER (EDITABLE)
# =========================================================================
SATELLITES          = ["3U", "6U", "12U"]
MATERIALS           = ["Kapton", "Mylar", "CP1", "Teflon", "PEN"]
SAIL_AREAS_M2       = [1.0, 2.0, 4.0, 5.0, 6.0, 8.0, 10.0]
ALTITUDES_KM        = [300.0 + 25.0 * k for k in range(21)]    # 300..800 km (25 km steps)
BASE_INCLINATION    = 98.2                                     # deg (SSO)
BASE_LAUNCH_DATE    = (2017, 5, 4)
GRID_CACHE_YEARS    = 7.0                                      # Reuses cached 7-yr NRLMSIS 2.1 grid!
MAX_DURATION_YEARS  = 5.5                                      # 5.0-5.5 yr flagged "To Be Reviewed"
LOWER_BOUND_SKIP_YR = 8.5                                      # Skip GPU if even 100%-locked upper-bound drag > 8.5 yr
BASE_GRAVITY_ORDER  = 10
RKF_TOLERANCE       = 1e-10
GRID_DT_DAYS        = 1.0
GRID_N_LAT          = 37
GRID_N_LST          = 24
N_SAMPLES_LOG       = 400                                      # High-res log points per GPU flight (16 channels each)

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

TELEMETRY_CHANNELS = [
    "t_days", "alt_geod_km", "lat_deg", "v_rel_ms",
    "rho_kg_m3", "T_atm_K", "nO_m3", "R_spec_loc",
    "area_m2", "aeff_m2", "wx_deg_s", "wy_deg_s",
    "wz_deg_s", "aoa_deg", "tau_aero_Nm", "tau_mag_Nm",
]
# =========================================================================


def bind_telemetry_library(so_path: str):
    lib = ctypes.CDLL(so_path)
    lib.launch_rkf45_batch_telemetry.restype = ctypes.c_int
    lib.launch_rkf45_batch_telemetry.argtypes = [
        ctypes.c_int, ctypes.POINTER(RunConfig),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_float),
        ctypes.POINTER(ctypes.c_float), ctypes.POINTER(ctypes.c_float),
        ctypes.POINTER(ctypes.c_float),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_float),
    ]
    return lib


def estimate_min_possible_deorbit_years(grid, alt_km: float, mass_kg: float, sail_area_m2: float) -> float:
    """
    Conservative analytical lower bound on deorbit lifetime assuming 100% wind-locked
    sail (A_eff = sail_area, C_D = 2.6) and peak 7-yr orbit-averaged density at alt_km.
    If even this extreme lower bound exceeds LOWER_BOUND_SKIP_YR, the mission cannot
    physically deorbit within 5.5 years.
    """
    ia = int(np.argmin(np.abs(grid["alt_nodes"] - alt_km)))
    # Orbit-averaged mean density across lat/LST, taking the 90th percentile across the 7-yr solar cycle
    rho_orbit_means = np.exp(grid["rho_grid"][:, ia, :, :]).mean(axis=(1, 2))
    rho_peak = float(np.percentile(rho_orbit_means, 90))
    r_m = (RE_KM + alt_km) * 1000.0
    v_ms = math.sqrt(MU_KM3_S2 / (RE_KM + alt_km)) * 1000.0
    H_m = 65000.0  # conservative thermospheric scale height for 500-800 km
    dadt_ms = rho_peak * v_ms * (2.6 * sail_area_m2 / mass_kg) * r_m
    if dadt_ms <= 0.0:
        return 1e6
    t_sec = H_m / dadt_ms
    return t_sec / (365.25 * 86400.0)


def main():
    gpu_dir = os.path.dirname(os.path.abspath(__file__))
    repo_root = os.path.dirname(gpu_dir)
    so_path = compile_cuda_if_needed(gpu_dir)
    lib = bind_telemetry_library(so_path)

    jd0 = datetime_to_jd(*BASE_LAUNCH_DATE)
    grid = build_or_load_atmo_grid(
        repo_root, jd0, GRID_CACHE_YEARS,
        dt_days=GRID_DT_DAYS, n_lat=GRID_N_LAT, n_lst=GRID_N_LST,
        model_name="nrlmsis21",
    )
    inc = math.radians(BASE_INCLINATION)

    meta_all = [
        (sat, mat, area, alt)
        for sat in SATELLITES
        for mat in MATERIALS
        for area in SAIL_AREAS_M2
        for alt in ALTITUDES_KM
    ]

    # Pre-filter physically impossible combinations (>8.5 yr lower bound)
    gpu_indices = []
    skipped_indices = []
    sc_cache = {}
    for idx, (sat, mat, area, alt) in enumerate(meta_all):
        key = (sat, mat, area)
        if key not in sc_cache:
            sc_cache[key] = get_spacecraft_params(sat, None, area, mat, r_cp_m=BASE_R_CP_M)
        sc = sc_cache[key]
        t_lb = estimate_min_possible_deorbit_years(grid, alt, sc["mass"], area)
        if t_lb > LOWER_BOUND_SKIP_YR:
            skipped_indices.append((idx, t_lb))
        else:
            gpu_indices.append(idx)

    n_total = len(meta_all)
    n_gpu = len(gpu_indices)
    print(f"[PRE-FILTER] Total={n_total} | Launching on H100={n_gpu} | Skipped (lower-bound > {LOWER_BOUND_SKIP_YR} yr)={len(skipped_indices)}")

    configs = (RunConfig * n_gpu)()
    for g_i, orig_idx in enumerate(gpu_indices):
        sat, mat, area, h = meta_all[orig_idx]
        sc = sc_cache[(sat, mat, area)]
        r_eq = RE_KM + h
        v_mag = math.sqrt(MU_KM3_S2 / r_eq) * (
            1.0 + 0.75 * J2 * ((RE_KM / r_eq) ** 2) * (1.0 - 0.5 * (math.sin(inc) ** 2))
        )
        r0_vec = (r_eq, 0.0, 0.0)
        v0_vec = (0.0, v_mag * math.cos(inc), v_mag * math.sin(inc))
        q0_vec = compute_initial_attitude_quat(r0_vec, v0_vec, BASE_INIT_EULER_DEG)

        c = configs[g_i]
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

    out_deorbit_gpu = np.zeros(n_gpu, dtype=np.float64)
    out_telem16 = np.zeros((n_gpu, N_SAMPLES_LOG, 16), dtype=np.float32)

    print(f"[H100 SUPER-SWEEP] Launching {n_gpu} coupled 14-DOF trajectories (cutoff={MAX_DURATION_YEARS} yr, {N_SAMPLES_LOG} log pts x 16 channels)...")
    t0 = time.time()
    rc = lib.launch_rkf45_batch_telemetry(
        n_gpu, configs,
        grid["n_days"], grid["n_alt"], grid["n_lat"], grid["n_lst"],
        grid["jd0"], grid["dt_days"],
        grid["alt_nodes"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        grid["rho_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["temp_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["no_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        grid["rspec_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        N_SAMPLES_LOG,
        out_deorbit_gpu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_telem16.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
    )
    elapsed = time.time() - t0
    if rc != 0:
        raise RuntimeError(f"CUDA kernel failed with error code {rc}")
    print("=" * 72)
    print(f"H100 SUPER-SWEEP COMPLETE: {n_gpu} GPU + {len(skipped_indices)} pre-filtered = {n_total} missions in {elapsed:.2f} s!")
    print("=" * 72)

    deorbit_all = np.full(n_total, MAX_DURATION_YEARS, dtype=np.float64)
    gpu_flag = np.zeros(n_total, dtype=bool)
    for g_i, orig_idx in enumerate(gpu_indices):
        deorbit_all[orig_idx] = out_deorbit_gpu[g_i]
        gpu_flag[orig_idx] = True

    rows = []
    for idx, (sat, mat, area, alt) in enumerate(meta_all):
        yrs = float(deorbit_all[idx])
        if yrs <= 5.0:
            status = "Compliant"
        elif yrs < MAX_DURATION_YEARS - 1e-4:
            status = "To Be Reviewed"
        else:
            status = "Non-Compliant"
        rows.append({
            "Flight_ID": f"{sat}_{mat}_{area:g}m2_{int(alt)}km",
            "Satellite": sat,
            "Mass_kg": round(sc_cache[(sat, mat, area)]["mass"], 3),
            "Material": mat,
            "Sail_Area_m2": area,
            "Altitude_km": alt,
            "Deorbit_Years": round(yrs, 5),
            "Deorbit_Days": round(yrs * 365.25, 2),
            "FCC_Status": status,
            "FCC_5Yr_Compliant": bool(yrs <= 5.0),
            "Simulated_On_GPU": bool(gpu_flag[idx]),
        })
    df = pd.DataFrame(rows)
    out_dir = os.path.join(gpu_dir, "results")
    os.makedirs(out_dir, exist_ok=True)
    csv_path = os.path.join(out_dir, "H100_FCC_5Yr_SuperSweep.csv")
    df.to_csv(csv_path, index=False)

    # Save joint 16-channel telemetry dataset (.npz + raw .bin + flight index)
    gpu_flight_ids = np.array([rows[orig_idx]["Flight_ID"] for orig_idx in gpu_indices])
    npz_path = os.path.join(out_dir, "H100_SuperSweep_FlightLogs.npz")
    np.savez_compressed(
        npz_path,
        telemetry=out_telem16,
        channel_names=np.array(TELEMETRY_CHANNELS),
        flight_ids=gpu_flight_ids,
        deorbit_years=out_deorbit_gpu,
    )
    bin_path = os.path.join(out_dir, "H100_SuperSweep_FlightLogs.bin")
    out_telem16.tofile(bin_path)
    df_gpu = df[df["Simulated_On_GPU"]].reset_index(drop=True)
    df_gpu.to_csv(os.path.join(out_dir, "H100_SuperSweep_FlightLogs_Meta.csv"), index=False)

    # 3-panel FCC 5-Year Compliance Atlas (Kapton)
    n_sats = len(SATELLITES)
    fig, axes = plt.subplots(1, n_sats, figsize=(6.5 * n_sats, 5.8), dpi=300, sharey=True)
    axes_list = np.atleast_1d(axes).ravel()
    for ax, sat in zip(axes_list, SATELLITES):
        sub = df[(df["Satellite"] == sat) & (df["Material"] == "Kapton")]
        piv = sub.pivot(index="Sail_Area_m2", columns="Altitude_km", values="Deorbit_Years")
        im = ax.imshow(piv.values, aspect="auto", origin="lower", cmap="RdYlGn_r", vmin=0.1, vmax=MAX_DURATION_YEARS)
        ax.set_xticks(range(len(piv.columns)))
        ax.set_xticklabels([f"{int(c)}" for c in piv.columns], rotation=45, fontsize=7)
        ax.set_yticks(range(len(piv.index)))
        ax.set_yticklabels([f"{r:g}" for r in piv.index], fontsize=9)
        ax.set_title(f"{sat} CubeSat (Kapton, Coupled 14-DOF)", fontweight="bold")
        for iy in range(len(piv.index)):
            for ix in range(len(piv.columns)):
                val = piv.values[iy, ix]
                lbl = f"{val:.1f}" if val < MAX_DURATION_YEARS - 0.05 else f">{MAX_DURATION_YEARS:.1f}"
                ax.text(ix, iy, lbl, ha="center", va="center", fontsize=5.5, color="black")
    fig.supxlabel("Initial Deployment Altitude (km)", fontsize=12)
    fig.supylabel("Deployed Drag Sail Area (m$^2$)", fontsize=12)
    fig.suptitle(f"FCC 5-Year Deorbit Compliance Atlas — {n_total}-Run Coupled 14-DOF H100 (NRLMSIS 2.1)", fontsize=13.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0.03, 0.92, 0.93])
    cbar_ax = fig.add_axes([0.935, 0.16, 0.018, 0.68])
    fig.colorbar(im, cax=cbar_ax, label="Deorbit Lifetime (Years)")
    fig.savefig(os.path.join(out_dir, "H100_FCC_5Yr_Compliance_Atlas.png"), dpi=300)
    plt.close(fig)

    counts = df["FCC_Status"].value_counts().to_dict()
    print(f"[FCC SUMMARY] {counts}")
    print(f"[H100 OUTPUT] Saved {csv_path}, {npz_path}, {bin_path}, & H100_FCC_5Yr_Compliance_Atlas.png")


if __name__ == "__main__":
    main()
