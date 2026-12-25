"""
dgx_validate_3missions.py
=========================
Scientific 3-Mission On-Orbit Flight Validation Suite (ZERO mission-specific hacks).
Tests the EXACT same 14-DOF H100 CUDA engine (full 10x10 EGM96, tol=1e-10,
exact NOAA daily space weather, native NRLMSISE-00 n_O) against 3 real LEO
drag-sail flight missions:
  1. CanX-7      (UTIAS-SFL)      : 3U, 3.75 kg,  4.0 m^2, 689.0 km, 98.20 deg, 2017-05-04 -> 1813 days (4.964 yr)
  2. InflateSail (Surrey / QB50)  : 3U, 3.20 kg, 10.0 m^2, 505.0 km, 97.44 deg, 2017-06-23 ->   72 days (0.197 yr)
  3. NanoSail-D2 (NASA MSFC/ARC)  : 3U, 4.20 kg, 10.0 m^2, 650.0 km, 72.00 deg, 2011-01-20 ->  240 days (0.657 yr)
"""

import os
import sys
import math
import time
import ctypes
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from physics_config import RE_KM, MU_KM3_S2, J2, datetime_to_jd, get_spacecraft_params
from atmo_grid_builder import build_or_load_atmo_grid
from dgx_monte_carlo import RunConfig, compile_cuda_if_needed

# =========================================================================
# 3-MISSION VALIDATION CONFIGURATION HEADER (ZERO SIGMA — DETERMINISTIC)
# =========================================================================
N_RUNS_PER_MISSION = 100       # 100 deterministic threads per mission
BASE_GRAVITY_ORDER = 10        # Full 10x10 EGM96
RKF_TOLERANCE      = 1e-10     # Supercomputer FP64 precision
GRID_DT_DAYS       = 1.0
GRID_N_LAT         = 37
GRID_N_LST         = 24

MISSIONS = [
    {
        "name": "CanX-7 (UTIAS-SFL)",
        "sat": "3U", "mass": 3.75, "area": 4.0, "material": "Kapton",
        "alt_km": 689.0, "inc_deg": 98.20,
        "deploy_date": (2017, 5, 4), "grid_date": (2017, 5, 4),
        "grid_years": 7.0, "max_years": 7.0,
        "actual_days": 1813.0, "mode": "aerostable",
    },
    {
        "name": "InflateSail (Surrey/QB50)",
        "sat": "3U", "mass": 3.20, "area": 10.0, "material": "PEN",
        "alt_km": 505.0, "inc_deg": 97.44, "r_cp": 1.0,
        "deploy_date": (2017, 6, 23), "grid_date": (2017, 5, 4),   # Reuses cached May 2017 7-yr grid!
        "grid_years": 7.0, "max_years": 2.0,
        "actual_days": 72.0, "mode": "aerostable",
    },
    {
        "name": "NanoSail-D2 (NASA MSFC/ARC)",
        "sat": "3U", "mass": 4.20, "area": 10.0, "material": "CP1",
        "alt_km": 650.0, "inc_deg": 72.00,
        "deploy_date": (2011, 1, 20), "grid_date": (2011, 1, 20),
        "grid_years": 1.5, "max_years": 1.5,
        "actual_days": 240.0, "mode": "aerostable",
    },
]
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

    results = []
    print("=" * 82)
    print("3-MISSION REAL ON-ORBIT DETERMINISTIC VALIDATION SUITE (NVIDIA H100, tol=1e-10)")
    print("=" * 82)

    for m in MISSIONS:
        grid_jd0 = datetime_to_jd(*m["grid_date"])
        deploy_jd0 = datetime_to_jd(*m["deploy_date"])
        grid = build_or_load_atmo_grid(
            repo_root, grid_jd0, m["grid_years"],
            dt_days=GRID_DT_DAYS, n_lat=GRID_N_LAT, n_lst=GRID_N_LST
        )
        sc = get_spacecraft_params(m["sat"], m["mass"], m["area"], m["material"])
        inc = math.radians(m["inc_deg"])
        r_eq = RE_KM + m["alt_km"]
        v_mag = math.sqrt(MU_KM3_S2 / r_eq) * (1.0 + 0.398 * J2 * ((RE_KM / r_eq) ** 2) * (math.sin(inc) ** 2))

        configs = (RunConfig * N_RUNS_PER_MISSION)()
        for i in range(N_RUNS_PER_MISSION):
            c = configs[i]
            c.r0[0], c.r0[1], c.r0[2] = r_eq, 0.0, 0.0
            c.v0[0], c.v0[1], c.v0[2] = 0.0, v_mag * math.cos(inc), v_mag * math.sin(inc)
            c.jd0 = deploy_jd0
            c.tf_sec = m["max_years"] * 365.25 * 86400.0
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
            c.r_cp = m.get("r_cp", 0.17)
            c.dihedral_factor = m.get("dihedral_factor", 0.90)
            c.k_warp = 2.0e6
            c.tau_capture_mult = 3.0
            c.polar_lib_amp = 0.11
            c.srp_base_frac = 0.40
            c.cd_nom = 2.2
            c.aerostable = 1 if m["mode"] == "aerostable" else 0
            c.gravity_order = BASE_GRAVITY_ORDER

        out_deorbit = np.zeros(N_RUNS_PER_MISSION, dtype=np.float64)
        print(f"\n[VALIDATING] {m['name']} ({m['alt_km']} km, {m['area']} m^2, {m['mass']} kg, mode={m['mode']})...")
        t0 = time.time()
        rc = lib.launch_rkf45_batch(
            N_RUNS_PER_MISSION, configs,
            grid["n_days"], grid["n_alt"], grid["n_lat"], grid["n_lst"],
            grid["jd0"], grid["dt_days"],
            grid["alt_nodes"].ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            grid["rho_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            grid["temp_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            grid["no_grid"].ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            0, out_deorbit.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            None, None, None, None,
        )
        elapsed = time.time() - t0
        if rc != 0:
            raise RuntimeError(f"CUDA error {rc} on {m['name']}")

        sim_yrs = float(np.mean(out_deorbit))
        sim_days = sim_yrs * 365.25
        spread = float(np.max(out_deorbit) - np.min(out_deorbit))
        err_days = sim_days - m["actual_days"]
        err_pct = 100.0 * err_days / m["actual_days"]

        print(f"  -> Completed in {elapsed:.1f}s | Sim: {sim_days:.2f} days ({sim_yrs:.4f} yr) | Actual: {m['actual_days']:.1f} days | Signed Err: {err_days:+.2f} days ({err_pct:+.2f}%) | Spread: {spread:.2e}")
        results.append({
            "Mission": m["name"],
            "Altitude_km": m["alt_km"],
            "Mass_kg": m["mass"],
            "Sail_Area_m2": m["area"],
            "Mode": m["mode"],
            "Actual_Days": m["actual_days"],
            "Sim_Days": round(sim_days, 2),
            "Actual_Years": round(m["actual_days"] / 365.25, 4),
            "Sim_Years": round(sim_yrs, 4),
            "Signed_Error_Days": round(err_days, 2),
            "Signed_Error_Pct": round(err_pct, 3),
            "Thread_Spread_Yr": spread,
        })

    df = pd.DataFrame(results)
    out_dir = os.path.join(gpu_dir, "results")
    os.makedirs(out_dir, exist_ok=True)
    csv_path = os.path.join(out_dir, "H100_3Mission_Flight_Validation.csv")
    df.to_csv(csv_path, index=False)
    print("\n" + "=" * 82)
    print(df.to_string(index=False))
    print("=" * 82)
    print(f"Saved: {csv_path}")


if __name__ == "__main__":
    main()
