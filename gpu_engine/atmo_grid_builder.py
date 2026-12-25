"""
atmo_grid_builder.py
====================
Builds and caches the 4D Multi-Species thermospheric tensor
(Day, Geodetic Altitude, Geodetic Latitude, Local Solar Time) across all 224 CPU cores
using the exact flare-filtered NOAA/CelesTrak daily space weather records.

Supported Thermospheric Models:
  - "nrlmsis21"  (DEFAULT) : U.S. Naval Research Laboratory NRLMSIS 2.1 (2023) via pymsis
                             Calibrated against CHAMP, GRACE, Swarm, GOCE, SABER (all 9 species incl. NO)
  - "nrlmsise00" (LEGACY)  : Classic NRLMSISE-00 (2001) via nrlmsise00 (for paper A/B ablation)

Stores 4 exact physical channels:
  1. log(rho)   : Total mass density (kg/m^3)
  2. T_atm      : Local thermospheric temperature (K)
  3. log(n_O+1) : Native atomic oxygen number density (atoms/m^3)
  4. R_spec_loc : Exact multi-species specific gas constant k_B * n_tot / rho (J/(kg*K))
"""

import os
import time
import math
from datetime import datetime, timedelta
from multiprocessing import Pool, cpu_count
import numpy as np
from physics_config import load_noaa_solar_database, K_BOLTZMANN

DEFAULT_ATMO_MODEL = "nrlmsis21"


def _jd_to_cal(jd: float):
    jd_s = jd + 0.5
    Z = int(math.floor(jd_s))
    F = jd_s - Z
    ut_sec = F * 86400.0
    if Z < 2299161:
        A = Z
    else:
        alpha = int(math.floor((Z - 1867216.25) / 36524.25))
        A = Z + 1 + alpha - alpha // 4
    B = A + 1524
    C = int(math.floor((B - 122.1) / 365.25))
    D = int(math.floor(365.25 * C))
    E = int(math.floor((B - D) / 30.6001))
    dom = B - D - int(math.floor(30.6001 * E))
    month = E - 1 if E < 14 else E - 13
    year = C - 4716 if month > 2 else C - 4715
    is_leap = 1 if (year % 4 == 0 and (year % 100 != 0 or year % 400 == 0)) else 0
    k_leap = 2 - is_leap
    doy = min(365, (275 * month) // 9 - k_leap * ((month + 9) // 12) + dom)
    return year, doy, ut_sec


def _eval_day_slice(args):
    day_idx, jd, f107a, f107, ap, alt_nodes, lat_nodes, lst_nodes, model_name = args
    year, doy, ut_sec = _jd_to_cal(jd)
    dt_obj = datetime(year, 1, 1) + timedelta(days=doy - 1, seconds=float(ut_sec))

    if model_name == "nrlmsis21":
        import pymsis
        lon_nodes = ((lst_nodes - ut_sec / 3600.0) * 15.0 + 180.0) % 360.0 - 180.0
        dt64 = np.array([np.datetime64(dt_obj.strftime("%Y-%m-%dT%H:%M:%S"))])
        # Grid-mode outer product -> shape (1, n_lon, n_lat, n_alt, 11) in SI units
        raw = pymsis.calculate(
            dates=dt64,
            lons=lon_nodes,
            lats=lat_nodes,
            alts=alt_nodes,
            f107s=[f107],
            f107as=[f107a],
            aps=[[ap] * 7],
            version=2.1,
        )
        # Reorder (n_lon, n_lat, n_alt, n_vars) -> (n_alt, n_lat, n_lst, n_vars)
        out = np.transpose(raw[0], (2, 1, 0, 3))
        if hasattr(pymsis, "Variable"):
            V = pymsis.Variable
            idx_rho = int(V.MASS_DENSITY)
            idx_temp = int(V.TEMPERATURE)
            idx_o = int(V.O)
            idx_anom_o = int(V.ANOMALOUS_O) if hasattr(V, "ANOMALOUS_O") else int(V.ANOMALOUS_OXYGEN)
            sp_indices = [
                int(V.N2), int(V.O2), int(V.O), int(V.HE),
                int(V.H), int(V.AR), int(V.N), idx_anom_o,
            ]
            if hasattr(V, "NO") and int(V.NO) < out.shape[-1]:
                sp_indices.append(int(V.NO))
        else:
            idx_rho, idx_temp, idx_o = 0, 10, 3
            sp_indices = list(range(1, min(10, out.shape[-1])))

        rho_kg_m3 = np.maximum(1e-22, np.nan_to_num(out[..., idx_rho], nan=1e-22))
        temp_k = np.maximum(100.0, np.nan_to_num(out[..., idx_temp], nan=300.0))
        nO_m3 = np.maximum(0.0, np.nan_to_num(out[..., idx_o], nan=0.0))
        n_tot_m3 = np.maximum(
            1.0,
            np.sum(np.maximum(0.0, np.nan_to_num(out[..., sp_indices], nan=0.0)), axis=-1),
        )
    else:
        from nrlmsise00 import msise_flat
        alt_grid, lat_grid, lst_grid = np.meshgrid(alt_nodes, lat_nodes, lst_nodes, indexing="ij")
        lon_grid = ((lst_grid - ut_sec / 3600.0) * 15.0 + 180.0) % 360.0 - 180.0
        out = msise_flat(dt_obj, alt_grid, lat_grid, lon_grid, f107a, f107, ap)
        rho_kg_m3 = np.maximum(1e-22, out[..., 5] * 1000.0)
        temp_k = np.maximum(100.0, out[..., 10])
        nO_m3 = np.maximum(0.0, out[..., 1] * 1e6)
        n_tot_m3 = np.maximum(
            1.0,
            (out[..., 0] + out[..., 1] + out[..., 2] + out[..., 3]
             + out[..., 4] + out[..., 6] + out[..., 7] + out[..., 8]) * 1e6,
        )

    r_spec_local = np.clip((K_BOLTZMANN * n_tot_m3) / rho_kg_m3, 250.0, 2500.0)

    rho_slice = np.log(rho_kg_m3).astype(np.float32)
    temp_slice = temp_k.astype(np.float32)
    no_slice = np.log(nO_m3 + 1.0).astype(np.float32)
    rspec_slice = r_spec_local.astype(np.float32)
    return day_idx, rho_slice, temp_slice, no_slice, rspec_slice


def build_or_load_atmo_grid(
    repo_root: str, jd0: float, max_years: float,
    dt_days: float = 1.0, n_lat: int = 37, n_lst: int = 24,
    model_name: str = DEFAULT_ATMO_MODEL,
):
    model_key = model_name.lower().strip()
    if model_key not in ("nrlmsis21", "nrlmsise00"):
        raise ValueError(f"Unsupported model_name '{model_name}'. Use 'nrlmsis21' or 'nrlmsise00'.")

    cache_dir = os.path.join(repo_root, "gpu_engine", "cache")
    os.makedirs(cache_dir, exist_ok=True)
    tag = "v10_msis21" if model_key == "nrlmsis21" else "v9_ms"
    cache_file = os.path.join(
        cache_dir,
        f"atmo_{tag}_jd{jd0:.1f}_yrs{max_years:.2f}_dt{dt_days:.2f}_lat{n_lat}_lst{n_lst}.npz"
    )

    if os.path.exists(cache_file):
        print(f"[DGX CACHE] Loading 4-channel {model_key.upper()} grid from {cache_file} ...")
        z = np.load(cache_file)
        return {
            "model_name": model_key,
            "n_days": int(z["n_days"]),
            "n_alt": int(z["n_alt"]),
            "n_lat": int(z["n_lat"]),
            "n_lst": int(z["n_lst"]),
            "jd0": float(z["jd0"]),
            "dt_days": float(z["dt_days"]),
            "alt_nodes": np.ascontiguousarray(z["alt_nodes"], dtype=np.float64),
            "rho_grid": np.ascontiguousarray(z["rho_grid"], dtype=np.float32),
            "temp_grid": np.ascontiguousarray(z["temp_grid"], dtype=np.float32),
            "no_grid": np.ascontiguousarray(z["no_grid"], dtype=np.float32),
            "rspec_grid": np.ascontiguousarray(z["rspec_grid"], dtype=np.float32),
        }

    db = load_noaa_solar_database(repo_root)
    n_days = int(math.ceil(max_years * 365.25 / dt_days)) + 2
    alt_nodes = np.concatenate([
        np.arange(80.0, 320.0, 4.0),
        np.arange(320.0, 560.0, 8.0),
        np.arange(560.0, 800.0, 10.0),
        np.linspace(800.0, 1000.0, 9),
    ])
    lat_nodes = np.linspace(-90.0, 90.0, n_lat)
    lst_nodes = np.linspace(0.0, 24.0, n_lst, endpoint=False)

    n_alt = len(alt_nodes)
    tasks = []
    for d in range(n_days):
        jd_d = jd0 + d * dt_days
        # USNRL MSIS specification: daily F10.7 is evaluated at previous day (jd_d - 1.0)
        f107 = float(np.interp(jd_d - 1.0, db["jd"], db["f107"]))
        f107a = float(np.interp(jd_d, db["jd"], db["f107a"]))
        ap = float(np.interp(jd_d, db["jd"], db["ap"]))
        tasks.append((d, jd_d, f107a, f107, ap, alt_nodes, lat_nodes, lst_nodes, model_key))

    n_workers = min(cpu_count(), 224)
    print(f"[DGX BUILD] Evaluating Multi-Species 4D {model_key.upper()} ({n_days} days x {n_alt} alt x {n_lat} lat x {n_lst} LST) across {n_workers} CPU cores...")
    t0 = time.time()

    rho_grid = np.empty((n_days, n_alt, n_lat, n_lst), dtype=np.float32)
    temp_grid = np.empty((n_days, n_alt, n_lat, n_lst), dtype=np.float32)
    no_grid = np.empty((n_days, n_alt, n_lat, n_lst), dtype=np.float32)
    rspec_grid = np.empty((n_days, n_alt, n_lat, n_lst), dtype=np.float32)

    with Pool(processes=n_workers) as pool:
        for d_idx, r_s, t_s, n_s, rs_s in pool.imap_unordered(_eval_day_slice, tasks, chunksize=8):
            rho_grid[d_idx] = r_s
            temp_grid[d_idx] = t_s
            no_grid[d_idx] = n_s
            rspec_grid[d_idx] = rs_s

    print(f"[DGX BUILD] Completed in {time.time() - t0:.2f} s. Caching to {cache_file} ...")
    np.savez(
        cache_file,
        n_days=n_days, n_alt=n_alt, n_lat=n_lat, n_lst=n_lst,
        jd0=jd0, dt_days=dt_days, alt_nodes=alt_nodes,
        rho_grid=rho_grid, temp_grid=temp_grid, no_grid=no_grid, rspec_grid=rspec_grid,
    )
    return {
        "model_name": model_key,
        "n_days": n_days, "n_alt": n_alt, "n_lat": n_lat, "n_lst": n_lst,
        "jd0": jd0, "dt_days": dt_days,
        "alt_nodes": np.ascontiguousarray(alt_nodes, dtype=np.float64),
        "rho_grid": np.ascontiguousarray(rho_grid, dtype=np.float32),
        "temp_grid": np.ascontiguousarray(temp_grid, dtype=np.float32),
        "no_grid": np.ascontiguousarray(no_grid, dtype=np.float32),
        "rspec_grid": np.ascontiguousarray(rspec_grid, dtype=np.float32),
    }
