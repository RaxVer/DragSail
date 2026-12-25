"""
atmo_grid_builder.py
====================
Builds and caches the 4D NRLMSISE-00 thermospheric tensor (Day, Altitude, Latitude, LST)
using all available CPU cores (e.g., 224 cores on DGX) and the exact NOAA/CelesTrak
daily space weather records from Environment/solar_weather_database.mat.
"""

import os
import time
import math
from datetime import datetime, timedelta
from multiprocessing import Pool, cpu_count
import numpy as np
from nrlmsise00 import msise_flat
from physics_config import load_noaa_solar_database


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
    day_idx, jd, f107a, f107, ap, alt_nodes, lat_nodes, lst_nodes = args
    year, doy, ut_sec = _jd_to_cal(jd)
    n_alt = len(alt_nodes)
    n_lat = len(lat_nodes)
    n_lst = len(lst_nodes)

    rho_slice = np.empty((n_alt, n_lat, n_lst), dtype=np.float32)
    temp_slice = np.empty((n_alt, n_lat, n_lst), dtype=np.float32)
    no_slice = np.empty((n_alt, n_lat, n_lst), dtype=np.float32)

    alt_grid, lat_grid, lst_grid = np.meshgrid(alt_nodes, lat_nodes, lst_nodes, indexing="ij")
    lon_grid = (lst_grid - ut_sec / 3600.0) * 15.0
    lon_grid = ((lon_grid + 180.0) % 360.0) - 180.0

    # Vectorized C call via nrlmsise00.msise_flat using native Python datetime
    dt_obj = datetime(year, 1, 1) + timedelta(days=doy - 1, seconds=float(ut_sec))
    out = msise_flat(dt_obj, alt_grid, lat_grid, lon_grid, f107a, f107, ap)
    # nrlmsise00 returns densities in cm^-3 (D[0..8]) and g/cm^3 (D[5]); convert to SI:
    # g/cm^3 * 1000 = kg/m^3; cm^-3 * 1e6 = m^-3
    rho_kg_m3 = np.maximum(1e-22, out[..., 5] * 1000.0)
    temp_k = np.maximum(100.0, out[..., 10])
    nO_m3 = np.maximum(0.0, out[..., 1] * 1e6)

    rho_slice[:] = np.log(rho_kg_m3).astype(np.float32)
    temp_slice[:] = temp_k.astype(np.float32)
    no_slice[:] = np.log(nO_m3 + 1.0).astype(np.float32)
    return day_idx, rho_slice, temp_slice, no_slice


def build_or_load_atmo_grid(
    repo_root: str, jd0: float, max_years: float,
    dt_days: float = 1.0, n_lat: int = 37, n_lst: int = 24
):
    cache_dir = os.path.join(repo_root, "gpu_engine", "cache")
    os.makedirs(cache_dir, exist_ok=True)
    cache_file = os.path.join(
        cache_dir,
        f"atmo_hd_jd{jd0:.1f}_yrs{max_years:.1f}_dt{dt_days:.2f}_lat{n_lat}_lst{n_lst}.npz"
    )

    if os.path.exists(cache_file):
        print(f"[DGX CACHE] Loading high-definition 4D NRLMSISE-00 grid from {cache_file} ...")
        z = np.load(cache_file)
        return {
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
        }

    db = load_noaa_solar_database(repo_root)
    n_days = int(math.ceil(max_years * 365.25 / dt_days)) + 2
    # High-definition 99-node altitude mesh (4 km spacing 80-320 km, 8 km 320-560 km, 10 km 560-800 km, 25 km 800-1000 km)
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
        f107 = float(np.interp(jd_d, db["jd"], db["f107"]))
        f107a = float(np.interp(jd_d, db["jd"], db["f107a"]))
        ap = float(np.interp(jd_d, db["jd"], db["ap"]))
        tasks.append((d, jd_d, f107a, f107, ap, alt_nodes, lat_nodes, lst_nodes))

    n_workers = min(cpu_count(), 224)
    print(f"[DGX BUILD] Evaluating 4D NRLMSISE-00 grid ({n_days} days x {n_alt} alt x {n_lat} lat x {n_lst} LST) across {n_workers} CPU cores...")
    t0 = time.time()

    rho_grid = np.empty((n_days, n_alt, n_lat, n_lst), dtype=np.float32)
    temp_grid = np.empty((n_days, n_alt, n_lat, n_lst), dtype=np.float32)
    no_grid = np.empty((n_days, n_alt, n_lat, n_lst), dtype=np.float32)

    with Pool(processes=n_workers) as pool:
        for d_idx, r_s, t_s, n_s in pool.imap_unordered(_eval_day_slice, tasks, chunksize=8):
            rho_grid[d_idx] = r_s
            temp_grid[d_idx] = t_s
            no_grid[d_idx] = n_s

    print(f"[DGX BUILD] Completed in {time.time() - t0:.2f} s. Caching to {cache_file} ...")
    np.savez(
        cache_file,
        n_days=n_days, n_alt=n_alt, n_lat=n_lat, n_lst=n_lst,
        jd0=jd0, dt_days=dt_days, alt_nodes=alt_nodes,
        rho_grid=rho_grid, temp_grid=temp_grid, no_grid=no_grid,
    )
    return {
        "n_days": n_days, "n_alt": n_alt, "n_lat": n_lat, "n_lst": n_lst,
        "jd0": jd0, "dt_days": dt_days,
        "alt_nodes": np.ascontiguousarray(alt_nodes, dtype=np.float64),
        "rho_grid": np.ascontiguousarray(rho_grid, dtype=np.float32),
        "temp_grid": np.ascontiguousarray(temp_grid, dtype=np.float32),
        "no_grid": np.ascontiguousarray(no_grid, dtype=np.float32),
    }
