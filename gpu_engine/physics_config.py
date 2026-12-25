"""
physics_config.py
=================
Exact physical constants, CubeSat form-factor definitions (1U, 3U, 6U, 12U),
drag-sail material profiles (Kapton, Mylar, CP1, Teflon), and official NOAA/CelesTrak
space weather database loader matching the Version 8.0 MATLAB engine 1-to-1.
"""

import os
import numpy as np
import scipy.io as sio

# Fundamental Astrodynamics Constants (WGS-84 / EGM96 / IAU)
RE_KM = 6378.1363
MU_KM3_S2 = 398600.4418
J2 = 1.08262668e-3
J3 = -2.53265648e-6
J4 = -1.61962159e-6
OMEGA_EARTH = 7.292115e-5
AU_KM = 149597870.700
R_SUN_KM = 696000.0
P0_SRP = 4.56e-6
MU_SUN = 1.32712440018e11
MU_MOON = 4902.800066
B0_EARTH = 3.12e-5
R_SPEC_AIR = 287.058

SPACECRAFT_PROFILES = {
    "1U": {"name": "1U CubeSat", "mass": 1.33, "length": 0.1000, "width": 0.1000, "height": 0.1000, "Cr": 1.30},
    "3U": {"name": "3U CubeSat", "mass": 3.75, "length": 0.3405, "width": 0.1000, "height": 0.1000, "Cr": 1.30},
    "6U": {"name": "6U CubeSat", "mass": 12.0, "length": 0.3405, "width": 0.2263, "height": 0.1000, "Cr": 1.30},
    "12U": {"name": "12U CubeSat", "mass": 24.0, "length": 0.3405, "width": 0.2263, "height": 0.2263, "Cr": 1.30},
}

MATERIAL_PROFILES = {
    "kapton": {
        "name": "Aluminized Kapton",
        "density": 1420.0,
        "thickness": 12.5e-6,
        "youngs_modulus": 2.5e9,
        "uv_darkening": 0.20,
        "atox_yield": 0.001e-24,
    },
    "mylar": {
        "name": "Aluminized Mylar",
        "density": 1390.0,
        "thickness": 5.0e-6,
        "youngs_modulus": 3.5e9,
        "uv_darkening": 0.10,
        "atox_yield": 0.001e-24,
    },
    "cp1": {
        "name": "CP-1 Polyimide",
        "density": 1430.0,
        "thickness": 12.5e-6,
        "youngs_modulus": 1.0e9,
        "uv_darkening": 0.15,
        "atox_yield": 3.0e-24,
    },
    "teflon": {
        "name": "Aluminized Teflon FEP",
        "density": 2150.0,
        "thickness": 25.4e-6,
        "youngs_modulus": 0.5e9,
        "uv_darkening": 0.05,
        "atox_yield": 0.3e-24,
    },
    "pen": {
        "name": "PEN (Polyethylene Naphthalate)",
        "density": 1360.0,
        "thickness": 12.0e-6,
        "youngs_modulus": 5.2e9,
        "uv_darkening": 0.05,
        "atox_yield": 3.0e-24,
    },
}


def datetime_to_jd(year: int, month: int, day: int) -> float:
    """Exact Gregorian calendar date (00:00 UTC) to Julian Date."""
    a = (14 - month) // 12
    y = year + 4800 - a
    m = month + 12 * a - 3
    jdn = day + (153 * m + 2) // 5 + 365 * y + y // 4 - y // 100 + y // 400 - 32045
    return float(jdn) - 0.5


def load_noaa_solar_database(repo_root: str):
    """Loads Environment/solar_weather_database.mat directly into contiguous float64 arrays."""
    mat_path = os.path.join(repo_root, "Environment", "solar_weather_database.mat")
    if not os.path.exists(mat_path):
        raise FileNotFoundError(f"Space weather database not found at: {mat_path}")
    raw = sio.loadmat(mat_path, simplify_cells=True)
    db = raw["solar_database"]
    return {
        "jd": np.asarray(db["jd"], dtype=np.float64).ravel(),
        "f107": np.asarray(db["F107_nominal"], dtype=np.float64).ravel(),
        "f107a": np.asarray(db["F107A_nominal"], dtype=np.float64).ravel(),
        "ap": np.asarray(db["Ap_nominal"], dtype=np.float64).ravel(),
    }


def get_spacecraft_params(sat_type: str, mass_override: float, area_m2: float, material_name: str):
    sat_key = sat_type.upper()
    if sat_key not in SPACECRAFT_PROFILES:
        sat_key = "3U"
    sp = SPACECRAFT_PROFILES[sat_key]
    mass = float(mass_override) if mass_override is not None else sp["mass"]
    L, W, H = sp["length"], sp["width"], sp["height"]
    I_xx = (1.0 / 12.0) * mass * (W * W + H * H)
    I_yy = (1.0 / 12.0) * mass * (L * L + H * H)
    I_zz = (1.0 / 12.0) * mass * (L * L + W * W)
    mat_key = material_name.lower()
    if mat_key not in MATERIAL_PROFILES:
        mat_key = "kapton"
    mat = MATERIAL_PROFILES[mat_key]
    return {
        "mass": mass,
        "dI_gg": abs(I_zz - I_xx),
        "face_x": W * H,
        "face_y": L * H,
        "face_z": L * W,
        "Cr": sp["Cr"],
        "sail_area": float(area_m2),
        "E_mod": mat["youngs_modulus"],
        "uv_darkening": mat["uv_darkening"],
        "atox_yield": mat["atox_yield"],
        "thickness": mat["thickness"],
    }
