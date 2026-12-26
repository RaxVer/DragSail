"""
physics_config.py
=================
First-Principles Physical Constants, Deployed Multi-Body Parallel-Axis Inertia Tensor,
Optical Specular/Diffuse/Transmissive Sail Properties, and Official NOAA/CelesTrak
Space Weather Loader.
"""

import os
import math
import numpy as np
import scipy.io as sio

# Fundamental Astrodynamics & WGS-84 Constants
RE_KM = 6378.1363
WGS84_A_KM = 6378.1370
WGS84_F = 1.0 / 298.257223563
MU_KM3_S2 = 398600.4418
J2 = 1.08262668e-3
OMEGA_EARTH = 7.292115e-5
AU_KM = 149597870.700
R_SUN_KM = 696000.0
P0_SRP = 4.56e-6
MU_SUN = 1.32712440018e11
MU_MOON = 4902.800066
B0_EARTH = 3.12e-5
K_BOLTZMANN = 1.380649e-23
M_ATOMIC_O_KG = 15.999 * 1.66053906660e-27

SPACECRAFT_PROFILES = {
    "1U": {"name": "1U CubeSat", "mass": 1.33, "length": 0.1000, "width": 0.1000, "height": 0.1000},
    "2U": {"name": "2U CubeSat", "mass": 2.00, "length": 0.2270, "width": 0.1000, "height": 0.1000},
    "3U": {"name": "3U CubeSat", "mass": 3.75, "length": 0.3405, "width": 0.1000, "height": 0.1000},
    "6U": {"name": "6U CubeSat", "mass": 12.0, "length": 0.3405, "width": 0.2263, "height": 0.1000},
    "12U": {"name": "12U CubeSat", "mass": 24.0, "length": 0.3405, "width": 0.2263, "height": 0.2263},
}

# Material Profiles including McInnes (1999) Optical Coefficients:
#   rho_spec : specular reflectivity
#   rho_diff : diffuse reflectivity
#   trans    : direct optical transmittance (photons passing straight through un-metallized film)
MATERIAL_PROFILES = {
    "kapton": {
        "name": "Aluminized Kapton",
        "density": 1420.0,
        "thickness": 12.5e-6,
        "youngs_modulus": 2.5e9,
        "rho_spec": 0.78,
        "rho_diff": 0.08,
        "trans": 0.00,
        "uv_darkening": 0.20,
        "atox_yield": 0.001e-24,
    },
    "mylar": {
        "name": "Aluminized Mylar",
        "density": 1390.0,
        "thickness": 5.0e-6,
        "youngs_modulus": 3.5e9,
        "rho_spec": 0.80,
        "rho_diff": 0.06,
        "trans": 0.00,
        "uv_darkening": 0.10,
        "atox_yield": 0.001e-24,
    },
    "cp1": {
        "name": "Aluminized CP-1 Polyimide",
        "density": 1430.0,
        "thickness": 12.5e-6,
        "youngs_modulus": 1.0e9,
        "rho_spec": 0.72,
        "rho_diff": 0.10,
        "trans": 0.00,
        "uv_darkening": 0.15,
        "atox_yield": 0.05e-24,
    },
    "teflon": {
        "name": "Aluminized Teflon FEP",
        "density": 2150.0,
        "thickness": 25.4e-6,
        "youngs_modulus": 0.5e9,
        "rho_spec": 0.75,
        "rho_diff": 0.11,
        "trans": 0.00,
        "uv_darkening": 0.05,
        "atox_yield": 0.3e-24,
    },
    "pen": {
        "name": "Un-metallized PEN (Polyethylene Naphthalate)",
        "density": 1360.0,
        "thickness": 12.0e-6,
        "youngs_modulus": 5.2e9,
        "rho_spec": 0.08,
        "rho_diff": 0.04,
        "trans": 0.80,   # Transparent un-metallized film (Underwood et al., 2019)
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
    """
    Loads Environment/solar_weather_database.mat directly into contiguous float64 arrays.
    Enforces the two-stage NASA/ESA/STK non-burst F10.7 solar microwave flare filter at runtime:
      1. Extreme flare bursts: F10.7 > 350 SFU AND F10.7 > 2.0 * F10.7A
      2. Sharp 1-day microwave spikes: F10.7 > 1.45 * avg(prev, next) AND delta > 40 SFU
    Also ensures Ap is 100% NaN-free across long-horizon forecast windows (2025-2041).
    """
    mat_path = os.path.join(repo_root, "Environment", "solar_weather_database.mat")
    if not os.path.exists(mat_path):
        raise FileNotFoundError(f"Space weather database not found at: {mat_path}")
    raw = sio.loadmat(mat_path, simplify_cells=True)
    db = raw["solar_database"]
    jd = np.asarray(db["jd"], dtype=np.float64).ravel()
    f107 = np.asarray(db["F107_nominal"], dtype=np.float64).ravel().copy()
    f107a = np.asarray(db["F107A_nominal"], dtype=np.float64).ravel().copy()
    ap = np.asarray(db["Ap_nominal"], dtype=np.float64).ravel().copy()

    n = len(f107)
    nbr = np.empty(n, dtype=np.float64)
    nbr[0] = f107[1]
    nbr[-1] = f107[-2]
    nbr[1:-1] = 0.5 * (f107[:-2] + f107[2:])

    burst_ratio = np.isfinite(f107) & np.isfinite(f107a) & (f107 > 350.0) & (f107 > 2.0 * f107a)
    burst_spike = np.isfinite(f107) & (f107 > 1.45 * nbr) & ((f107 - nbr) > 40.0)
    burst_mask = burst_ratio | burst_spike
    if np.any(burst_mask):
        valid = np.isfinite(f107) & (~burst_mask)
        f107_clean = f107.copy()
        f107_clean[burst_mask] = np.interp(jd[burst_mask], jd[valid], f107[valid])
        delta = f107_clean - f107
        for idx in np.where(burst_mask)[0]:
            lo = max(0, idx - 40)
            hi = min(n, idx + 41)
            f107a[lo:hi] += delta[idx] / float(hi - lo)
        f107 = f107_clean
        print(f"[NOAA FILTER] Interpolated across {int(burst_mask.sum())} transient F10.7 microwave flare bursts.")

    if np.any(~np.isfinite(ap)):
        valid_ap = np.isfinite(ap)
        ap[~valid_ap] = np.interp(jd[~valid_ap], jd[valid_ap], ap[valid_ap])

    return {
        "jd": jd,
        "f107": f107,
        "f107a": f107a,
        "ap": ap,
    }


def get_spacecraft_params(
    sat_type: str,
    mass_override: float,
    area_m2: float,
    material_name: str,
    r_cp_m: float = 0.17,
    film_thick_override: float = None,
):
    """
    Computes exact coupled multi-body inertia tensor (Bus + Deployed Thin-Film Sail
    + 4 Extended Diagonal Metallic Tape-Spring Booms) using the Parallel-Axis Theorem.
    """
    sat_key = sat_type.upper()
    if sat_key not in SPACECRAFT_PROFILES:
        sat_key = "3U"
    sp = SPACECRAFT_PROFILES[sat_key]
    mass_total = float(mass_override) if mass_override is not None else sp["mass"]
    L, W, H = sp["length"], sp["width"], sp["height"]

    mat_key = material_name.lower()
    if mat_key not in MATERIAL_PROFILES:
        mat_key = "kapton"
    mat = MATERIAL_PROFILES[mat_key]
    thickness = float(film_thick_override) if film_thick_override is not None else mat["thickness"]

    # Deployed membrane mass + 4 diagonal tape-spring booms (~0.032 kg/m linear density for CuBe/SS booms)
    sail_area = float(area_m2)
    m_film = mat["density"] * thickness * sail_area
    diag_boom_len_each = math.sqrt(sail_area / 2.0)
    m_booms = 4.0 * 0.032 * diag_boom_len_each
    m_deployed = min(0.45 * mass_total, m_film + m_booms)
    m_bus = mass_total - m_deployed

    # Bus inertia about bus centroid
    I_xx_bus = (1.0 / 12.0) * m_bus * (W * W + H * H)
    I_yy_bus = (1.0 / 12.0) * m_bus * (L * L + H * H)
    I_zz_bus = (1.0 / 12.0) * m_bus * (L * L + W * W)

    # Square sail + 4 diagonal booms inertia in Y-Z plane (side length Ls = sqrt(A))
    # Plate: I_xx = (1/6)*m*A, I_yy = I_zz = (1/12)*m*A
    # 4 rods of length Ls/sqrt(2) from center: I_xx = (1/6)*m*A, I_yy = I_zz = (1/12)*m*A
    I_xx_sail = (1.0 / 6.0) * m_deployed * sail_area
    I_yy_sail = (1.0 / 12.0) * m_deployed * sail_area
    I_zz_sail = (1.0 / 12.0) * m_deployed * sail_area

    # Parallel-axis shift between bus centroid and sail plane separated by d_sep
    # Note: r_cp_m is distance from combined CoM to sail CoP, so bus-to-sail separation d_sep = r_cp_m * mass_total / m_bus
    d_sep = r_cp_m * (mass_total / max(0.1, m_bus))
    mu_reduced = (m_bus * m_deployed) / mass_total

    I_xx = I_xx_bus + I_xx_sail
    I_yy = I_yy_bus + I_yy_sail + mu_reduced * (d_sep * d_sep)
    I_zz = I_zz_bus + I_zz_sail + mu_reduced * (d_sep * d_sep)
    x_bus = r_cp_m * (m_deployed / max(0.1, m_bus))

    return {
        "mass": mass_total,
        "I_xx": I_xx,
        "I_yy": I_yy,
        "I_zz": I_zz,
        "x_bus": x_bus,
        "face_x": W * H,
        "face_y": L * H,
        "face_z": L * W,
        "sail_area": sail_area,
        "E_mod": mat["youngs_modulus"],
        "rho_spec": mat["rho_spec"],
        "rho_diff": mat["rho_diff"],
        "trans": mat["trans"],
        "uv_darkening": mat["uv_darkening"],
        "atox_yield": mat["atox_yield"],
        "thickness": thickness,
    }


def compute_initial_attitude_quat(r0_km, v0_kms, euler_deg=(35.0, -25.0, 15.0)):
    """
    Constructs the initial scalar-first unit quaternion q0 = [q_w, q_x, q_y, q_z]
    rotating Body -> ECI, given an initial deployment offset (roll, pitch, yaw in deg)
    relative to the local orbital velocity frame (+X_w = v_rel_hat, +Y_w = h_hat, +Z_w = X_w x Y_w).
    """
    r = np.asarray(r0_km, dtype=np.float64)
    v = np.asarray(v0_kms, dtype=np.float64)
    v_rel = np.array([v[0] + OMEGA_EARTH * r[1], v[1] - OMEGA_EARTH * r[0], v[2]], dtype=np.float64)
    xw = v_rel / np.linalg.norm(v_rel)
    h_vec = np.cross(r, v)
    yw = h_vec / np.linalg.norm(h_vec)
    zw = np.cross(xw, yw)
    zw /= np.linalg.norm(zw)
    yw = np.cross(zw, xw)
    R_w2e = np.column_stack((xw, yw, zw))

    roll, pitch, yaw = [math.radians(a) for a in euler_deg]
    cr, sr = math.cos(roll), math.sin(roll)
    cp, sp = math.cos(pitch), math.sin(pitch)
    cy, sy = math.cos(yaw), math.sin(yaw)
    R_b2w = np.array([
        [cy * cp, cy * sp * sr - sy * cr, cy * sp * cr + sy * sr],
        [sy * cp, sy * sp * sr + cy * cr, sy * sp * cr - cy * sr],
        [-sp,     cp * sr,                cp * cr],
    ], dtype=np.float64)
    R = R_w2e @ R_b2w

    # Shepperd's method for DCM -> scalar-first Hamilton quaternion [q0, q1, q2, q3]
    tr = R[0, 0] + R[1, 1] + R[2, 2]
    if tr > 0.0:
        s = 0.5 / math.sqrt(tr + 1.0)
        q = np.array([0.25 / s, (R[2, 1] - R[1, 2]) * s, (R[0, 2] - R[2, 0]) * s, (R[1, 0] - R[0, 1]) * s])
    elif R[0, 0] > R[1, 1] and R[0, 0] > R[2, 2]:
        s = 2.0 * math.sqrt(1.0 + R[0, 0] - R[1, 1] - R[2, 2])
        q = np.array([(R[2, 1] - R[1, 2]) / s, 0.25 * s, (R[0, 1] + R[1, 0]) / s, (R[0, 2] + R[2, 0]) / s])
    elif R[1, 1] > R[2, 2]:
        s = 2.0 * math.sqrt(1.0 + R[1, 1] - R[0, 0] - R[2, 2])
        q = np.array([(R[0, 2] - R[2, 0]) / s, (R[0, 1] + R[1, 0]) / s, 0.25 * s, (R[1, 2] + R[2, 1]) / s])
    else:
        s = 2.0 * math.sqrt(1.0 + R[2, 2] - R[0, 0] - R[1, 1])
        q = np.array([(R[1, 0] - R[0, 1]) / s, (R[0, 2] + R[2, 0]) / s, (R[1, 2] + R[2, 1]) / s, 0.25 * s])
    q /= np.linalg.norm(q)
    return q

