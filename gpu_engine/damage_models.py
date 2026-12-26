"""
damage_models.py
================
Modular Post-Deployment Drag-Sail Tearing & Asymmetric Quadrant Damage Profiles.
Shared by all DGX H100 launchers (dgx_monte_carlo.py, dgx_validate_3missions.py,
dgx_parametric_sweep.py, dgx_super_sweep.py).

Quadrant Convention in Body Frame (sail mounted aft of CoM at x = -r_cp):
  Q0 : +Y_B
  Q1 : -Y_B
  Q2 : +Z_B
  Q3 : -Z_B

When tear_time_days >= 0.0, for mission times t >= tear_time_days * 86400 s,
each quadrant retains (1.0 - quad_tear_frac[q]) of its membrane area across
3D Sentman aerodynamics, McInnes optical SRP, kinetic ATOX flux, and A_eff logging.
"""

DAMAGE_PROFILES = {
    "intact": {
        "description": "Undamaged 4-quadrant sail (nominal baseline).",
        "tear_time_days": -1.0,
        "quad_tear_frac": (0.0, 0.0, 0.0, 0.0),
    },
    "pwsat2_day3_thermal": {
        "description": "PW-Sat2 flight-verified Day-3 thermal tearing (~57.5% avg loss; ESA: 28-60% lost, 30-40% intact).",
        "tear_time_days": 3.0,
        "quad_tear_frac": (0.70, 0.45, 0.65, 0.50),
    },
    "single_quad_loss": {
        "description": "Complete loss of one quadrant (+Y_B) at Day 10 (maximum CoP offset test).",
        "tear_time_days": 10.0,
        "quad_tear_frac": (1.00, 0.0, 0.0, 0.0),
    },
    "symmetric_half_tear": {
        "description": "Symmetric 50% membrane loss across all four quadrants at Day 10.",
        "tear_time_days": 10.0,
        "quad_tear_frac": (0.50, 0.50, 0.50, 0.50),
    },
}


def get_damage_profile(name: str = "intact", tear_time_days=None, quad_tear_frac=None):
    """
    Returns (tear_time_sec, quad_tear_frac_4tuple) for RunConfig.
    Explicit tear_time_days / quad_tear_frac arguments override the named profile.
    """
    key = (name or "intact").lower().strip()
    if key not in DAMAGE_PROFILES:
        raise ValueError(f"Unknown damage profile '{name}'. Available: {list(DAMAGE_PROFILES.keys())}")
    prof = DAMAGE_PROFILES[key]
    td = prof["tear_time_days"] if tear_time_days is None else float(tear_time_days)
    qf = prof["quad_tear_frac"] if quad_tear_frac is None else tuple(float(x) for x in quad_tear_frac)
    if len(qf) != 4:
        raise ValueError(f"quad_tear_frac must have length 4, got {len(qf)}")
    tear_time_sec = td * 86400.0 if td >= 0.0 else -1.0
    return tear_time_sec, qf


def apply_damage_to_config(cfg, name: str = "intact", tear_time_days=None, quad_tear_frac=None):
    """Populates cfg.tear_time_sec and cfg.quad_tear_frac[0..3] cleanly."""
    tear_time_sec, qf = get_damage_profile(name, tear_time_days, quad_tear_frac)
    cfg.tear_time_sec = tear_time_sec
    for q in range(4):
        cfg.quad_tear_frac[q] = max(0.0, min(1.0, qf[q]))
