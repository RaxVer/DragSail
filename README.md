# DragSail Digital Twin (Optimized RKF45 + Monte Carlo Research Engine)
### High-Fidelity 14-DOF Orbital Mechanics & Material Degradation Engine

This workspace (`OPTIMIZED MONTECARLO + RKF`) contains the optimized, crash-immune **14-DOF DragSail Research Engine** designed to generate publication-grade deorbit datasets, Monte Carlo statistical confidence bounds, CSV telemetry logs, and 300-DPI figures for thin-film drag sails in Low Earth Orbit (LEO).

The core **Runge-Kutta-Fehlberg 4(5) (`rkf45.m`)** numerical integrator remains 100% untouched textbook mathematics, solving the fully coupled 14-element state vector (`[r, v, q, w, Area]`). All legacy 3D GUI visualization bloat and unused scripts have been stripped out in favor of pure numerical performance, RAM safety, and power-cut immunity.

---

## Key Physics & Engineering Features

1. **Free Molecular Flow & Sentman GSI (`Dynamics/rates_drag.m`)**
   Calculates dynamic drag coefficients ($C_D$) using the Sentman Gas-Surface Interaction model based on local atmospheric temperature, molecular speed ratio ($s$), and 6-DOF tumbling Angle of Attack.
2. **NRLMSISE-00 Space Weather with $O(1)$ Grid Interpolation (`Environment/atmosphere.m`)**
   Ingests historical and forecasted Solar Flux ($F_{10.7}$, $F_{10.7A}$) and Geomagnetic ($A_p$) indices using zero-overhead Fliegel–Van Flandern Julian Date arithmetic and direct $O(1)$ array lookup.
3. **Structural Warping & Billowing (`Dynamics/rates_drag.m`)**
   Models membrane deflection under dynamic pressure ($P_{\text{dyn}}$) inversely proportional to the material's Young's Modulus ($E$).
4. **ATOX Linear Perforation & UV Thermal-Optical Darkening (`Propagation/propagate_orbit.m`, `Dynamics/rates_SRP.m`)**
   Models linear thickness/area erosion from Atomic Oxygen (clamped safely at $A \ge 0$) alongside progressive UV darkening of reflectivity ($C_R$).
5. **High-Order Perturbations**
   * **EGM96 $10 \times 10$ Spherical Harmonics** (`rates_gravity_spherical.m`)
   * **Gravity Gradient Torque** & **6-DOF Euler/Quaternion Attitude Dynamics** (`rates_gravity_gradient.m`, `attitude_dynamics.m`)
   * **Luni-Solar Third-Body Ephemeris** (`rates_sun.m`, `rates_moon.m`)
   * **Dual-Cone Umbra/Penumbra Eclipse** (`eclipse.m`)
6. **Power-Cut Immunity & Memory Safety**
   * Atomic 50-day checkpoints (`checkpoint_<tag>.mat`) with configuration signature verification and deterministic per-run RNG seeding (`RandStream('mt19937ar')`).
   * Bounded per-chunk telemetry logging prevents RAM overflow across 20-worker parallel runs while preserving exact full-precision RKF45 state handoff between chunks.

---

## Running the Research Engine

### 1. Single Deterministic Mission
```bash
matlab -batch "master_simulation"
```
Outputs `Simulation_Data_<Tag>_<Timestamp>.csv` and four 300-DPI PNG plots (`_Altitude_Decay.png`, `_Sail_Area.png`, `_Orbital_Elements.png`, `_3D_Trajectory.png`).

### 2. 20-Core Parallel Monte Carlo Campaign
```bash
matlab -batch "monte_carlo_master"
```
Outputs `MC_<Sat>_<Mat>_<Alt>km_<Mass>kg_Summary.csv`, `_Results.mat`, `_Altitude.png`, and `_Area.png`.
