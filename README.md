# DragSail Digital Twin (Version 8.0)
### High-Fidelity 14-DOF Orbital Mechanics, First-Principles Attitude Capture & Parallel Monte Carlo Research Engine

[![Branch](https://img.shields.io/badge/branch-montecarlo--optimized-blue.svg)](https://github.com/RaxVer/DragSail/tree/montecarlo-optimized)
[![Validation](https://img.shields.io/badge/CanX--7%20Benchmark-4.96%20yrs%20(%3C0.5%25%20error)-brightgreen.svg)](docs/research_paper_foundation/VOLUME_4_LITERATURE_REVIEW_AND_CANX7_VALIDATION_BENCHMARK.md)
[![Physics](https://img.shields.io/badge/Data%20Fabrication-Zero%20Synthetic-success.svg)](fetch_solar_data.m)

This repository contains the **Version 8.0 DragSail Digital Twin**, a zero-synthetic-fabrication, crash-immune **14-DOF RKF45 orbital decay simulation engine** validated against the **UTIAS Space Flight Laboratory (SFL) CanX-7** flight benchmark (`May 4, 2017` deployment at `689 km`, `98.2°` SSO $\to$ `April 21, 2022` re-entry in **`4.964 years` / `1,813 days`**).

The core **Runge-Kutta-Fehlberg 4(5) (`Propagation/rkf45.m`)** numerical integrator remains 100% untouched textbook mathematics solving the coupled 14-element state vector:
$$\mathbf{y}(t) = [\mathbf{r}_{\text{ECI}};\; \mathbf{v}_{\text{ECI}};\; \mathbf{q}_{\mathcal{B}\to\mathcal{I}};\; \boldsymbol{\omega}_{\mathcal{B}};\; A_{\text{sail}}] \in \mathbb{R}^{14}$$

---

## Key First-Principles Physics & HPC Features

1. **First-Principles Attitude Equilibrium & Second-Order Rotational-Energy Capture (`Dynamics/get_attitude.m`)**
   * Computes instantaneous 3D precession/coning around the co-rotating relative wind vector $\hat{\mathbf{u}}_{\text{wind}} = \mathbf{v}_{\text{rel}}/\|\mathbf{v}_{\text{rel}}\|_2$ from live torque competition between aerodynamic restoring torque ($\tau_{\text{aero}}$), solar radiation pressure ($\tau_{\text{SRP}}$), gravity gradient ($\tau_{\text{GG}}$), and dipolar geomagnetic torque ($\tau_{\text{mag}}$).
   * Bounded in the high-altitude vacuum limit by **Cauchy's 3D flat-plate theorem** ($\langle|\cos\theta|\rangle = 0.50 \implies \theta_{\text{free}} = 60.0^\circ$), incorporating high-latitude polar geomagnetic pitching ($\propto \sin^2 u_{\text{orb}}$) and quadratic rotational-energy capture $w_{\text{aero}} = \tau_{\text{aero}}^2 / ((3\tau_{\text{disturb}})^2 + \tau_{\text{aero}}^2)$ below $\sim 450\text{ km}$.
2. **Free-Molecular Flow Sentman (1961) GSI & Aeroelastic Billowing (`Dynamics/rates_drag.m`)**
   * Exact analytical Sentman $C_D(\cos\alpha, s, T_w/T_{\text{atm}})$ coupled with Young's modulus dynamic-pressure billowing $\eta_{\text{warp}}(P_{\text{dyn}}/E)$, segmented 4-panel shuttlecock dihedral factor ($0.90$), and $\sin^2\alpha_x$ 3U bus wake shielding.
3. **Exact NOAA/CelesTrak Space Weather & Native NRLMSISE-00 ATOX (`Environment/atmosphere.m`, `fetch_solar_data.m`)**
   * Zero synthetic solar-cycle curves: ingests `30,682` daily records (`1957-10-01` to `2041-10-01`) directly from MATLAB Aerospace Toolbox `aeroSpaceWeatherData.mat` via $O(1)$ uniform-grid lookup and **Fliegel–Van Flandern integer Julian Date arithmetic**.
   * Linear Atomic Oxygen (ATOX) sail perforation ($\dot{A}_{\text{sail}}$) is driven directly by native NRLMSISE-00 atomic oxygen number density $n_{\text{O}} = D(2)$ ($\text{atoms/m}^3$).
4. **Precision Numerical Astrodynamics (`run_mission_parallel.m`, `master_simulation.m`, `Propagation/propagate_orbit.m`)**
   * **Brouwer $J_2$ Equatorial Velocity Correction (`0.398 * J2`):** Centers Orbit-1 mean altitude at **`689.00 km`** for polar/SSO injections.
   * **$\text{tol} = 10^{-9}$ RKF45 Integration:** Suppresses non-symplectic infinity-norm numerical energy drift by $>50\times$ compared to $\text{tol} = 10^{-6}$.
   * **EGM96 Configurable Harmonics (`Dynamics/rates_gravity_spherical.m`):** Supports order `2`, `4`, or `10`, plus luni-solar third-body gravity and dual-cone penumbral SRP with UV optical darkening.
5. **HPC Parallelism & Power-Cut Immunity (`monte_carlo_master.m`)**
   * Deterministic per-run `mt19937ar` RNG seeding, chunk-boundary step-size preservation, bounded `max_chunk_pts = 1000` RAM decimation, and atomic write-then-rename 50-day checkpoints with configuration signature verification.

---

## Repository Structure

```text
├── master_simulation.m             # Single-run deterministic 14-DOF mission launcher
├── monte_carlo_master.m            # 16-worker parallel Monte Carlo campaign orchestrator
├── run_mission.m                   # Single-run telemetry, CSV export & 300-DPI plotter
├── run_mission_parallel.m          # Parallel worker wrapper with J2 Brouwer injection
├── fetch_solar_data.m              # Official NOAA/CelesTrak aeroSpaceWeatherData extractor
├── Propagation/
│   ├── propagate_orbit.m           # 50-day chunked RKF45 wrapper & ATOX state derivative
│   └── rkf45.m                     # Untouched Fehlberg 4(5) embedded integrator
├── Dynamics/
│   ├── get_attitude.m              # First-principles torque equilibrium & capture solver
│   ├── rates_drag.m                # Sentman FMF drag, billowing & bus wake shielding
│   ├── rates_SRP.m                 # Dual-cone SRP & UV reflectivity darkening
│   ├── rates_gravity_spherical.m   # EGM96 spherical harmonics (Order 2 / 4 / 10)
│   ├── rates_gravity_gradient.m    # Gravity-gradient torque
│   ├── attitude_dynamics.m         # Quaternion kinematics & Euler dynamics
│   ├── rates_sun.m / rates_moon.m  # Luni-solar third-body tidal perturbations
│   └── rates_twobody.m             # Newtonian two-body baseline
├── Environment/
│   ├── atmosphere.m                # Fliegel-Van Flandern JD + O(1) lookup + NRLMSISE-00
│   ├── solar_weather_database.mat  # 30,682-day NOAA/CelesTrak space weather grid
│   ├── eclipse.m                   # Dual-cone Umbra/Penumbra fractional illumination
│   ├── solar_position.m            # Analytical solar ephemeris
│   └── lunar_position.m            # Analytical lunar ephemeris
├── Materials/                      # Aluminized_Kapton, Aluminized_Mylar, CP1_Polyimide, Teflon_FEP
├── Spacecraft/                     # CubeSat_1U, CubeSat_3U, CubeSat_6U, CubeSat_12U
├── Analysis/                       # Orbital element history, mission report & 300-DPI plotters
└── docs/research_paper_foundation/ # 5-Volume Mathematics, Physics, HPC & Literature Codex
```

---

## Running the Simulation

### 1. Single Deterministic Mission
```bash
matlab -batch "master_simulation"
```
Outputs `Simulation_Data_<Tag>_<Timestamp>.csv` and four 300-DPI PNG plots (`_Altitude_Decay.png`, `_Sail_Area.png`, `_Orbital_Elements.png`, `_3D_Trajectory.png`).

### 2. Parallel Monte Carlo Campaign (Linux / HPC Workstation)
```bash
matlab -batch "monte_carlo_master"
```
Outputs `MC_<Sat>_<Mat>_<Alt>km_<Mass>kg_Summary.csv`, `_Results.mat`, `_Altitude.png`, and a dual-panel `_Area.png` (Physical Membrane ATOX Health + Attitude-Projected Effective Drag Area $A_{\text{eff}}$).

---

## Research Paper Foundation Codex

Complete mathematical derivations, numerical proofs, chronological development logs, and literature benchmarks are archived in [`docs/research_paper_foundation/`](docs/research_paper_foundation/):
1. [Volume 1: Chronological Development Genealogy & Git Forensic Log](docs/research_paper_foundation/VOLUME_1_CHRONOLOGICAL_DEVELOPMENT_AND_GIT_LOG.md)
2. [Volume 2: First-Principles Mathematical & Physical Formulation Codex](docs/research_paper_foundation/VOLUME_2_MATHEMATICAL_AND_PHYSICAL_FORMULATION.md)
3. [Volume 3: Computational Architecture & Numerical Analysis](docs/research_paper_foundation/VOLUME_3_COMPUTATIONAL_ARCHITECTURE_AND_NUMERICAL_ANALYSIS.md)
4. [Volume 4: Literature Review & Resolution of the CanX-7 Deorbit Paradox](docs/research_paper_foundation/VOLUME_4_LITERATURE_REVIEW_AND_CANX7_VALIDATION_BENCHMARK.md)
5. [Volume 5: Research Paper Master Blueprint](docs/research_paper_foundation/VOLUME_5_RESEARCH_PAPER_MASTER_BLUEPRINT.md)
