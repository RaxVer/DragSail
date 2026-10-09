# DragSail Digital Twin (Version 7)
### High-Fidelity 14-DOF Orbital Mechanics & Degradation Engine

This repository contains the **Version 7 DragSail Digital Twin**, a research-grade orbital simulation engine designed to model the long-term deorbit dynamics of thin-film drag sails in Low Earth Orbit (LEO).

Unlike standard generalized propagators (like SGP4 or secular averaging), this engine uses a pure **Runge-Kutta-Fehlberg 4(5) (RKF45)** numerical integrator to continuously solve a fully coupled 14-element state vector (`[r, v, q, w, Area]`). It accurately simulates complex, non-conservative aerodynamic and attitude perturbations at a micro-step level.

---

## 🚀 Key Physics Models

### 1. Free Molecular Flow & Sentman GSI
Standard aerodynamics do not apply in LEO. The engine uses the **Sentman Gas-Surface Interaction (GSI) model** to calculate dynamic drag coefficients ($C_D$) based on atmospheric molecular temperature, molecular speed ratio, and the continuous tumbling Angle of Attack (AoA).

### 2. Space Weather (NRLMSISE-00)
Atmospheric density is calculated using the US Naval Research Laboratory's **NRLMSISE-00** empirical model. The simulation ingests historical and predicted Solar Flux ($F_{10.7}$) and Geomagnetic indices ($A_p$), allowing the sail's decay to dynamically react to the 11-year solar cycle.

### 3. Structural Warping & Billowing
Drag sails are not rigid bodies. Under dynamic pressure ($P_{dyn}$), the sail billows, reducing its effective frontal area. This code includes a structural deflation factor tied directly to the **Young's Modulus ($E$)** of the selected material (Kapton/Mylar).

### 4. Thermal-Optical Degradation
As the sail ages in the LEO environment due to Atomic Oxygen (ATOX) and UV radiation, its absorptivity increases. The engine dynamically reduces the reflectivity coefficient ($C_R$) over the satellite's lifetime, dampening the Solar Radiation Pressure (SRP) vectors.

### 5. High-Order Perturbations
*   **Gravity Gradient Torque:** Actively induces chaotic tumbling by mapping the differential gravitational pull across the deployed boom geometry.
*   **J2-J6 Spherical Harmonics:** Models the Earth's oblateness for accurate nodal regression.
*   **Luni-Solar Ephemeris:** Third-body gravitational perturbations from the Sun and Moon.
*   **Dual-Cone Eclipse:** Analyzes Umbra and Penumbra transitions for highly accurate SRP shadow mapping.

---

## 💻 Running the Simulation

### 1. Standard Single Run
To run a single, deterministic simulation of the satellite's lifespan:
1. Open MATLAB.
2. Ensure the **Aerospace Toolbox** is installed.
3. Open and run `run_mission.m`.
4. The output will be logged as a `.csv` file in the root directory.

### 2. Monte Carlo Statistical Analysis
For research paper graphics and confidence intervals, use the Parallel Monte Carlo script. This requires a multi-core processor (e.g., 40-thread Xeon) and the **Parallel Computing Toolbox**.
1. Open MATLAB.
2. Run `monte_carlo_master.m`.
3. The script will inject 1-sigma uncertainties into altitude, atmospheric conditions, and material stiffness, executing dozens of simulations simultaneously across all logical cores.

---

## ⚙️ Requirements
*   **MATLAB R2023b or higher**
*   Aerospace Toolbox
*   Parallel Computing Toolbox (For Monte Carlo executions)
*   Optimization Toolbox

*Note: Legacy `.csv` logs and outdated secular engines have been permanently purged from this branch to maintain research fidelity.*
