# Orbital Decay Simulator - Version 3 Baseline

This folder serves as the archived **Version 3 Baseline** of the high-fidelity orbital decay simulator for the Dassault Systèmes Workshop. 

## Contents
This folder contains the two primary engines fully verified and mathematically proven:
1. **rkf v3:** The High-Fidelity Step-Integrator Engine. Uses a Runge-Kutta 4(5) ODE solver to integrate exact Cartesian states second-by-second.
2. **non rkf v3:** The Fast-Forward Secular Engine. Uses Gauss Variational Equations to average perturbations and integrate massive leaps in time over decades.

## Current Capabilities (Baseline Physics)
* **Atmosphere:** NRLMSISE-00 Space Weather model (with static F10.7 and Ap values).
* **Gravity:** 10x10 EGM96 Spherical Harmonics model.
* **Attitude:** Cauchy's Convexity Theorem for chaotic tumbling cross-sectional area.
* **Drag:** Static Free-Molecular Flow approximation ($C_d = 2.2$).
* **SRP:** Point-source cylindrical shadow (Umbra only).

**Note:** All future development, including the Sentman gas-surface interactions, ray-traced exact self-shadowing, and Monte Carlo solar forecasting, will be implemented in the `Version 4` directory. This folder is preserved as a mathematically verified baseline.
