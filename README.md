# Dassault Digital Twin: Version 2.0 (Kinematic Tumble Engine)

## Overview
Version 2.0 establishes the foundational **Kinematic Attitude Framework** for the Dassault Systemes 6U CubeSat Digital Twin. It transitions the orbital engine from a simplified point-mass sphere (cannonball) into a mathematically rigorous 3-Dimensional rectangular prism.

This baseline focuses on **Kinematic Attitude Projections**—calculating the real-time effective cross-sectional area of the satellite based on its orientation relative to the atmospheric wind vector.

## Key Features

### 1. 3D Geometric Modeling
The satellite is defined geometrically rather than by a static Area-to-Mass ratio. It simulates a standard 6U CubeSat ($10 \text{ cm} \times 22.6 \text{ cm} \times 34 \text{ cm}$). The engine mathematically tracks all three pairs of orthogonal faces.

### 2. Velocity-Vector Local Horizontal (VVLH) Frame
The engine continuously computes the VVLH coordinate system based on the orbital state vector:
- **X-axis:** Aligned directly into the relative atmospheric wind vector ($\hat{v}_{rel}$).
- **Y-axis:** Aligned with the orbit normal vector.
- **Z-axis:** Completes the triad (Nadir pointing).

### 3. Dynamic Area Projection (Dot Products)
A Direction Cosine Matrix (DCM) is generated based on dummy Euler angles (Pitch, Yaw, Roll). This DCM rotates the satellite's physical faces into the absolute ECI frame. The engine then performs a mathematical dot product (cosine projection) between the face normal vectors and the wind vector.

$$ A_{eff} = \sum | \hat{n}_{face} \cdot \hat{v}_{rel} | \times A_{face} $$

This elegantly calculates the exact aerodynamic cross-section presented to the atmosphere at any millisecond, completely removing the need for hardcoded drag areas.

## Usage
1. Set MATLAB current folder to `Version_2.0/`.
2. Run `addpath(genpath(pwd));`
3. Execute the mission controller:
```matlab
Display.Mode = 'both';
Display.PlaybackSpeed = 50;
run_mission([7000 0 0], [0 7.5 1], 86400, CubeSat_6U(), {'Drag', 'SRP'}, Display);
```

## Branch Information
This README tracks the **`random-tumble`** branch. It serves as the un-stabilized, non-deployed baseline where attitude is fully configurable via dummy Euler angles in `CubeSat_6U.m`.
