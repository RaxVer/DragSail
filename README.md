# Dassault Digital Twin: Version 3.0 (Interactive Drag Sails)

## Overview
Version 3.0 builds upon the kinematic framework of V2.0 to introduce **Deployable Drag Sails** and **Physical Aerodynamic Restoring Torque**. It upgrades the visualizer into a truly interactive simulation, allowing the user to trigger complex physical state changes mid-flight.

## Key Features

### 1. Interactive UI Re-Integration
The 3D Visualizer (`mission_viewer.m`) has been upgraded from a static playback tool into a live interactive engine. It features a **DEPLOY SAILS** button.
When clicked mid-flight:
1. The engine pauses the visual playback.
2. It overrides the spacecraft state, mathematically deploying the drag sails.
3. It re-integrates the exact ODEs (`rkf45`) for the remainder of the orbit using the high-drag profile.
4. It seamlessly stitches the new trajectory onto the old one and resumes playback without dropping a frame.

### 2. Aerodynamic Restoring Torque (The Shuttlecock Effect)
The engine calculates the exact aerodynamic torque created by the drag sail:
$$ \vec{\tau}_{aero} = \vec{r}_{cp} \times \vec{F}_{drag} $$
- **$\vec{r}_{cp}$**: The vector from the Center of Mass to the Center of Aerodynamic Pressure.
By configuring the sail to deploy at the `'back'` of the satellite, the Center of Pressure shifts drastically behind the Center of Mass. This creates a massive restoring torque, mathematically proving the satellite will naturally aerostabilize into a "Dart" configuration.

### 3. VVLH Aerostabilization
When the sails deploy, the engine calculates the area spike ($+ 4.0 \text{ m}^2$). Because of the massive restoring torque, the engine automatically overrides the dummy attitude profile and rigidly locks the satellite into the VVLH frame (Pitch=0, Yaw=0, Roll=0). This ensures the sail perfectly catches the wind at 90 degrees ($\cos(0) = 1$) for maximum deceleration.

## Usage
1. Set MATLAB current folder to `Version_3.0/`.
2. Run `addpath(genpath(pwd));`
3. Execute the interactive controller:
```matlab
Display.Mode = 'both';
Display.PlaybackSpeed = 50;
run_mission([7000 0 0], [0 7.5 1], 86400, CubeSat_6U(), {'Drag', 'SRP'}, Display);
```
4. Click **START SIMULATION**, then click **DEPLOY SAILS** mid-flight to trigger the live re-integration sequence.

## Branch Information
This README tracks the **`dragsail`** branch. It serves as the deployable, high-drag baseline model for evaluating deorbiting performance.
