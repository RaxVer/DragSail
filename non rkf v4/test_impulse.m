% test_impulse.m
% Tests the impulsive maneuver and then decays via Fast-Forward Engine.

clc; clear; close all;
addpath(genpath(pwd));

% Standard CubeSat parameters (STOWED sail!)
sc = CubeSat_6U();
sc.sail.is_deployed = false; 

% Initial orbit (622km altitude circular)
r0 = [7000, 0, 0]; % km
v0 = [0, 7.5, 1];  % km/s

% Apply the de-accelerating impulse!
% Let's use 20 m/s for the professor's comparison.
delta_v = 20; % m/s
disp(['Applying ', num2str(delta_v), ' m/s retrograde impulse...']);

state_0 = [r0(:); v0(:)];
state_after = apply_impulse(state_0, delta_v);

r0_new = state_after(1:3);
v0_new = state_after(4:6);

% 15 years in seconds (takes longer with stowed sail!)
duration = 15 * 365.25 * 86400;

Display.Mode = 'fast-forward';

disp('Running Fast-Forward simulation with Stowed Configuration...');
run_mission(r0_new', v0_new', duration, sc, {'Drag', 'SRP'}, Display);
