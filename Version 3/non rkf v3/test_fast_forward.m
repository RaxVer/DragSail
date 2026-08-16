% test_fast_forward.m
% Tests the Fast-Forward engine to find the decay time of the drag sail.

clc; clear; close all;
addpath(genpath(pwd));

% Standard CubeSat parameters
sc = CubeSat_6U();
sc.sail.is_deployed = true; % Drag sail is active!

% Initial orbit (622km altitude circular)
r0 = [7000, 0, 0]; % km
v0 = [0, 7.5, 1];  % km/s

% 5 years in seconds
duration = 5 * 365.25 * 86400;

Display.Mode = 'fast-forward';

disp('Running Fast-Forward simulation with Drag Sail DEPLOYED...');
run_mission(r0, v0, duration, sc, {'Drag', 'SRP'}, Display);
