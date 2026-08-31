% test_500km.m
% Tests decay from 500km altitude for both stowed and deployed configurations.

clc; clear; close all;
addpath(genpath(pwd));

Re = 6378.1363;
alt0 = 170;
r0 = [Re + alt0, 0, 0];
v_circ = sqrt(398600.4418 / (Re + alt0));
v0 = [0, v_circ*cosd(51.6), v_circ*sind(51.6)]; % 51.6 deg inclination

Display.Mode = 'fast-forward';

%% Simulation 1: Stowed
disp('======================================================');
disp('SIMULATION 1: STOWED (NATURAL DECAY) FROM 500 KM');
disp('======================================================');
sc_stowed = CubeSat_6U();
sc_stowed.sail.is_deployed = false;
duration_stowed = 20 * 365.25 * 86400; % 20 years
run_mission(r0, v0, duration_stowed, sc_stowed, {'Drag', 'SRP'}, Display);

%% Simulation 2: Deployed Sail
disp('======================================================');
disp('SIMULATION 2: DRAG SAIL DEPLOYED FROM 500 KM');
disp('======================================================');
sc_deployed = CubeSat_6U();
sc_deployed.sail.is_deployed = true;
duration_deployed = 1 * 365.25 * 86400; % 1 year
run_mission(r0, v0, duration_deployed, sc_deployed, {'Drag', 'SRP'}, Display);
