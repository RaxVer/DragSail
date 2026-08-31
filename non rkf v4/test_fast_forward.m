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

sc.attitude_mode = 'tumbling';
effects = {'J2', 'Drag', 'SRP'};
Display.Mode = 'fast-forward'; % Fast forward execution

% Define simulation start date (Julian Date)
start_date = juliandate(datetime(2001, 1, 1, 'TimeZone', 'UTC')); 
disp(['Testing Version 5 (Rigid Body + Dynamic Solar Cycles). Start Date: ', datestr(datetime(start_date, 'ConvertFrom', 'juliandate'))]);

[t, state] = propagate_orbit(r0, v0, [0 duration], sc, effects, 1e-8, start_date);

disp('Running Fast-Forward simulation with Drag Sail DEPLOYED...');
run_mission(r0, v0, duration, sc, {'Drag', 'SRP'}, Display);
