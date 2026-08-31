% test_v3.m
% Simple script to test Version 3.0 compilation and execution
addpath(genpath(pwd));
Re = 6378.1363;
h = 500;
r0 = [Re+h; 0; 0];
v0 = [0; sqrt(398600.4418/(Re+h)); 0];
tf = 5400; % 1.5 hours (1 orbit)
sc = CubeSat_6U();
sc.attitude_mode = 'tumbling';
effects = {'J2', 'Drag', 'SRP'};
Display.Mode = 'none'; % Do not plot for headless execution
disp('Testing Version 3.0...');
[t, state] = propagate_orbit(r0, v0, [0 tf], sc, effects);
disp('Version 3.0 Test Successful! Final altitude (km):');
disp(norm(state(end,1:3)) - Re);
