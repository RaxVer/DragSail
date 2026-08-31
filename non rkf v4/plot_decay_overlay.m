% plot_decay_overlay.m
clc; clear; close all;
addpath(genpath(pwd));

Re = 6378.1363;
alt0 = 500;
r0 = [Re + alt0, 0, 0];
v_circ = sqrt(398600.4418 / (Re + alt0));
v0 = [0, v_circ*cosd(51.6), v_circ*sind(51.6)]; % 51.6 deg inclination

effects = {'Drag', 'SRP', 'J2', 'Sun', 'Moon'};
duration_max = 20 * 365.25 * 86400; % Max 20 years to cap it

disp('Simulating Stowed Configuration...');
sc_stowed = CubeSat_6U();
sc_stowed.sail.is_deployed = false;
[t_stowed, state_stowed] = fast_forward_orbit(r0, v0, [0 duration_max], sc_stowed, effects);

disp('Simulating Deployed Configuration...');
sc_deployed = CubeSat_6U();
sc_deployed.sail.is_deployed = true;
[t_deployed, state_deployed] = fast_forward_orbit(r0, v0, [0 duration_max], sc_deployed, effects);

% Calculate Altitudes
alt_stowed = vecnorm(state_stowed(:,1:3), 2, 2) - Re;
alt_deployed = vecnorm(state_deployed(:,1:3), 2, 2) - Re;

% Convert time to years
t_stowed_yrs = t_stowed / (365.25 * 86400);
t_deployed_yrs = t_deployed / (365.25 * 86400);

% Plot Overlay
figure('Name', 'Altitude Decay Overlay', 'Color', 'k');
plot(t_stowed_yrs, alt_stowed, 'r', 'LineWidth', 2);
hold on;
plot(t_deployed_yrs, alt_deployed, 'g', 'LineWidth', 2);

% Styling
set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
grid on;
ax = gca;
ax.GridColor = [0.3 0.3 0.3];
title('Orbital Decay: Drag Sail vs. Natural Decay', 'Color', 'w');
xlabel('Time (Years)', 'Color', 'w');
ylabel('Altitude (km)', 'Color', 'w');
legend({'Stowed (Natural Decay)', 'Deployed (4.0 m^2 Drag Sail)'}, 'TextColor', 'w', 'Color', 'none', 'Location', 'best');
hold off;

disp('Graph Generated successfully.');
