% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function fig = plot_orbital_elements(t, coe, state, visible_mode)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Plots the evolution of the orbital elements throughout the mission.
%}
% ------------------------------------------------------------------------

if nargin < 4 || isempty(visible_mode)
    visible_mode = 'off';
end

Re = 6378.1363;
time = t / 86400;
r = vecnorm(state(:,1:3), 2, 2);
altitude = r - Re;

fig = figure('Name', 'Orbital Element History', ...
             'NumberTitle', 'off', ...
             'Visible', visible_mode, ...
             'Color', 'w', ...
             'Position', [100 100 1000 750]);

subplot(3,2,1)
plot(time, coe(:,1), 'LineWidth', 1.5)
grid on
xlabel('Time (days)')
ylabel('a (km)')
title('Semi-major Axis')

subplot(3,2,2)
plot(time, coe(:,2), 'LineWidth', 1.5)
grid on
xlabel('Time (days)')
ylabel('e')
title('Eccentricity')

subplot(3,2,3)
plot(time, coe(:,3), 'LineWidth', 1.5)
grid on
xlabel('Time (days)')
ylabel('Inclination (deg)')
title('Inclination')

subplot(3,2,4)
plot(time, coe(:,4), 'LineWidth', 1.5)
grid on
xlabel('Time (days)')
ylabel('RAAN (deg)')
title('RAAN')

subplot(3,2,5)
plot(time, coe(:,5), 'LineWidth', 1.5)
grid on
xlabel('Time (days)')
ylabel('\omega (deg)')
title('Argument of Perigee')

subplot(3,2,6)
plot(time, altitude, 'LineWidth', 1.5)
grid on
xlabel('Time (days)')
ylabel('Altitude (km)')
title('Altitude')

sgtitle('Orbital Element Evolution')

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
