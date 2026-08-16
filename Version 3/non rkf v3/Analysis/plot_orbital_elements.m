% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function plot_orbital_elements(t, coe, state)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Plots the evolution of the orbital elements throughout the mission.

    Inputs
    ------

        t       Time vector (s)

        coe     Orbital element history

                Columns

                1   Semi-major Axis (km)
                2   Eccentricity
                3   Inclination (deg)
                4   RAAN (deg)
                5   Argument of Perigee (deg)
                6   True Anomaly (deg)

        state   Propagated state history (Nx6)

%}
% ------------------------------------------------------------------------

%% Earth Radius

Re = 6378.1363;

%% Time (Days)

time = t/86400;

%% Altitude

r = vecnorm(state(:,1:3),2,2);

altitude = r - Re;

%% Create Figure

figure('Name','Orbital Element History',...
       'NumberTitle','off');

%% Semi-major Axis

subplot(3,2,1)

plot(time,coe(:,1),'LineWidth',1.5)

grid on

xlabel('Time (days)')

ylabel('a (km)')

title('Semi-major Axis')

%% Eccentricity

subplot(3,2,2)

plot(time,coe(:,2),'LineWidth',1.5)

grid on

xlabel('Time (days)')

ylabel('e')

title('Eccentricity')

%% Inclination

subplot(3,2,3)

plot(time,coe(:,3),'LineWidth',1.5)

grid on

xlabel('Time (days)')

ylabel('Inclination (deg)')

title('Inclination')

%% RAAN

subplot(3,2,4)

plot(time,coe(:,4),'LineWidth',1.5)

grid on

xlabel('Time (days)')

ylabel('RAAN (deg)')

title('RAAN')

%% Argument of Perigee

subplot(3,2,5)

plot(time,coe(:,5),'LineWidth',1.5)

grid on

xlabel('Time (days)')

ylabel('\omega (deg)')

title('Argument of Perigee')

%% Altitude

subplot(3,2,6)

plot(time,altitude,'LineWidth',1.5)

grid on

xlabel('Time (days)')

ylabel('Altitude (km)')

title('Altitude')

sgtitle('Orbital Element Evolution')

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
