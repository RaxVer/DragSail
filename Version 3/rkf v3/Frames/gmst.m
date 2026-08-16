% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function theta = gmst(jd)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the Greenwich Mean Sidereal Time (GMST).

    Input
    -----

        jd      Julian Date (UTC)

    Output
    ------

        theta   Greenwich Mean Sidereal Time (radians)

    Reference
    ---------

        Vallado, Fundamentals of Astrodynamics and Applications
        4th Edition

%}
% ------------------------------------------------------------------------

%% Julian Centuries Since J2000

T = (jd - 2451545.0)/36525;

%% GMST (degrees)

theta_deg = ...
    280.46061837 ...
    + 360.98564736629*(jd - 2451545.0) ...
    + 0.000387933*T^2 ...
    - (T^3)/38710000;

%% Wrap to [0,360)

theta_deg = mod(theta_deg,360);

%% Convert to Radians

theta = deg2rad(theta_deg);

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
