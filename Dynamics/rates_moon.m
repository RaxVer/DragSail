% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function a_moon = rates_moon(state, jd)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the third-body gravitational acceleration due to the Moon.

    Inputs
    ------
    state   : 6x1 spacecraft state vector
              [x; y; z; vx; vy; vz]

    jd      : Julian Date

    Output
    ------
    a_moon  : 3x1 Moon gravitational acceleration (km/s^2)

    Notes
    -----
    - Uses Curtis lunar_position.m
    - Computes ONLY the Moon's perturbing acceleration.
    - Returns acceleration in the ECI frame.

    Units
    -----
    Position      : km
    Velocity      : km/s
    Acceleration  : km/s^2
%}
% ------------------------------------------------------------------------

%% Moon gravitational parameter

mu_moon = 4902.800066;          % km^3/s^2

%% Spacecraft position

r = state(1:3);

%% Moon position (Earth -> Moon)

r_M = lunar_position(jd);
r_M = r_M(:);

%% Vector from spacecraft to Moon

r_SC_Moon = r_M - r;

%% Third-body acceleration

a_moon = mu_moon * ( ...
    r_SC_Moon / norm(r_SC_Moon)^3 ...
    - r_M       / norm(r_M)^3 );

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
