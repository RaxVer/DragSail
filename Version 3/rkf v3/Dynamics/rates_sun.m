% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function a_sun = rates_sun(state, jd)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the third-body gravitational acceleration due to the Sun.

    Inputs
    ------
    state   : 6x1 spacecraft state vector
              [x; y; z; vx; vy; vz]

    jd      : Julian Date

    Output
    ------
    a_sun   : 3x1 Sun gravitational acceleration (km/s^2)

    Notes
    -----
    - Uses Curtis solar_position.m
    - Computes ONLY the Sun's perturbing acceleration.
    - Returns acceleration in the ECI frame.

    Units
    -----
    Position      : km
    Velocity      : km/s
    Acceleration  : km/s^2
%}
% ------------------------------------------------------------------------

%% Sun gravitational parameter

mu_sun = 1.32712440018e11;      % km^3/s^2

%% Spacecraft position

r = state(1:3);

%% Sun position (Earth -> Sun)

[~,~,r_S] = solar_position(jd);
r_S = r_S(:);

%% Vector from spacecraft to Sun

r_SC_Sun = r_S - r;

%% Third-body acceleration

a_sun = mu_sun * ( ...
    r_SC_Sun / norm(r_SC_Sun)^3 ...
    - r_S      / norm(r_S)^3 );

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
