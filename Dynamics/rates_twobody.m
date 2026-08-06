% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function a_twobody = rates_twobody(state, mu)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the acceleration due to central-body gravity.

    Inputs
    ------
    state   : 6x1 Cartesian state vector

              state =
              [x
               y
               z
               vx
               vy
               vz]

    mu      : Gravitational parameter of the central body (km^3/s^2)

    Output
    ------
    a_twobody : 3x1 two-body gravitational acceleration (km/s^2)

    Dynamics
    --------
    Computes ONLY the central-body gravitational acceleration

            a = -mu*r/|r|^3

    Units
    -----
    Position      : km
    Velocity      : km/s
    Acceleration  : km/s^2
    Time          : s

    Notes
    -----
    This function computes ONLY the gravitational acceleration.
    The state derivative is assembled later inside the propagator.
%}
% ------------------------------------------------------------------------

%% Extract position vector

r = state(1:3);

%% Position magnitude

r_mag = norm(r);

%% Central-body gravitational acceleration

a_twobody = -mu * r / r_mag^3;

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
