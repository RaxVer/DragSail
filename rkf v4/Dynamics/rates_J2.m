% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function a_J2 = rates_J2(state, mu, J2, Re)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the acceleration due to the J2 oblateness perturbation.

    Inputs
    ------
    state   : 6x1 spacecraft state vector
              [x; y; z; vx; vy; vz]

    mu      : Gravitational parameter (km^3/s^2)

    J2      : Second zonal harmonic coefficient

    Re      : Mean equatorial radius of the central body (km)

    Output
    -------
    a_J2    : 3x1 J2 acceleration vector (km/s^2)

    Notes
    -----
    This function computes ONLY the J2 perturbation acceleration.

    It does NOT include central-body gravity.

    It is intended to be called by higher-level propagation functions
    such as propagate_J2.m or rates_full.m.

    Units
    -----
    Position      : km
    Velocity      : km/s
    Acceleration  : km/s^2
    Time          : s
%}
% ------------------------------------------------------------------------

%% Extract position

x = state(1);
y = state(2);
z = state(3);

%% Radius

r = sqrt(x^2 + y^2 + z^2);

r2 = r^2;
z2 = z^2;

%% Common factor

K = (3/2) * J2 * mu * Re^2 / r^5;

%% J2 acceleration

ax = K * x * (5*z2/r2 - 1);

ay = K * y * (5*z2/r2 - 1);

az = K * z * (5*z2/r2 - 3);

%% Return acceleration vector

a_J2 = [
    ax;
    ay;
    az
    ];

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
