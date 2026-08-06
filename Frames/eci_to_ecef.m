% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function state_ecef = eci_to_ecef(t, state_eci, jd0)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Converts a propagated ECI state history into an ECEF state history.

    Inputs
    ------

        t           Time vector (s)

        state_eci  Nx6 matrix

                    Columns

                    1   x
                    2   y
                    3   z
                    4   vx
                    5   vy
                    6   vz

        jd0         Initial Julian Date

    Output
    ------

        state_ecef Nx6 matrix

                    Columns

                    1   x
                    2   y
                    3   z
                    4   vx
                    5   vy
                    6   vz

    Requires
    --------

        gmst.m

%}
% ------------------------------------------------------------------------

%% Earth Rotation Rate

omegaEarth = 7.2921150e-5;      % rad/s

%% Allocate Memory

N = length(t);

state_ecef = zeros(size(state_eci));

%% Convert Every State

for k = 1:N

    %% Current Julian Date

    jd = jd0 + t(k)/86400;

    %% Greenwich Sidereal Time

    theta = gmst(jd);

    %% Rotation Matrix (ECI -> ECEF)

    R = [ ...
        cos(theta)  sin(theta) 0
        -sin(theta)  cos(theta) 0
        0            0     1];

    %% Position

    r_eci = state_eci(k,1:3)';

    r_ecef = R*r_eci;

    %% Velocity

    v_eci = state_eci(k,4:6)';

    omega = [0;0;omegaEarth];

    v_ecef = R*(v_eci - cross(omega,r_eci));

    %% Store

    state_ecef(k,:) = [r_ecef' v_ecef'];

end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
