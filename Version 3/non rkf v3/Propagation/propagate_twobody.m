% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function [t, state] = propagate_twobody(r0, v0, tspan, mu, tolerance)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Numerically propagates an orbit using the unperturbed two-body
    equations of motion.

    Inputs:

        r0          Initial position vector (km)

        v0          Initial velocity vector (km/s)

        tspan       Time interval
                    [t0 tf] (s)

        mu          Gravitational parameter
                    (km^3/s^2)

        tolerance   (Optional)
                    RKF45 integration tolerance

    Outputs:

        t           Time vector (s)

        state       State history

                    Columns:
                    1  x
                    2  y
                    3  z
                    4  vx
                    5  vy
                    6  vz

    Requires:

        rkf45.m
        rates_twobody.m
%}
% ------------------------------------------------------------------------

%% Check inputs

if nargin < 4
    error('Not enough input arguments.');
end

if nargin < 5
    tolerance = 1e-8;
end

%% Build initial state vector

state0 = [r0(:); v0(:)];

%% Numerical integration

[t, state] = rkf45( ...
    @(t,state) rates_twobody(t, state, mu), ...
    tspan, ...
    state0, ...
    tolerance);

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
