% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function [t, state] = propagate_orbit( ...
    r0, ...
    v0, ...
    tspan, ...
    sc, ...
    effects, ...
    tolerance, ...
    jd0)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Numerically propagates an orbit including user-selected perturbations.

    Inputs
    ------

    r0          Initial position vector (km)

    v0          Initial velocity vector (km/s)

    tspan       Time interval
                [t0 tf] (s)

    sc          Spacecraft properties structure
                (Generic_Spacecraft.m)

    effects     Cell array of enabled perturbations

                Example:

                {'J2','Drag','SRP','Sun','Moon'}

    tolerance   (Optional)
                RKF45 integration tolerance

    jd0         (Optional)
                Initial Julian Date for solar cycle/space weather synchronization.

    Outputs
    -------

    t           Time vector (s)

    state       State history

                Columns:

                1   x
                2   y
                3   z
                4   vx
                5   vy
                6   vz

    Requires
    --------

        rkf45.m

        rates_twobody.m
        rates_J2.m
        rates_drag.m
        rates_SRP.m
        rates_sun.m
        rates_moon.m

        Generic_Spacecraft.m
%}
% ------------------------------------------------------------------------

%% Check inputs

if nargin < 5
    error('Not enough input arguments.');
end

if nargin < 6
    tolerance = 1e-8;
end

%% Earth Constants

mu = 398600.4415;          % km^3/s^2

Re = 6378.1363;            % km

J2 = 1.082626683e-3;

%% Initial Julian Date

if nargin < 7 || isempty(jd0)
    jd0 = juliandate(datetime('now','TimeZone','UTC'));
end

%% Parse Enabled Perturbations

useJ2   = any(strcmpi(effects,'J2'));

useDrag = any(strcmpi(effects,'Drag'));

useSRP  = any(strcmpi(effects,'SRP'));

useSun  = any(strcmpi(effects,'Sun'));

useMoon = any(strcmpi(effects,'Moon'));

%% Extract Spacecraft Properties

mass = sc.mass;

Cd = sc.Cd;

Cr = sc.Cr;

A_drag = sc.A_drag;

A_SRP = sc.A_SRP;

%% Initial State Vector

state0 = [r0(:); v0(:)];

    %% Crash Detection Event
    % Stop simulation if the altitude drops below 100 km (fiery death)
    crash_altitude = 100; % km
    crash_event = @(t, state) norm(state(1:3)) < (Re + crash_altitude);

    %% Numerical Integration
    [t,state] = rkf45( ...
        @orbital_dynamics, ...
        tspan, ...
        state0, ...
        tolerance, ...
        crash_event);
%% =======================================================================
%% Local Dynamics Function
%% =======================================================================

    function dydt = orbital_dynamics(t, state)

        %% Current Julian Date

        jd = jd0 + t/86400;

        %% Extract Position and Velocity

        r = state(1:3);
        v = state(4:6);


        %% High-Order Gravity (EGM96)
        % Spherical harmonics include the central two-body term.
        % If J2 is enabled, we use EGM96. If not, we just use Two-Body.
        
        if useJ2
            a_total = rates_gravity_spherical(state, jd);
        else
            a_total = rates_twobody(state, mu);
        end

        %% Atmospheric Drag

        if useDrag
            a_total = a_total + rates_drag(state, jd, sc);
        end

        %% Solar Radiation Pressure

        if useSRP
            a_total = a_total + rates_SRP( ...
                state, ...
                jd, ...
                sc);
        end

        %% Solar Third-Body Gravity

        if useSun
            a_total = a_total + rates_sun( ...
                state, ...
                jd);
        end

        %% Lunar Third-Body Gravity

        if useMoon
            a_total = a_total + rates_moon( ...
                state, ...
                jd);
        end

        %% State Derivative

        dydt = [
            v(:);
            a_total(:)
            ];

    end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
