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

q0 = [1; 0; 0; 0];
w0 = [0.01; 0.01; 0.01]; % Slight initial tumble (rad/s)

if isfield(sc, 'sail') && sc.sail.is_deployed
    A0 = sc.sail.area;
    state0 = [r0(:); v0(:); q0(:); w0(:); A0];
else
    state0 = [r0(:); v0(:); q0(:); w0(:)];
end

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

        %% Extract State Vectors
        r = state(1:3);
        v = state(4:6);
        q = state(7:10);
        w = state(11:13);
        
        % We will use a 14th element for sail area dynamically eroding via ATOX
        % But we only need it if material is deployed. We handle this inside
        % rates_drag which reads state(14) directly.

        %% High-Order Gravity (EGM96)
        if useJ2
            a_total = rates_gravity_spherical(state, jd);
        else
            a_total = rates_twobody(state, mu);
        end

        %% Torques Initialization
        T_total = [0; 0; 0];

        %% Atmospheric Drag
        if useDrag
            [a_drag, T_drag] = rates_drag(state, jd, sc);
            a_total = a_total + a_drag;
            T_total = T_total + T_drag;
        end

        %% Solar Radiation Pressure
        if useSRP
            [a_SRP, T_SRP] = rates_SRP(state, jd, sc);
            a_total = a_total + a_SRP;
            T_total = T_total + T_SRP;
        end

        %% Third-Body Gravity
        if useSun
            a_total = a_total + rates_sun(state, jd);
        end
        if useMoon
            a_total = a_total + rates_moon(state, jd);
        end
        
        %% Gravity Gradient Torque
        T_total = T_total + rates_gravity_gradient(state, sc);

        %% Attitude Dynamics (Quaternions & Omega)
        [dq, dw] = attitude_dynamics(q, w, T_total, sc.inertia);
        
        %% ATOX Degradation (Optional 14th State)
        dA_dt = 0;
        if length(state) >= 14 && isfield(sc, 'sail') && sc.sail.is_deployed && isfield(sc.sail, 'material')
            alt_km = norm(r) - Re;
            atox_dens = 1e9 * exp(-(alt_km - 400)/50);
            v_cm = norm(v) * 1e5; 
            flux = atox_dens * v_cm;
            
            % Extract ATOX Yield dynamically
            if isfield(sc.sail.material, 'atox_yield')
                yield = sc.sail.material.atox_yield;
            else
                yield = 3e-24;
            end
            
            thickness_loss_cm = flux * yield; % cm/s
            thickness_loss_m = thickness_loss_cm / 100; % m/s
            
            % dA/dt: linear area decay (perforation model) from 100% to 0% as thickness hits 0.
            % We base this on the initial fixed Area and Thickness to ensure a linear slope.
            dA_dt = -sc.sail.area * (thickness_loss_m / sc.sail.material.thickness);
        end

        %% State Derivative
        dydt = [
            v(:);
            a_total(:);
            dq(:);
            dw(:)
        ];
        
        if length(state) >= 14
            dydt = [dydt; dA_dt];
        end

    end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
