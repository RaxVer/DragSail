function [t, state] = propagate_orbit( ...
    r0, ...
    v0, ...
    tspan, ...
    sc, ...
    effects, ...
    tolerance, ...
    jd0, ...
    checkpoint_tag)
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

if nargin < 6 || isempty(tolerance)
    tolerance = 1e-6;
end

%% Earth Constants

mu = 398600.4415;          % km^3/s^2

Re = 6378.1363;            % km

J2 = 1.082626683e-3;

%% Initial Julian Date

if nargin < 7 || isempty(jd0)
    jd0 = juliandate(datetime('now','TimeZone','UTC'));
end

if nargin < 8 || isempty(checkpoint_tag)
    checkpoint_tag = 'CanX7';
end

%% Parse Enabled Perturbations

useJ2   = any(strcmpi(effects,'J2'));

useDrag = any(strcmpi(effects,'Drag'));

useSRP  = any(strcmpi(effects,'SRP'));

useSun  = any(strcmpi(effects,'Sun'));

useMoon = any(strcmpi(effects,'Moon'));

%% Extract Spacecraft Properties
mass = sc.mass;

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

    %% Chunked Integration with Safe Checkpointing (50-Day Intervals)
    chunk_dt = 50 * 86400; % 50 simulated days
    t0_sim = tspan(1);
    tf_sim = tspan(2);
    
    use_checkpoint = ~strcmpi(checkpoint_tag, 'none');
    checkpoint_file = sprintf('checkpoint_%s.mat', checkpoint_tag);
    
    t_accum = [];
    state_accum = [];
    current_state = state0;
    current_t = t0_sim;
    
    if use_checkpoint && isfile(checkpoint_file)
        try
            cp = load(checkpoint_file);
            if isfield(cp, 't_accum') && isfield(cp, 'state_accum') && ~isempty(cp.t_accum)
                t_accum = cp.t_accum;
                state_accum = cp.state_accum;
                current_t = t_accum(end);
                current_state = state_accum(end, :)';
                r_now = norm(current_state(1:3));
                fprintf('\n==========================================================\n');
                fprintf(' [RESUME ENGINE] Valid checkpoint detected (%s)!\n', checkpoint_file);
                fprintf('   Elapsed Time : %.2f days (%.3f years)\n', current_t/86400, current_t/(86400*365.25));
                fprintf('   Altitude     : %.2f km\n', r_now - Re);
                fprintf('==========================================================\n\n');
            end
        catch ME
            fprintf(' [CHECKPOINT WARNING] Error loading checkpoint: %s. Starting fresh.\n', ME.message);
            t_accum = [];
            state_accum = [];
        end
    end
    
    while current_t < tf_sim
        next_t = min(current_t + chunk_dt, tf_sim);
        
        [t_chunk, state_chunk] = rkf45( ...
            @orbital_dynamics, ...
            [current_t next_t], ...
            current_state, ...
            tolerance, ...
            crash_event);
        
        if isempty(t_accum)
            t_accum = t_chunk;
            state_accum = state_chunk;
        else
            t_accum = [t_accum; t_chunk(2:end)];
            state_accum = [state_accum; state_chunk(2:end, :)];
        end
        
        current_t = t_accum(end);
        current_state = state_accum(end, :)';
        r_now = norm(current_state(1:3));
        alt_now = r_now - Re;
        
        if use_checkpoint
            try
                temp_file = sprintf('checkpoint_temp_%s.mat', checkpoint_tag);
                save(temp_file, 't_accum', 'state_accum', '-v7');
                movefile(temp_file, checkpoint_file);
            catch
            end
        end
        
        fprintf('[CHECKPOINT] Day %.1f / %.1f (%.2f yrs) | Alt: %.2f km | dt_chunk: %.1f days\n', ...
            current_t/86400, tf_sim/86400, current_t/(86400*365.25), alt_now, (next_t - t_chunk(1))/86400);
        
        if crash_event(current_t, current_state) || alt_now <= crash_altitude
            fprintf('\n\n Simulation complete: Satellite re-entered atmosphere at %.2f days (%.3f years).\n\n', ...
                current_t/86400, current_t/(86400*365.25));
            break;
        end
    end
    
    t = t_accum;
    state = state_accum;
    
    if use_checkpoint && isfile(checkpoint_file)
        try
            movefile(checkpoint_file, sprintf('checkpoint_%s_completed.mat', checkpoint_tag));
        catch
        end
    end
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
