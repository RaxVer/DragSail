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
    Numerically propagates an orbit including user-selected perturbations
    using the untouched RKF45 integrator with 50-day power-safe
    checkpointing, configuration signature verification, and memory-safe
    telemetry accumulation.

    Inputs
    ------
    r0             Initial position vector (km)
    v0             Initial velocity vector (km/s)
    tspan          Time interval [t0 tf] (s)
    sc             Spacecraft properties structure
    effects        Cell array of enabled perturbations
                   Example: {'J2','Drag','SRP','Sun','Moon'}
    tolerance      (Optional) RKF45 integration tolerance (default: 1e-6)
    jd0            (Optional) Initial Julian Date
    checkpoint_tag (Optional) Tag for power-safe checkpoint file

    Outputs
    -------
    t              Time vector (s)
    state          State history (Nx13 or Nx14)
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
mu = 398600.4418;          % km^3/s^2
Re = 6378.1363;            % km

%% Initial Julian Date & Checkpoint Tag
if nargin < 7 || isempty(jd0)
    jd0 = juliandate(datetime('now','TimeZone','UTC'));
end

if nargin < 8 || isempty(checkpoint_tag)
    checkpoint_tag = 'CanX7';
end

%% Parse Enabled Perturbations & Attitude Mode
useJ2   = any(strcmpi(effects,'J2'));
useDrag = any(strcmpi(effects,'Drag'));
useSRP  = any(strcmpi(effects,'SRP'));
useSun  = any(strcmpi(effects,'Sun'));
useMoon = any(strcmpi(effects,'Moon'));

is_aerostable_mode = isfield(sc, 'attitude_mode') && strcmpi(sc.attitude_mode, 'aerostable');
gravity_order = 10;
if isfield(sc, 'gravity_order') && ~isempty(sc.gravity_order)
    gravity_order = sc.gravity_order;
end

%% Pre-extract ATOX Material Constants for Fast Derivative Evaluation
has_sail_atox = isfield(sc, 'sail') && sc.sail.is_deployed && isfield(sc.sail, 'material');
atox_rate_coeff = 0.0;
if has_sail_atox
    if isfield(sc.sail.material, 'atox_yield')
        yield_val = sc.sail.material.atox_yield;
    else
        yield_val = 3e-24;
    end
    % Precompute constant factor: -sc.sail.area * (1e-6 * yield_cm3 / thickness_m)
    atox_rate_coeff = -sc.sail.area * (1e-6 * yield_val / sc.sail.material.thickness);
end

%% Initial State Vector
q0 = [1; 0; 0; 0];
if is_aerostable_mode
    w0 = [0.0; 0.0; 0.0];    % Passively aerostabilized in VVLH frame
else
    w0 = [0.01; 0.01; 0.01]; % Slight initial tumble (rad/s)
end

if isfield(sc, 'sail') && sc.sail.is_deployed
    A0 = sc.sail.area;
    state0 = [r0(:); v0(:); q0(:); w0(:); A0];
else
    state0 = [r0(:); v0(:); q0(:); w0(:)];
end

%% Build Configuration Signature for Stale-Checkpoint Protection
mat_name_sig = 'none';
if has_sail_atox && isfield(sc.sail.material, 'name')
    mat_name_sig = sc.sail.material.name;
end
sail_area_sig = 0;
if isfield(sc, 'sail') && isfield(sc.sail, 'area')
    sail_area_sig = sc.sail.area;
end
warp_sig = 1.0;
if isfield(sc, 'warp_multiplier')
    warp_sig = sc.warp_multiplier;
end
weather_sig = 1.0;
if isfield(sc, 'weather_multiplier')
    weather_sig = sc.weather_multiplier;
end

att_mode_sig = 'tumbling';
if isfield(sc, 'attitude_mode') && ~isempty(sc.attitude_mode)
    att_mode_sig = sc.attitude_mode;
end

sim_signature = struct( ...
    'r0', r0(:), ...
    'v0', v0(:), ...
    'jd0', jd0, ...
    'mass', sc.mass, ...
    'sail_area', sail_area_sig, ...
    'material', mat_name_sig, ...
    'attitude_mode', att_mode_sig, ...
    'gravity_order', gravity_order, ...
    'warp_multiplier', warp_sig, ...
    'weather_multiplier', weather_sig, ...
    'tolerance', tolerance);

%% Crash Detection Event
% Stop simulation if the altitude drops below 100 km
crash_altitude = 100; % km
crash_radius_sq = (Re + crash_altitude)^2;
crash_event = @(~, st) (st(1)^2 + st(2)^2 + st(3)^2) < crash_radius_sq;

%% Chunked Integration with Safe Checkpointing (50-Day Intervals)
chunk_dt = 50 * 86400; % 50 simulated days
t0_sim = tspan(1);
tf_sim = tspan(2);

% Maximum logged rows per 50-day chunk to prevent RAM overflow on 20-core runs
% while keeping full micro-step precision for RKF45 state propagation
max_chunk_pts = 5000;
if isfield(sc, 'max_chunk_pts') && ~isempty(sc.max_chunk_pts)
    max_chunk_pts = sc.max_chunk_pts;
end

use_checkpoint = ~strcmpi(checkpoint_tag, 'none');
checkpoint_file = sprintf('checkpoint_%s.mat', checkpoint_tag);

t_chunks_cell = {};
state_chunks_cell = {};
current_state = state0;
current_t = t0_sim;

if use_checkpoint && isfile(checkpoint_file)
    try
        cp = load(checkpoint_file);
        sig_valid = true;
        if isfield(cp, 'sim_signature')
            s_old = cp.sim_signature;
            if norm(s_old.r0 - sim_signature.r0) > 1e-3 || ...
               abs(s_old.jd0 - sim_signature.jd0) > 1e-4 || ...
               abs(s_old.mass - sim_signature.mass) > 1e-4 || ...
               abs(s_old.sail_area - sim_signature.sail_area) > 1e-4 || ...
               ~strcmpi(s_old.material, sim_signature.material) || ...
               ~isfield(s_old, 'attitude_mode') || ...
               ~strcmpi(s_old.attitude_mode, sim_signature.attitude_mode)
                sig_valid = false;
            end
        end

        if sig_valid && isfield(cp, 't_accum') && isfield(cp, 'state_accum') && ~isempty(cp.t_accum)
            t_chunks_cell = {cp.t_accum};
            state_chunks_cell = {cp.state_accum};
            if isfield(cp, 'current_t') && isfield(cp, 'current_state')
                current_t = cp.current_t;
                current_state = cp.current_state(:);
            else
                current_t = cp.t_accum(end);
                current_state = cp.state_accum(end, :)';
            end
            % Restore exact spacecraft struct (preserves Monte Carlo multipliers across power cuts)
            if isfield(cp, 'sc')
                sc = cp.sc;
            end
            r_now = norm(current_state(1:3));
            fprintf('\n==========================================================\n');
            fprintf(' [RESUME ENGINE] Valid checkpoint detected (%s)!\n', checkpoint_file);
            fprintf('   Elapsed Time : %.2f days (%.3f years)\n', current_t/86400, current_t/(86400*365.25));
            fprintf('   Altitude     : %.2f km\n', r_now - Re);
            fprintf('==========================================================\n\n');
        elseif ~sig_valid
            fprintf(' [CHECKPOINT NOTICE] Configuration changed since %s was saved. Starting fresh.\n', checkpoint_file);
        end
    catch ME
        fprintf(' [CHECKPOINT WARNING] Error loading checkpoint: %s. Starting fresh.\n', ME.message);
        t_chunks_cell = {};
        state_chunks_cell = {};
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
    
    % Clamp sail area >= 0 in logged chunk
    if size(state_chunk, 2) >= 14
        state_chunk(:, 14) = max(0.0, state_chunk(:, 14));
    end

    % Check if chunk terminated early due to 100 km reentry crash_event
    last_state_check = state_chunk(end, :)';
    crashed_in_chunk = crash_event(t_chunk(end), last_state_check) || (norm(last_state_check(1:3)) - Re <= crash_altitude);
    reached_tf_sim   = (next_t >= tf_sim) && (abs(t_chunk(end) - tf_sim) < 1.0);

    % In untouched rkf45.m, the final step to next_t clips h = min(h, tf-t) AFTER
    % evaluating the 6 RK stages at the unclipped h. Dropping that single
    % clipped boundary step on intermediate chunks preserves 100% pure 5th-order
    % energy conservation across all 50-day chunk boundaries.
    if ~crashed_in_chunk && length(t_chunk) > 2
        t_chunk = t_chunk(1:end-1);
        state_chunk = state_chunk(1:end-1, :);
    end

    % Exact full-precision state vector advances the next chunk
    current_t = t_chunk(end);
    current_state = state_chunk(end, :)';
    current_state(7:10) = current_state(7:10) / norm(current_state(7:10));
    if length(current_state) >= 14
        current_state(14) = max(0.0, current_state(14));
    end

    % Memory-safe decimation of chunk history for logging/plotting
    n_pts = length(t_chunk);
    if n_pts > max_chunk_pts
        idx_keep = unique([1, round(linspace(2, n_pts-1, max_chunk_pts-2)), n_pts]);
        t_chunk_log = t_chunk(idx_keep);
        state_chunk_log = state_chunk(idx_keep, :);
    else
        t_chunk_log = t_chunk;
        state_chunk_log = state_chunk;
    end

    if isempty(t_chunks_cell)
        t_chunks_cell{1} = t_chunk_log;
        state_chunks_cell{1} = state_chunk_log;
    else
        t_chunks_cell{end+1, 1} = t_chunk_log(2:end); %#ok<AGROW>
        state_chunks_cell{end+1, 1} = state_chunk_log(2:end, :); %#ok<AGROW>
    end
    
    r_now = norm(current_state(1:3));
    alt_now = r_now - Re;
    
    if use_checkpoint
        try
            t_accum = vertcat(t_chunks_cell{:});
            state_accum = vertcat(state_chunks_cell{:});
            temp_file = sprintf('checkpoint_temp_%s.mat', checkpoint_tag);
            save(temp_file, 't_accum', 'state_accum', 'current_t', 'current_state', 'sim_signature', 'sc', '-v7');
            movefile(temp_file, checkpoint_file, 'f');
        catch
        end
    end
    
    fprintf('[CHECKPOINT] Day %.1f / %.1f (%.2f yrs) | Alt: %.2f km | dt_chunk: %.1f days\n', ...
        current_t/86400, tf_sim/86400, current_t/(86400*365.25), alt_now, (current_t - t_chunk(1))/86400);
    
    if crash_event(current_t, current_state) || alt_now <= crash_altitude
        fprintf('\n\n Simulation complete: Satellite re-entered atmosphere at %.2f days (%.3f years).\n\n', ...
            current_t/86400, current_t/(86400*365.25));
        break;
    end
    if reached_tf_sim
        break;
    end
end

t = vertcat(t_chunks_cell{:});
state = vertcat(state_chunks_cell{:});

%% =======================================================================
%% Local Dynamics Function
%% =======================================================================

    function dydt = orbital_dynamics(t, state)

        %% Current Julian Date
        jd = jd0 + t / 86400.0;

        %% Extract State Vectors
        r = state(1:3);
        v = state(4:6);
        q = state(7:10);
        w = state(11:13);

        %% Precompute Shared Ephemeris, Atmosphere & Frame Transformations Once Per Step
        % 1. GMST (shared by EGM96 Spherical Harmonics & NRLMSISE-00 Atmosphere)
        if useJ2 || useDrag
            T_cent = (jd - 2451545.0) / 36525.0;
            GMST = mod(280.46061837 + 360.98564736629 * (jd - 2451545.0) + ...
                       0.000387933 * T_cent^2 - T_cent^3 / 38710000, 360) * (pi / 180);
        else
            GMST = [];
        end

        % 2. Sun Ephemeris (shared by Attitude Torque Balance, SRP, Eclipse, and Third-Body Sun)
        if useSRP || useSun || is_aerostable_mode
            [~, ~, r_S] = solar_position(jd);
            r_S = r_S(:);
        else
            r_S = [];
        end

        % 3. NRLMSISE-00 Atmospheric Density, Temperature & Atomic Oxygen
        if useDrag || has_sail_atox
            [rho, T_atm, n_O] = atmosphere(r, jd, GMST);
        else
            rho = [];
            T_atm = [];
            n_O = 0.0;
        end

        % 4. Body-to-ECI DCM (First-Principles Torque Balance using live rho, r_S, jd)
        R_body2eci = get_attitude(state, sc, rho, r_S, jd);

        %% High-Order Gravity (EGM96)
        if useJ2
            a_total = rates_gravity_spherical(state, jd, GMST, gravity_order);
        else
            a_total = rates_twobody(state, mu);
        end

        %% Torques Initialization
        T_total = [0; 0; 0];

        %% Atmospheric Drag
        if useDrag
            [a_drag, T_drag] = rates_drag(state, jd, sc, R_body2eci, GMST, rho, T_atm);
            a_total = a_total + a_drag;
            T_total = T_total + T_drag;
        end

        %% Solar Radiation Pressure
        if useSRP
            [a_SRP, T_SRP] = rates_SRP(state, jd, sc, R_body2eci, r_S);
            a_total = a_total + a_SRP;
            T_total = T_total + T_SRP;
        end

        %% Third-Body Gravity
        if useSun
            a_total = a_total + rates_sun(state, jd, r_S);
        end
        if useMoon
            a_total = a_total + rates_moon(state, jd);
        end
        
        %% Gravity Gradient Torque & Attitude Dynamics (Quaternions & Omega)
        if is_aerostable_mode
            % Passively aerostabilized along VVLH velocity triad: no unconstrained spin-up
            dq = [0.0; 0.0; 0.0; 0.0];
            dw = [0.0; 0.0; 0.0];
        else
            T_total = T_total + rates_gravity_gradient(state, sc, R_body2eci);
            [dq, dw] = attitude_dynamics(q, w, T_total, sc.inertia);
        end
        
        %% ATOX Degradation (14th State: NRLMSISE-00 Native Atomic Oxygen)
        dA_dt = 0.0;
        if length(state) >= 14 && has_sail_atox && state(14) > 0.0
            v_mag_m = norm(v) * 1000.0; % m/s
            % Flux = n_O * v_mag_m (atoms / (m^2 * s))
            % dA/dt = -sc.sail.area * (Flux * (yield_cm3 * 1e-6) / thickness_m)
            dA_dt = atox_rate_coeff * n_O * v_mag_m;
        end

        %% State Derivative
        if length(state) >= 14
            dydt = [v; a_total; dq; dw; dA_dt];
        else
            dydt = [v; a_total; dq; dw];
        end

    end

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
