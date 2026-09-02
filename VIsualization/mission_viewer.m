% ========================================================================
% mission_viewer.m
% ========================================================================

function mission_viewer(state,t,coe,Re,sc,jd0,Display,effects)

%% Initialize Viewer

Viewer = struct();

%% Scene

Viewer.Scene = init_scene();

%% Earth

Viewer.Earth = create_earth( ...
    Viewer.Scene,...
    Re);

%% Atmosphere

Viewer.Atmosphere = create_atmosphere( ...
    Viewer.Scene,...
    Re);

%% Satellite

Viewer.Satellite = create_satellite( ...
    Viewer.Scene);

%% Orbit

Viewer.Orbit = create_orbit( ...
    Viewer.Scene);

%% Dashboard

Viewer.Graphs = create_graphs();

%% Lighting & Telemetry

Viewer.Lighting = init_lighting( ...
    Viewer.Scene);

Viewer.Telemetry = init_telemetry( ...
    Viewer.Scene);


%% Camera Live Control Logic
current_camera_mode = 'Free';
    function camera_mode_callback(mode)
        current_camera_mode = mode;
        if strcmp(mode, 'Top')
            % Set view overhead immediately
            view(Viewer.Scene.Axes, 0, 90);
        elseif strcmp(mode, 'Free')
            % Reset camera modes to auto so MATLAB's built-in 3D rotation unlocks
            set(Viewer.Scene.Axes, 'CameraPositionMode', 'auto', ...
                'CameraTargetMode', 'auto', ...
                'CameraViewAngleMode', 'auto');
        end
    end
Viewer.CameraUI = ui_camera_control(Viewer.Scene, @camera_mode_callback);

%% Convert Entire Orbit to ECEF

stateECEF = eci_to_ecef( ...
    t,...
    state,...
    jd0);

%% Dense Resampling for Smooth Playback (The Orbitron Trick)
% This avoids taxing the physics solver, while giving us high-res visuals.
% Cap maximum frames to prevent RAM crashes on multi-year simulations
total_duration = t(end) - t(1);
dense_step = max(10, total_duration / 100000); 

t_dense = (t(1):dense_step:t(end))';
if t_dense(end) ~= t(end), t_dense = [t_dense; t(end)]; end

stateECEF = interp1(t, stateECEF, t_dense, 'spline');
state = interp1(t, state, t_dense, 'spline');
t = t_dense;

mu = 398600.4415;
coe = orbital_elements_history(state, mu);


%% Playback Settings
speed_factor = 500; % Default playback speed factor
if isfield(Display, 'PlaybackSpeed')
    speed_factor = Display.PlaybackSpeed;
    if isstring(speed_factor) || ischar(speed_factor)
        speed_factor = str2double(speed_factor);
    end
end

is_playing = false;

Viewer.PlayButton = uicontrol('Parent', Viewer.Scene.Figure, ...
    'Style', 'pushbutton', ...
    'String', 'START SIMULATION', ...
    'Units', 'normalized', ...
    'Position', [0.4 0.02 0.2 0.05], ...
    'FontSize', 12, ...
    'FontWeight', 'bold', ...
    'BackgroundColor', [0.2 0.8 0.2], ...
    'ForegroundColor', 'w', ...
    'Callback', @(~,~) start_playback());

Viewer.DeployButton = uicontrol('Parent', Viewer.Scene.Figure, ...
    'Style', 'pushbutton', ...
    'String', 'DEPLOY SAILS', ...
    'Units', 'normalized', ...
    'Position', [0.4 0.08 0.2 0.05], ...
    'FontSize', 12, ...
    'FontWeight', 'bold', ...
    'BackgroundColor', [0.8 0.2 0.2], ...
    'ForegroundColor', 'w', ...
    'Callback', @(~,~) deploy_sails());

    function start_playback()
        is_playing = true;
        set(Viewer.PlayButton, 'Visible', 'off');
    end

    function deploy_sails()
        if ~isfield(sc, 'sail') || sc.sail.is_deployed
            return;
        end
        
        % We need to re-integrate from t_sim to t_end
        idx_current = find(t <= t_sim, 1, 'last');
        if isempty(idx_current), idx_current = 1; end
        state_current = state(idx_current, :);
        
        % Save old nominal trajectory for ghost graphs
        t_nom = t;
        state_nom = state;
        coe_nom = coe;
        
        % Calculate drag force BEFORE deployment
        state_current_col = state_current';
        a_drag_before = rates_drag(state_current_col, sc);
        force_before = sc.mass * norm(a_drag_before) * 1000; % Newtons
        
        sc.sail.is_deployed = true;
        set(Viewer.DeployButton, 'String', 'SAILS DEPLOYED', 'BackgroundColor', [0.5 0.5 0.5], 'Enable', 'off');
        
        % Calculate drag force AFTER deployment
        a_drag_after = rates_drag(state_current_col, sc);
        force_after = sc.mass * norm(a_drag_after) * 1000; % Newtons
        
        disp('======================================================');
        disp('             DRAG SAIL DEPLOYMENT REPORT              ');
        disp('======================================================');
        fprintf('Atmospheric Drag Force (Stowed)   : %.6f N\n', force_before);
        fprintf('Atmospheric Drag Force (Deployed) : %.6f N\n', force_after);
        fprintf('Force Multiplier                  : %.1fx\n', force_after / max(force_before, 1e-12));
        disp('------------------------------------------------------');
        disp('Re-integrating orbital dynamics (High Drag Mode)...');
        
        % Save old end-of-mission semi-major axis for comparison
        a_end_old = coe(end, 1);
        a_current = coe(idx_current, 1);
        
        % Re-run propagate_orbit from this exact moment
        [new_t, new_state] = propagate_orbit( ...
            state_current(1:3), state_current(4:6), [t(idx_current) t_end], sc, effects);
            
        % Spline the new trajectory to match the playback dense steps
        new_t_dense = (new_t(1):10:new_t(end))';
        if new_t_dense(end) ~= new_t(end), new_t_dense = [new_t_dense; new_t(end)]; end
        
        new_state_dense = interp1(new_t, new_state, new_t_dense, 'spline');
        new_stateECEF = eci_to_ecef(new_t_dense, new_state_dense, jd0);
        
        % Stitch arrays
        t = [t(1:idx_current-1); new_t_dense];
        state = [state(1:idx_current-1, :); new_state_dense];
        stateECEF = [stateECEF(1:idx_current-1, :); new_stateECEF];
        
        mu_earth = 398600.4418;
        coe = orbital_elements_history(state, mu_earth);
        
        a_end_new = coe(end, 1);
        drop_old = a_current - a_end_old;
        drop_new = a_current - a_end_new;
        
        fprintf('Altitude Loss without sails : %.3f km\n', drop_old);
        fprintf('Altitude Loss WITH sails    : %.3f km\n', drop_new);
        if drop_old > 0
            fprintf('Decay Rate Increase         : %.1fx\n', drop_new / drop_old);
        end
        disp('======================================================');
        disp('Integration complete. Resuming playback.');
    end

t_start = t(1);
t_end = t(end);
t_sim = t_start;

t_nom = [];
state_nom = [];
coe_nom = [];

tic;
while t_sim <= t_end

    % Exit if user closed either figure
    if ~isvalid(Viewer.Scene.Figure) || ~isvalid(Viewer.Graphs.Figure)
        break;
    end
    

    % Current simulated time
    if is_playing
        t_sim = t_start + toc * speed_factor;
    else
        tic; % keep resetting tic so toc is ~0 when it starts playing
    end
    
    if t_sim > t_end
        t_sim = t_end;
    end

    % Interpolate current state and ECEF state using spline for better physical accuracy across large ODE gaps
    current_state = interp1(t, state, t_sim, 'spline');
    current_stateECEF = interp1(t, stateECEF, t_sim, 'spline');
    
    % Compute orbital elements directly from the interpolated Cartesian ECI state
    % This prevents massive artifact spikes when angular quantities (RAAN, TA) wrap from 359 to 0 degrees.
    mu = 398600.4415;
    current_coe = orbital_elements_history(current_state, mu);
    
    % Calculate UTC Time
    jd = jd0 + t_sim / 86400;
    utc_datetime = datetime(jd, 'ConvertFrom', 'juliandate');
    utc_str = ['UTC: ', datestr(utc_datetime, 'yyyy-mm-dd HH:MM:SS')];
    
    % Calculate Orbits Completed (from initial period)
    a0 = coe(1,1);
    T0 = 2 * pi * sqrt(a0^3 / mu);
    orbits = (t_sim - t(1)) / T0;
    orbit_str = sprintf('Orbits: %.2f', orbits);
    
    % Calculate Sun Position in ECEF for Dynamic Lighting
    [~, ~, r_S_eci] = solar_position(jd);
    sun_state_eci = [r_S_eci' 0 0 0];
    sun_state_ecef = eci_to_ecef(t_sim, sun_state_eci, jd0);
    r_Sun_ecef = sun_state_ecef(1, 1:3);
    
    % Find logical index for history trail plotting up to t_sim
    idx = find(t <= t_sim, 1, 'last');
    if isempty(idx), idx = 1; end


    Viewer = update_scene( ...
        Viewer,...
        current_stateECEF,... % Pass interpolated 1x6 vector
        t,...                 % Pass full time history
        current_coe,...       % Pass interpolated 1x6 vector
        idx,...               % Pass current index for trail history
        Re,...
        sc,...
        stateECEF,...         % Pass full state history for trails
        coe,...               % Pass full coe history for graphs
        utc_str,...
        orbit_str,...
        r_Sun_ecef,...
        t_nom,...
        state_nom,...
        coe_nom);

    %% Handle Camera Modes
    if strcmp(current_camera_mode, 'Follow')
        % Camera chases satellite
        sat_pos = current_stateECEF(1:3);
        
        % Use ECI velocity for rough camera direction
        sat_vel = current_state(4:6); 
        v_hat = sat_vel / norm(sat_vel);
        
        % Place camera slightly behind and above satellite
        offset_dist = 8000; % km behind
        height_offset = 3000; % km above
        r_hat = sat_pos / norm(sat_pos); % Radial vector for "above"
        
        cam_pos = sat_pos - v_hat * offset_dist + r_hat * height_offset;
        
        set(Viewer.Scene.Axes, 'CameraPosition', cam_pos, 'CameraTarget', sat_pos, 'CameraViewAngle', 30);
    elseif strcmp(current_camera_mode, 'Top')
        % Lock target to earth center
        set(Viewer.Scene.Axes, 'CameraTarget', [0 0 0]);
        % Force overhead view
        view(Viewer.Scene.Axes, 0, 90);
    end

    drawnow limitrate;

end

end
