function deorbit_time_years = run_mission_parallel(alt_variation, warp_multiplier, weather_multiplier)
% =========================================================================
% PARALLEL MISSION RUNNER FOR MONTE CARLO
% =========================================================================
% This function is called by the parfor loop in monte_carlo_master.m.
% It injects statistical noise into the starting parameters and returns
% the final deorbit time without generating plots or CSVs.

%% 1. ORBITAL PARAMETERS (r, v)
Re = 6378.1363;
h = 689 + alt_variation; % Inject altitude uncertainty (+/- 5 km)
r0 = [Re+h; 0; 0];

v_mag = sqrt(398600.4418/(Re+h));
inc = 98.2 * (pi/180);
v0 = [0; v_mag*cos(inc); v_mag*sin(inc)];

%% 2. SIMULATION DURATION
tf = 25 * 365.25 * 86400; % Hard cap at 25 years (seconds)

%% 3. SOLAR CYCLE FORECAST
start_date = juliandate(datetime(2017, 5, 4, 'TimeZone', 'UTC')); % CanX-7 launch
global SolarForecast;
SolarForecast = 'Low'; % We will modulate this indirectly via weather_multiplier

%% 4. SPACECRAFT CONFIGURATION
sc = CubeSat_6U();
sc.mass = 3.5; 
sc.attitude_mode = 'tumbling'; 
sc.sail.is_deployed = true;    
sc.sail.area = 4.0; 
sc.sail.material = Aluminized_Kapton(); 

% Inject warp uncertainty into the material stiffness (E) conceptually
% Since E is hardcoded in rates_drag, we will pass a global or struct variable if needed.
% For simplicity in V7, we pass the multiplier into the sc struct
sc.warp_multiplier = warp_multiplier;
sc.weather_multiplier = weather_multiplier;

%% 5. PERTURBATIONS
effects = {'J2', 'Drag', 'SRP', 'Sun', 'Moon'};

%% 6. DISPLAY & VISUALIZATION SETTINGS (HEADLESS FOR PARALLEL)
Display.Mode = 'none';
Display.ExportCSV = false; % Do not write CSVs during 40-core parallel execution to avoid file locks

%% 7. EXECUTE MISSION (Silent)
[t, state] = propagate_orbit( ...
    r0,...
    v0,...
    [0 tf],...
    sc,...
    effects, ...
    1e-8, ...
    start_date);

% Calculate final deorbit time in years
deorbit_time_years = t(end) / (365.25 * 86400);

end
