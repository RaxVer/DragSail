function [deorbit_time_years, t_down, alt_down, area_down] = run_mission_parallel(base_alt, base_satellite, base_mass, base_area, base_material, base_launch_date, alt_variation, warp_multiplier, weather_multiplier, run_id)
% =========================================================================
% PARALLEL MISSION RUNNER FOR MONTE CARLO
% =========================================================================
% This function is called by the parfor loop in monte_carlo_master.m.
% It injects statistical noise into the starting parameters and returns
% the final deorbit time as well as downsampled histories for spaghetti plots.

%% 1. ORBITAL PARAMETERS (r, v)
% Force background workers to resolve ALL paths independently
root_dir = fileparts(mfilename('fullpath'));
addpath(genpath(root_dir));

Re = 6378.1363;
h = base_alt + alt_variation; % Inject altitude uncertainty (+/- 5 km)
r0 = [Re+h; 0; 0];

v_mag = sqrt(398600.4418/(Re+h));
inc = 98.2 * (pi/180);
v0 = [0; v_mag*cos(inc); v_mag*sin(inc)];

%% 2. SIMULATION DURATION
tf = 25 * 365.25 * 86400; % Hard cap at 25 years (seconds)

%% 3. SOLAR CYCLE FORECAST
start_date = juliandate(datetime(base_launch_date(1), base_launch_date(2), base_launch_date(3), 'TimeZone', 'UTC')); 
global SolarForecast;
SolarForecast = 'Low'; % We will modulate this indirectly via weather_multiplier

%% 4. SPACECRAFT CONFIGURATION
switch lower(base_satellite)
    case '1u'
        sc = CubeSat_1U();
    case '3u'
        sc = CubeSat_3U();
    case '6u'
        sc = CubeSat_6U();
    case '12u'
        sc = CubeSat_12U();
    otherwise
        sc = CubeSat_3U(); % Default to CanX-7 baseline
end
sc.mass = base_mass; 
sc.attitude_mode = 'tumbling'; 
sc.sail.is_deployed = true;    
sc.sail.area = base_area; 

switch lower(base_material)
    case 'kapton'
        sc.sail.material = Aluminized_Kapton();
    case 'mylar'
        sc.sail.material = Aluminized_Mylar();
    case 'cp1'
        sc.sail.material = CP1_Polyimide();
    case 'teflon'
        sc.sail.material = Teflon_FEP();
    otherwise
        sc.sail.material = Aluminized_Kapton(); % Default fallback
end 

% Inject warp uncertainty into the material stiffness (E) conceptually
sc.warp_multiplier = warp_multiplier;
sc.weather_multiplier = weather_multiplier;

%% 5. PERTURBATIONS
effects = {'J2', 'Drag', 'SRP', 'Sun', 'Moon'};

%% 6. DISPLAY & VISUALIZATION SETTINGS (HEADLESS FOR PARALLEL)
Display.Mode = 'none';
Display.ExportCSV = false; % Do not write CSVs during parallel execution to avoid file locks

%% 7. EXECUTE MISSION (Pragmatic 1e-6 Tolerance)
if nargin < 10 || isempty(run_id)
    ck_tag = 'none';
else
    ck_tag = sprintf('MC_%d', run_id);
end

[t, state] = propagate_orbit( ...
    r0,...
    v0,...
    [0 tf],...
    sc,...
    effects, ...
    1e-6, ...
    start_date, ...
    ck_tag);

% Calculate final deorbit time in years
deorbit_time_years = t(end) / (365.25 * 86400);

%% 8. DATA DOWNSAMPLING FOR PLOTTING
% Interpolate to exactly 1000 points per simulation
num_pts = 1000;
t_down = linspace(t(1), t(end), num_pts)';
alt_full = zeros(length(t), 1);
for k = 1:length(t)
    alt_full(k) = norm(state(k, 1:3)) - Re;
end

% Check if area is in state(14)
if size(state, 2) >= 14
    area_full = state(:, 14);
else
    area_full = sc.sail.area * ones(length(t), 1);
end

% Interpolate
alt_down = interp1(t, alt_full, t_down);
area_down = interp1(t, area_full, t_down);

% Convert time to years for easier plotting
t_down = t_down / (365.25 * 86400);

% Immediately save this completed run to disk so power cuts cannot wipe it
if nargin >= 10 && ~isempty(run_id)
    try
        save(sprintf('MC_Run_%d_done.mat', run_id), 'deorbit_time_years', 't_down', 'alt_down', 'area_down', '-v7');
    catch
    end
end

end
