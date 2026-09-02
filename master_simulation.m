% =========================================================================
% MASTER SIMULATION SCRIPT (SOLE RKF ENGINE)
% =========================================================================
% Use this script to define all simulation parameters and execute the digital twin.
% This version uses exclusively the high-fidelity RKF45 integrator.

addpath(genpath(pwd)); 
clc;

%% 1. ORBITAL PARAMETERS (r, v)
Re = 6378.1363;
h = 689; % CanX-7 initial deployment altitude in km
% Initial Position (km) - Equator ascending node
r0 = [Re+h; 0; 0];

% Initial Velocity (km/s) - Tilted for 98.2 degree SSO inclination
v_mag = sqrt(398600.4418/(Re+h));
inc = 98.2 * (pi/180);
v0 = [0; v_mag*cos(inc); v_mag*sin(inc)];

%% 2. SIMULATION DURATION
duration_days = inf;

if isinf(duration_days)
    tf = 25 * 365.25 * 86400; % Hard cap at 25 years
else
    tf = duration_days * 86400; % Convert to seconds
end

%% 3. SOLAR CYCLE FORECAST
start_date = juliandate(datetime(2017, 5, 4, 'TimeZone', 'UTC')); % CanX-7 launch date
global SolarForecast;
SolarForecast = 'Low'; 


%% 4. SPACECRAFT CONFIGURATION
sc = CubeSat_6U();
sc.mass = 3.5; % kg
sc.attitude_mode = 'tumbling'; % Options: 'tumbling', 'aerostable'
sc.sail.is_deployed = true;    % true or false
sc.sail.area = 4.0; % Total sail area was 4 square meters
sc.sail.material = Aluminized_Kapton(); % Aluminized Kapton profile


%% 5. PERTURBATIONS
% Choose which physics engines to enable
% Options: 'J2' (EGM96), 'Drag', 'SRP', 'Sun', 'Moon'
effects = {'J2', 'Drag', 'SRP', 'Sun', 'Moon'};

%% 6. DISPLAY & VISUALIZATION SETTINGS
% Note: RKF45 High Fidelity Engine is permanently locked in for this codebase.

% Modes: 
% 'realtime' - Live 3D Earth animation (Requires SpeedMultiplier)
% 'static'   - Generates analytical plots (Altitude, Keplerian elements) at the end
% 'both'     - Realtime animation followed by static plots
% 'none'     - Headless execution (no graphs, fastest)
Display.Mode = 'none';
Display.SpeedMultiplier = 800; % Time acceleration for 'realtime' rendering (e.g. 250x real-time)

%% 7. DATA EXPORT
% Automatically export the trajectory and Classical Orbital Elements (COE) to a CSV file
Display.ExportCSV = true; 

%% 8. EXECUTE MISSION
disp('======================================================');
disp('Starting Digital Twin High-Fidelity Simulation...');
disp(['Start Date: ', datestr(datetime(start_date, 'ConvertFrom', 'juliandate'))]);
disp(['Duration: ', num2str(duration_days), ' days']);
disp(['Display Mode: ', Display.Mode]);
disp('======================================================');

% The run_mission function handles data extraction, propagation, and plotting automatically
run_mission(r0, v0, tf, sc, effects, Display, start_date);
