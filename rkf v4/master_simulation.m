% =========================================================================
% MASTER SIMULATION SCRIPT (RKF45 Engine)
% =========================================================================
% Use this script to define all simulation parameters and execute the digital twin.
% This is your primary interface for running missions.

addpath(genpath(pwd)); 
clc;

%% 1. ORBITAL PARAMETERS (r, v)
Re = 6378.1363;
h = 500; % Altitude in km
% Initial Position (km)
r0 = [Re+h; 0; 0];
% Initial Velocity (km/s) (Circular orbit)
v0 = [0; sqrt(398600.4418/(Re+h)); 0];

%% 2. SIMULATION DURATION
% Define how long the simulation should run in the RKF engine
% Set duration_days to 'inf' to run continuously until the satellite deorbits (hits 100km).
duration_days = inf; 

if isinf(duration_days)
    tf = 25 * 365.25 * 86400; % Hard cap at 25 years, will auto-terminate upon atmospheric reentry
else
    tf = duration_days * 86400; % Convert to seconds
end

%% 3. SOLAR CYCLE START DATE
% Start date affects the atmospheric density via the historical solar cycle database
% Format: datetime(Year, Month, Day, 'TimeZone', 'UTC')
start_date = juliandate(datetime(2001, 1, 1, 'TimeZone', 'UTC')); 

%% 4. SPACECRAFT CONFIGURATION
sc = CubeSat_6U();
sc.mass = 12.0; % kg
sc.attitude_mode = 'tumbling'; % Options: 'tumbling', 'aerostable'
sc.sail.is_deployed = true;    % true or false

%% 5. PERTURBATIONS
% Choose which physics engines to enable
% Available: 'J2', 'Drag', 'SRP', 'Sun', 'Moon'
effects = {'J2', 'Drag', 'SRP' , 'Sun' , 'Moon'};

%% 6. DISPLAY & VISUALIZATION SETTINGS
% Modes: 
% 'realtime' - Live 3D Earth animation (Requires SpeedMultiplier)
% 'static'   - Generates analytical plots (Altitude, Keplerian elements) at the end
% 'both'     - Realtime animation followed by static plots
% 'none'     - Headless execution (no graphs, fastest)
Display.Mode = 'both';
Display.SpeedMultiplier = 250; % Time acceleration for 'realtime' rendering (e.g. 250x real-time)

%% 7. DATA EXPORT
% Automatically export the trajectory and Classical Orbital Elements (COE) to a CSV file
Display.ExportCSV = true; 

%% 8. EXECUTE MISSION
disp('======================================================');
disp('Starting Digital Twin RKF45 Simulation...');
disp(['Start Date: ', datestr(datetime(start_date, 'ConvertFrom', 'juliandate'))]);
disp(['Duration: ', num2str(duration_days), ' days']);
disp(['Display Mode: ', Display.Mode]);
disp('======================================================');

% The run_mission function handles data extraction, propagation, and plotting automatically
run_mission(r0, v0, tf, sc, effects, Display, start_date);
