% =========================================================================
% MASTER SIMULATION SCRIPT (Secular / Fast-Forward Engine)
% =========================================================================
% Use this script to run long-term (multi-year) orbital decay simulations.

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
% Define how long the simulation should run.
% Set duration_years to 'inf' to run continuously until the satellite deorbits (hits 100km).
duration_years = inf; 

if isinf(duration_years)
    tf = 25 * 365.25 * 86400; % Hard cap at 25 years, will auto-terminate upon atmospheric reentry
else
    tf = duration_years * 365.25 * 86400; % Convert to seconds
end

%% 3. SOLAR CYCLE START DATE
% Start date affects the atmospheric density via the historical solar cycle database
start_date = juliandate(datetime(2001, 1, 1, 'TimeZone', 'UTC')); 

%% 4. SPACECRAFT CONFIGURATION
sc = CubeSat_6U();
sc.mass = 8.0; % kg
sc.attitude_mode = 'tumbling'; % Options: 'tumbling', 'aerostable'
sc.sail.is_deployed = true;    % true or false

%% 5. PERTURBATIONS
% Available: 'J2', 'Drag', 'SRP'
effects = {'J2', 'Drag', 'SRP'};

%% 6. DISPLAY SETTINGS
% Mode MUST be 'fast-forward' for the secular engine. It automatically plots altitude decay.
Display.Mode = 'fast-forward';

%% 7. DATA EXPORT
% Automatically export the trajectory and Classical Orbital Elements (COE) to a CSV file
Display.ExportCSV = true; 

%% 8. EXECUTE MISSION
disp('======================================================');
disp('Starting Long-Term Secular Decay Simulation...');
disp(['Start Date: ', datestr(datetime(start_date, 'ConvertFrom', 'juliandate'))]);
disp(['Duration: ', num2str(duration_years), ' years']);
disp('======================================================');

run_mission(r0, v0, tf, sc, effects, Display, start_date);
