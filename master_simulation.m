% =========================================================================
% MASTER SIMULATION SCRIPT (SOLE RKF ENGINE)
% =========================================================================
% Use this script to define all simulation parameters and execute the digital twin.
% This version uses exclusively the high-fidelity RKF45 integrator.

addpath(genpath(pwd)); 
clc;

%% 1. BASELINE CONFIGURATION (CanX-7 Default)
% Change these parameters to test different satellites or orbits
base_altitude = 689; % Initial deployment altitude (km)
base_satellite = '3U'; % Options: '1U', '3U', '6U', '12U'
base_mass = 3.5; % Satellite mass (kg)
base_area = 4.0; % Drag sail area (m^2)
base_material = 'Kapton'; % Options: 'Kapton', 'Mylar', 'CP1', 'Teflon'
base_launch_date = [2017, 5, 4]; % [Year, Month, Day]

%% 2. ORBITAL PARAMETERS (r, v)
Re = 6378.1363;
h = base_altitude; 
r0 = [Re+h; 0; 0];

v_mag = sqrt(398600.4418/(Re+h));
inc = 98.2 * (pi/180);
v0 = [0; v_mag*cos(inc); v_mag*sin(inc)];

%% 3. SIMULATION DURATION
duration_days = inf; % Run until it hits 100km

if isinf(duration_days)
    tf = 25 * 365.25 * 86400; % Hard cap at 25 years
else
    tf = duration_days * 86400; % Convert to seconds
end

%% 4. SOLAR CYCLE FORECAST
start_date = juliandate(datetime(base_launch_date(1), base_launch_date(2), base_launch_date(3), 'TimeZone', 'UTC')); 
global SolarForecast;
SolarForecast = 'Low'; 

%% 5. SPACECRAFT CONFIGURATION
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
        sc = CubeSat_3U(); 
end
sc.mass = base_mass; 
sc.attitude_mode = 'tumbling'; % Options: 'tumbling', 'aerostable'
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
        sc.sail.material = Aluminized_Kapton();
end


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
