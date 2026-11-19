% =========================================================================
% MASTER SIMULATION SCRIPT (OPTIMIZED RKF45 RESEARCH ENGINE)
% =========================================================================
% Use this script to define all simulation parameters and execute the
% high-fidelity 14-DOF RKF45 orbital decay digital twin for research data
% generation, CSV telemetry logging, and 300-DPI publication plots.

addpath(genpath(pwd)); 
clc;

%% 1. BASELINE CONFIGURATION (UTIAS CanX-7 Flight Benchmark Boilerplate)
% Every parameter below is directly wired into the physics engine and overrides defaults
base_altitude       = 689;             % Initial deployment altitude (km)
base_inclination    = 98.2;            % Orbital inclination (deg) [CanX-7 SSO: 98.2]
base_satellite      = '3U';            % Form factor: '1U', '3U', '6U', '12U'
base_mass           = 3.75;            % Total satellite mass (kg) [CanX-7: 3.75]
base_area           = 4.0;             % Deployed drag sail area (m^2) [CanX-7: 4.0]
base_material       = 'Kapton';        % Sail material: 'Kapton', 'Mylar', 'CP1', 'Teflon'
base_attitude_mode  = 'aerostable';    % Attitude regime: 'aerostable' (First-Principles Torque Balance) or 'tumbling'
base_launch_date    = [2017, 5, 4];    % Sail deployment epoch [Year, Month, Day] [CanX-7: May 4, 2017]
max_duration_years  = 25.0;            % Maximum simulation duration window (years) before cutoff
base_solar_forecast = 'Nominal';       % Solar database profile for selected epoch: 'Low', 'Nominal', 'High'
base_gravity_order  = 10;              % EGM96 Spherical Harmonics degree & order: 2 (J2 only, fast), 4, or 10 (full 10x10)
rkf_tolerance       = 1e-9;            % RKF45 integration tolerance (1e-9 = ~50s step, eliminates numerical energy drift)

%% 2. ORBITAL PARAMETERS (r, v)
Re = 6378.1363;
mu = 398600.4418;
J2 = 1.08262668e-3;
h = base_altitude; 
r0 = [Re + h; 0; 0];

% Include Brouwer J2 equatorial velocity correction so the orbit-averaged
% mean altitude is centered at h (689.00 km) rather than dropping -4.65 km at the poles
inc = base_inclination * (pi / 180);
v_mag = sqrt(mu / (Re + h)) * (1.0 + 0.398 * J2 * ((Re / (Re + h))^2) * (sin(inc)^2));
v0 = [0; v_mag * cos(inc); v_mag * sin(inc)];

%% 3. SIMULATION DURATION
duration_days = inf; % Run until re-entry at 100 km

if isinf(duration_days)
    tf = max_duration_years * 365.25 * 86400; % Hard cap in seconds
else
    tf = duration_days * 86400;
end

%% 4. SOLAR CYCLE FORECAST
start_date = juliandate(datetime(base_launch_date(1), base_launch_date(2), base_launch_date(3), 'TimeZone', 'UTC')); 
global SolarForecast;
SolarForecast = base_solar_forecast; 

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

% Update mass and recompute inertia tensor consistently for true mass
sc.mass = base_mass;
I_xx = (1/12) * sc.mass * (sc.body.width^2 + sc.body.height^2);
I_yy = (1/12) * sc.mass * (sc.body.length^2 + sc.body.height^2);
I_zz = (1/12) * sc.mass * (sc.body.length^2 + sc.body.width^2);
sc.inertia = diag([I_xx, I_yy, I_zz]);

sc.attitude_mode = base_attitude_mode;
sc.gravity_order = base_gravity_order;
sc.sail.is_deployed = true;    
sc.sail.area = base_area;
sc.sail.position = 'back';
sc.rkf_tolerance = rkf_tolerance; 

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

%% 6. PERTURBATIONS
% Options: 'J2' (EGM96 10x10), 'Drag', 'SRP', 'Sun', 'Moon'
effects = {'J2', 'Drag', 'SRP', 'Sun', 'Moon'};

%% 7. OUTPUT & EXPORT SETTINGS
% Modes:
%   'static' - Generates 300-DPI research plots and prints mission report
%   'none'   - Headless batch execution (CSV export only)
Display.Mode = 'static';
Display.ExportCSV = true; 
Display.Tag = sprintf('%s_%s_%dkm_%gkg', base_satellite, base_material, round(base_altitude), base_mass);

%% 8. EXECUTE MISSION
disp('======================================================');
disp('Starting Digital Twin High-Fidelity RKF45 Simulation...');
disp(['Configuration : ', Display.Tag]);
disp(['Start Date    : ', datestr(datetime(start_date, 'ConvertFrom', 'juliandate'))]);
disp(['Duration      : ', num2str(duration_days), ' days']);
disp(['Output Mode   : ', Display.Mode]);
disp('======================================================');

run_mission(r0, v0, tf, sc, effects, Display, start_date);
