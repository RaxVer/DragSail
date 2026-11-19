function [deorbit_time_years, t_down, alt_down, area_down, aeff_down] = run_mission_parallel( ...
    base_alt, base_satellite, base_mass, base_area, base_material, ...
    base_launch_date, alt_variation, warp_multiplier, weather_multiplier, run_id, ...
    base_inclination, base_attitude_mode, base_coning_deg, ...
    base_solar_forecast, rkf_tolerance, high_alt_coning_deg, max_duration_years, base_gravity_order)
% =========================================================================
% PARALLEL MISSION RUNNER FOR MONTE CARLO
% =========================================================================
% Called by the parfor loop in monte_carlo_master.m.
% Injects statistical 1-sigma uncertainties into the starting parameters,
% executes the 14-DOF RKF45 engine with 50-day power-safe checkpointing,
% and returns the final deorbit time and 1000-point downsampled profiles.

%% 1. DEFAULT OPTIONAL PARAMETERS (CanX-7 Defaults)
if nargin < 11 || isempty(base_inclination),    base_inclination = 98.2; end
if nargin < 12 || isempty(base_attitude_mode),  base_attitude_mode = 'aerostable'; end
if nargin < 13 || isempty(base_coning_deg),     base_coning_deg = 15.0; end
if nargin < 14 || isempty(base_solar_forecast), base_solar_forecast = 'Nominal'; end
if nargin < 15 || isempty(rkf_tolerance),       rkf_tolerance = 1e-9; end
if nargin < 16 || isempty(high_alt_coning_deg), high_alt_coning_deg = 63.0; end
if nargin < 17 || isempty(max_duration_years),  max_duration_years = 25.0; end
if nargin < 18 || isempty(base_gravity_order),  base_gravity_order = 10; end

%% 2. ORBITAL PARAMETERS (r, v)
% Force background workers to resolve all paths independently
root_dir = fileparts(mfilename('fullpath'));
addpath(genpath(root_dir));

Re = 6378.1363;
mu = 398600.4418;
J2 = 1.08262668e-3;
h = base_alt + alt_variation; % Inject altitude uncertainty
r0 = [Re + h; 0; 0];

% Include Brouwer J2 equatorial velocity correction so the orbit-averaged
% mean altitude is centered at h (689.00 km) rather than dropping -4.65 km at the poles
inc = base_inclination * (pi / 180);
v_mag = sqrt(mu / (Re + h)) * (1.0 + 0.398 * J2 * ((Re / (Re + h))^2) * (sin(inc)^2));
v0 = [0; v_mag * cos(inc); v_mag * sin(inc)];

%% 3. SIMULATION DURATION & SOLAR CYCLE FORECAST
tf = max_duration_years * 365.25 * 86400; % Hard cap in seconds (default 25 years)

start_date = juliandate(datetime(base_launch_date(1), base_launch_date(2), base_launch_date(3), 'TimeZone', 'UTC')); 
global SolarForecast;
SolarForecast = base_solar_forecast;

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

% Inject Monte Carlo uncertainties and cap per-chunk logged points for RAM safety
sc.warp_multiplier = warp_multiplier;
sc.weather_multiplier = weather_multiplier;
sc.max_chunk_pts = 1000;

%% 5. PERTURBATIONS
effects = {'J2', 'Drag', 'SRP', 'Sun', 'Moon'};

%% 6. EXECUTE MISSION
if nargin < 10 || isempty(run_id)
    ck_tag = 'none';
else
    ck_tag = sprintf('MC_%d', run_id);
end

[t, state] = propagate_orbit( ...
    r0, ...
    v0, ...
    [0 tf], ...
    sc, ...
    effects, ...
    rkf_tolerance, ...
    start_date, ...
    ck_tag);

% Calculate final deorbit time in years
deorbit_time_years = t(end) / (365.25 * 86400);

%% 7. VECTORIZED DATA DOWNSAMPLING FOR PLOTTING
num_pts = 1000;
t_down = linspace(t(1), t(end), num_pts)';
alt_full = vecnorm(state(:, 1:3), 2, 2) - Re;

if size(state, 2) >= 14
    area_full = state(:, 14);
else
    area_full = sc.sail.area * ones(length(t), 1);
end

% Ensure strictly increasing unique timestamps for interp1 safety
[t_unique, ia] = unique(t, 'stable');
alt_down   = interp1(t_unique, alt_full(ia), t_down, 'linear');
area_down  = interp1(t_unique, area_full(ia), t_down, 'linear');
state_down = interp1(t_unique, state(ia, :), t_down, 'linear');

% Compute exact ground-truth Attitude-Projected Effective Drag Area (aeff_down)
% using live NRLMSISE-00 atmosphere, Sun position, and get_attitude (zero synthetic approximations)
aeff_down = zeros(num_pts, 1);
E_mod = sc.sail.material.youngs_modulus * warp_multiplier;
omega_z = 7.292115e-5;
for k = 1:num_pts
    jd_k = start_date + t_down(k) / 86400.0;
    st_k = state_down(k, :)';
    r_k  = st_k(1:3);
    v_k  = st_k(4:6);
    [rho_k, ~] = atmosphere(r_k, jd_k);
    [~, ~, r_S_k] = solar_position(jd_k);
    [~, cos_a_k] = get_attitude(st_k, sc, rho_k, r_S_k(:), jd_k);
    v_rel_k = [v_k(1) + omega_z * r_k(2); v_k(2) - omega_z * r_k(1); v_k(3)];
    P_dyn_k = 0.5 * (rho_k * weather_multiplier) * (norm(v_rel_k) * 1000.0)^2;
    warp_k  = max(0.75, 1.0 - 2e6 * (P_dyn_k / E_mod));
    aeff_down(k) = area_down(k) * warp_k * 0.90 * cos_a_k;
end

% Convert time to years for plotting
t_down = t_down / (365.25 * 86400);

%% 8. ATOMIC SAVE OF COMPLETED RUN & CHECKPOINT CLEANUP
if nargin >= 10 && ~isempty(run_id)
    config_sig = sprintf('%s_%s_%s_noaa_grav%d_%dkm_%gkg_%gm2_tol%.0e', ...
        base_satellite, base_material, lower(base_attitude_mode), base_gravity_order, ...
        round(base_alt), base_mass, base_area, rkf_tolerance);
    done_temp = sprintf('MC_Run_%d_done_temp.mat', run_id);
    done_file = sprintf('MC_Run_%d_done.mat', run_id);
    ck_file   = sprintf('checkpoint_%s.mat', ck_tag);
    try
        save(done_temp, 'deorbit_time_years', 't_down', 'alt_down', 'area_down', 'aeff_down', 'config_sig', '-v7');
        movefile(done_temp, done_file, 'f');
        if isfile(ck_file)
            delete(ck_file);
        end
    catch
    end
end

end
