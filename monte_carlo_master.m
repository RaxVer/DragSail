% =========================================================================
% MONTE CARLO MASTER SCRIPT (PARALLEL RESEARCH EXECUTION)
% =========================================================================
% Utilizes the Parallel Computing Toolbox to execute 20 simultaneous
% 14-DOF RKF45 simulations with deterministic per-run seeding, 50-day
% power-safe checkpointing, summary CSV export, and 300-DPI spaghetti plots.

clc; clear; close all;
addpath(genpath(pwd)); % Adds all subdirectories to the path for parallel workers

%% 1. BASELINE CONFIGURATION (UTIAS CanX-7 Flight Benchmark Boilerplate)
% Every parameter below is directly wired into the physics engine and overrides defaults
base_altitude       = 689;             % Baseline initial deployment altitude (km)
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

% Monte Carlo 1-Sigma Uncertainty Dispersions
sigma_altitude_km   = 1.5;             % +/- 1.5 km (1-sigma GPS/TLE deployment altitude dispersion)
sigma_stiffness_pct = 0.10;            % +/- 10% (1-sigma structural membrane stiffness / billowing)
sigma_weather_pct   = 0.05;            % +/- 5% (1-sigma NRLMSISE-00 atmospheric density dispersion)

% Parallel Execution Settings
N_runs              = 20;              % Total Monte Carlo simulations to execute
N_workers           = 16;              % Parallel worker processes (16 prevents swap thrashing on 40GB RAM)

%% 2. Initialize Parallel Pool
poolobj = gcp('nocreate');
if isempty(poolobj)
    fprintf('Starting %d-Worker Parallel Pool for %d Monte Carlo Runs...\n', N_workers, N_runs);
    c = parcluster('local');
    c.NumWorkers = max(c.NumWorkers, N_workers);
    parpool(c, N_workers); 
end

%% 3. Monte Carlo Setup & Deterministic Perturbation Table
deorbit_times = zeros(N_runs, 1);
alt_variations = zeros(N_runs, 1);
warp_multipliers = zeros(N_runs, 1);
weather_multipliers = zeros(N_runs, 1);

% Deterministically generate 1-sigma perturbations per run ID so power-cut
% resumes always use the exact same physical parameters for every run_id
for i = 1:N_runs
    s_rng = RandStream('mt19937ar', 'Seed', 10000 + i);
    alt_variations(i)      = sigma_altitude_km * randn(s_rng);
    warp_multipliers(i)    = 1.0 + sigma_stiffness_pct * randn(s_rng);
    weather_multipliers(i) = 1.0 + sigma_weather_pct * randn(s_rng);
end

all_t = cell(N_runs, 1);
all_alt = cell(N_runs, 1);
all_area = cell(N_runs, 1);

% Check for any previously completed run checkpoints matching this exact configuration
config_sig = sprintf('%s_%s_%s_fp_torque_grav%d_%dkm_%gkg_%gm2_tol%.0e', ...
    base_satellite, base_material, lower(base_attitude_mode), base_gravity_order, ...
    round(base_altitude), base_mass, base_area, rkf_tolerance);
completed_mask = false(N_runs, 1);

for i = 1:N_runs
    done_file = sprintf('MC_Run_%d_done.mat', i);
    if isfile(done_file)
        try
            cp = load(done_file);
            if isfield(cp, 'config_sig') && strcmpi(cp.config_sig, config_sig)
                deorbit_times(i) = cp.deorbit_time_years;
                all_t{i} = cp.t_down;
                all_alt{i} = cp.alt_down;
                all_area{i} = cp.area_down;
                completed_mask(i) = true;
                fprintf('[CHECKPOINT LOADED] Run %d already finished (Deorbit: %.3f years)\n', i, deorbit_times(i));
            end
        catch
            completed_mask(i) = false;
        end
    end
end

runs_to_run = find(~completed_mask);
num_to_run = length(runs_to_run);
disp(['Initiating Monte Carlo RKF45: ', num2str(num_to_run), ' runs to compute (', num2str(sum(completed_mask)), ' already completed).']);

batch_alt_var = alt_variations(runs_to_run);
batch_warp_mult = warp_multipliers(runs_to_run);
batch_weather_mult = weather_multipliers(runs_to_run);
batch_run_ids = runs_to_run;

batch_deorbit_times = zeros(num_to_run, 1);
batch_all_t = cell(num_to_run, 1);
batch_all_alt = cell(num_to_run, 1);
batch_all_area = cell(num_to_run, 1);

%% 4. The Parallel For-Loop (PARFOR)
parfor idx = 1:num_to_run
    run_id       = batch_run_ids(idx);
    alt_var      = batch_alt_var(idx);
    warp_mult    = batch_warp_mult(idx);
    weather_mult = batch_weather_mult(idx);
    
    % --- RUN THE CORE ENGINE WITH RUN ID CHECKPOINTING ---
    try
        [d_time, t_down, alt_down, area_down] = run_mission_parallel( ...
            base_altitude, base_satellite, base_mass, base_area, base_material, ...
            base_launch_date, alt_var, warp_mult, weather_mult, run_id, ...
            base_inclination, base_attitude_mode, [], ...
            base_solar_forecast, rkf_tolerance, [], max_duration_years, base_gravity_order);
        
        batch_deorbit_times(idx) = d_time;
        batch_all_t{idx} = t_down;
        batch_all_alt{idx} = alt_down;
        batch_all_area{idx} = area_down;
        
        disp(['[Worker ', num2str(run_id), '] Simulation completed successfully and saved to disk.']);
    catch ME
        disp(['[Worker ', num2str(run_id), '] Simulation FAILED: ', ME.message]);
        batch_deorbit_times(idx) = NaN;
    end
end

% Map completed parallel batch results into overall Monte Carlo containers
for idx = 1:num_to_run
    run_id = runs_to_run(idx);
    deorbit_times(run_id) = batch_deorbit_times(idx);
    all_t{run_id} = batch_all_t{idx};
    all_alt{run_id} = batch_all_alt{idx};
    all_area{run_id} = batch_all_area{idx};
end

%% 5. Statistical Output & Summary Table
disp('====================================================');
disp('MONTE CARLO STATISTICAL ANALYSIS COMPLETE');
disp('====================================================');
valid_runs = deorbit_times(~isnan(deorbit_times));
disp(['Successful Runs       : ', num2str(length(valid_runs)), ' / ', num2str(N_runs)]);
if ~isempty(valid_runs)
    disp(['Mean Deorbit Time     : ', num2str(mean(valid_runs)), ' years (', num2str(mean(valid_runs)*365.25), ' days)']);
    disp(['Std Dev Deorbit Time  : ', num2str(std(valid_runs)), ' years']);
    disp(['95% Confidence Bounds : ', num2str(prctile(valid_runs, 2.5)), ' to ', num2str(prctile(valid_runs, 97.5)), ' years']);
end

%% 6. GENERATE SPAGHETTI PLOTS & EXPORT RESEARCH DATASETS
disp('Generating Monte Carlo visualization graphs...');
filename_prefix = sprintf('MC_%s_%s_%dkm_%gkg', base_satellite, base_material, round(base_altitude), base_mass);

fig1 = figure('Name', 'Monte Carlo Analysis: Altitude Decay', 'Visible', 'off', 'Color', 'w', 'Position', [100, 100, 850, 600]);
hold on; grid on;
for i = 1:N_runs
    if ~isempty(all_t{i})
        plot(all_t{i}, all_alt{i}, 'b', 'LineWidth', 0.6, 'Color', [0 0 1 0.35]);
    end
end
title(sprintf('Monte Carlo (%d Runs): Altitude Decay Profile (%s, %s, %d km)', N_runs, base_satellite, base_material, round(base_altitude)), 'FontSize', 13, 'FontWeight', 'bold', 'Color', 'k');
xlabel('Time (Years)', 'FontSize', 12, 'Color', 'k');
ylabel('Altitude (km)', 'FontSize', 12, 'Color', 'k');
set(gca, 'FontSize', 11, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [0.15 0.15 0.15]);

fig2 = figure('Name', 'Monte Carlo Analysis: Sail Health & Effective Drag Area', 'Visible', 'off', 'Color', 'w', 'Position', [120, 120, 1250, 560]);

subplot(1, 2, 1);
hold on; grid on;
for i = 1:N_runs
    if ~isempty(all_t{i})
        plot(all_t{i}, all_area{i}, 'r', 'LineWidth', 0.7, 'Color', [0.85 0.1 0.1 0.40]);
    end
end
title(sprintf('Physical Membrane Health (ATOX Erosion)\n(%s, %s, %d km)', base_satellite, base_material, round(base_altitude)), 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'k');
xlabel('Time (Years)', 'FontSize', 11, 'Color', 'k');
ylabel('Un-eroded Membrane Area (m^2)', 'FontSize', 11, 'Color', 'k');
set(gca, 'FontSize', 10, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [0.15 0.15 0.15]);

subplot(1, 2, 2);
hold on; grid on;
Re_plot = 6378.1363;
mu_plot = 398600.4418;
for i = 1:N_runs
    if ~isempty(all_t{i}) && ~isempty(all_alt{i})
        alt_vec = max(100.0, all_alt{i});
        r_vec = Re_plot + alt_vec;
        v_vec = sqrt(mu_plot ./ r_vec) * 1000.0;
        rho_est = 1.8e-14 * exp(-(alt_vec - 689.0) / 62.0) * weather_multipliers(i);
        tau_aero_v = 0.5 * rho_est .* (v_vec.^2) * 2.2 .* all_area{i} * 0.17;
        tau_srp_v  = 4.56e-6 * 1.3 .* all_area{i} * 0.17 * 0.70;
        tau_mag_v  = 0.08 * (base_mass / 3.75) * 3.12e-5 .* ((Re_plot ./ r_vec).^3) * 1.58;
        tau_dist_v = tau_srp_v + tau_mag_v;
        theta_eq_v = (acos(0.5) * tau_dist_v + atan(0.025/0.17) * tau_aero_v) ./ (tau_dist_v + tau_aero_v);
        A_eff_vec  = all_area{i} * 0.90 .* cos(theta_eq_v);
        plot(all_t{i}, A_eff_vec, 'Color', [0.0 0.55 0.25 0.40], 'LineWidth', 0.7);
    end
end
title(sprintf('Attitude-Projected Effective Drag Area (A_{eff})\n(%s - First-Principles Torque Equilibrium)', base_satellite), 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'k');
xlabel('Time (Years)', 'FontSize', 11, 'Color', 'k');
ylabel('Effective Projected Drag Area (m^2)', 'FontSize', 11, 'Color', 'k');
set(gca, 'FontSize', 10, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [0.15 0.15 0.15]);

disp('Saving High-Resolution Graphics & Research Tables...');
exportgraphics(fig1, [filename_prefix, '_Altitude.png'], 'Resolution', 300, 'BackgroundColor', 'white');
exportgraphics(fig2, [filename_prefix, '_Area.png'], 'Resolution', 300, 'BackgroundColor', 'white');
close(fig1);
close(fig2);

% Export Run-by-Run Summary CSV for Research Paper Tables
summary_table = table( ...
    (1:N_runs)', ...
    base_altitude + alt_variations, ...
    alt_variations, ...
    warp_multipliers, ...
    weather_multipliers, ...
    deorbit_times, ...
    deorbit_times * 365.25, ...
    'VariableNames', {'Run_ID', 'Initial_Altitude_km', 'Alt_Perturbation_km', ...
                      'Stiffness_Multiplier', 'Weather_Multiplier', ...
                      'Deorbit_Time_Years', 'Deorbit_Time_Days'});
writetable(summary_table, [filename_prefix, '_Summary.csv']);

save([filename_prefix, '_Results.mat'], ...
    'deorbit_times', 'alt_variations', 'warp_multipliers', 'weather_multipliers', ...
    'all_t', 'all_alt', 'all_area', 'summary_table');

disp(['All data, summary CSV, and 300-DPI images saved with prefix: ', filename_prefix]);
