% =========================================================================
% MONTE CARLO MASTER SCRIPT (40-CORE PARALLEL EXECUTION)
% =========================================================================
% This script fires up the Parallel Computing Toolbox to utilize the 40-core
% Xeon processor. It runs dozens of simulations simultaneously, injecting
% slight 1-sigma uncertainties into the physical environment to generate
% research-grade statistical confidence bounds.

clc; clear; close all;
addpath(genpath(pwd)); % Crucial: Adds all subdirectories to the path for the parallel workers

%% 1. BASELINE CONFIGURATION
% Change these parameters to test different satellites or orbits
base_altitude = 689; % Baseline initial altitude (km)
base_satellite = '3U'; % Options: '1U', '3U', '6U', '12U'
base_mass = 3.5;     % Satellite mass (kg)
base_area = 4.0;     % Drag sail area (m^2)
base_material = 'Kapton'; % Options: 'Kapton', 'Mylar', 'CP1', 'Teflon'
base_launch_date = [2017, 5, 4]; % [Year, Month, Day]

%% 2. Initialize 20-Worker Parallel Pool
poolobj = gcp('nocreate');
if isempty(poolobj)
    disp('Starting 20-Worker Parallel Pool...');
    parpool('local', 20); 
end

%% 3. Monte Carlo Setup
N_runs = 20; % Exactly 20 simultaneous simulations (fits perfectly in 39 GiB RAM)
deorbit_times = zeros(N_runs, 1);

all_t = cell(N_runs, 1);
all_alt = cell(N_runs, 1);
all_area = cell(N_runs, 1);

% Check for any previously completed run checkpoints
completed_mask = false(N_runs, 1);
for i = 1:N_runs
    done_file = sprintf('MC_Run_%d_done.mat', i);
    if isfile(done_file)
        try
            cp = load(done_file);
            deorbit_times(i) = cp.deorbit_time_years;
            all_t{i} = cp.t_down;
            all_alt{i} = cp.alt_down;
            all_area{i} = cp.area_down;
            completed_mask(i) = true;
            fprintf('[CHECKPOINT LOADED] Run %d already finished (Deorbit: %.3f years)\n', i, deorbit_times(i));
        catch
            completed_mask(i) = false;
        end
    end
end

runs_to_run = find(~completed_mask)';
disp(['Initiating Monte Carlo RKF45: ', num2str(length(runs_to_run)), ' runs to compute (', num2str(sum(completed_mask)), ' already completed).']);

%% 4. The Parallel For-Loop (PARFOR)
parfor idx = 1:length(runs_to_run)
    i = runs_to_run(idx);
    
    % --- INJECT STATISTICAL UNCERTAINTIES (1-Sigma Perturbations) ---
    alt_variation = 5 * randn(); 
    warp_multiplier = 1.0 + (0.10 * randn());
    weather_multiplier = 1.0 + (0.05 * randn());
    
    % --- RUN THE CORE ENGINE WITH RUN ID CHECKPOINTING ---
    try
        [deorbit_times(i), t_down, alt_down, area_down] = run_mission_parallel(base_altitude, base_satellite, base_mass, base_area, base_material, base_launch_date, alt_variation, warp_multiplier, weather_multiplier, i);
        
        all_t{i} = t_down;
        all_alt{i} = alt_down;
        all_area{i} = area_down;
        
        disp(['[Core ', num2str(i), '] Simulation completed successfully and saved to disk.']);
    catch ME
        disp(['[Core ', num2str(i), '] Simulation FAILED: ', ME.message]);
        deorbit_times(i) = NaN;
    end
    
end

%% 4. Statistical Output
disp('====================================================');
disp('MONTE CARLO STATISTICAL ANALYSIS COMPLETE');
disp('====================================================');
valid_runs = deorbit_times(~isnan(deorbit_times));
disp(['Successful Runs: ', num2str(length(valid_runs)), ' / ', num2str(N_runs)]);
disp(['Mean Deorbit Time: ', num2str(mean(valid_runs)), ' years']);
disp(['95% Confidence Bounds: ', num2str(prctile(valid_runs, 2.5)), ' to ', num2str(prctile(valid_runs, 97.5)), ' years']);

%% 5. GENERATE SPAGHETTI PLOTS
disp('Generating Monte Carlo visualization graphs...');
fig1 = figure('Name', 'Monte Carlo Analysis: Altitude Decay', 'Position', [100, 100, 800, 600]);
hold on; grid on;
for i = 1:N_runs
    if ~isempty(all_t{i})
        plot(all_t{i}, all_alt{i}, 'b', 'LineWidth', 0.5, 'Color', [0 0 1 0.3]); % Semi-transparent blue
    end
end
title('Monte Carlo (40 Runs): Altitude Decay Profile', 'FontSize', 14, 'FontWeight', 'bold');
xlabel('Time (Years)', 'FontSize', 12);
ylabel('Altitude (km)', 'FontSize', 12);
set(gca, 'FontSize', 11);

fig2 = figure('Name', 'Monte Carlo Analysis: Sail Area Degradation', 'Position', [150, 150, 800, 600]);
hold on; grid on;
for i = 1:N_runs
    if ~isempty(all_t{i})
        plot(all_t{i}, all_area{i}, 'r', 'LineWidth', 0.5, 'Color', [1 0 0 0.3]); % Semi-transparent red
    end
end
title('Monte Carlo (40 Runs): Effective Sail Area (Warping + Deflation)', 'FontSize', 14, 'FontWeight', 'bold');
xlabel('Time (Years)', 'FontSize', 12);
ylabel('Effective Area (m^2)', 'FontSize', 12);
set(gca, 'FontSize', 11);

% Save the massive dataset and high-res images
disp('Saving High-Resolution Graphics...');
% Create dynamic filenames based on configuration
filename_prefix = sprintf('MC_%s_%dkm_%dkg', base_material, base_altitude, base_mass);
exportgraphics(fig1, [filename_prefix, '_Altitude.png'], 'Resolution', 300);
exportgraphics(fig2, [filename_prefix, '_Area.png'], 'Resolution', 300);

save([filename_prefix, '_Results.mat'], 'deorbit_times', 'all_t', 'all_alt', 'all_area');
disp(['All data and 300-DPI images saved with prefix: ', filename_prefix]);
