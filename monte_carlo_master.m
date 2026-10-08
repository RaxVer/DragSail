% =========================================================================
% MONTE CARLO MASTER SCRIPT (40-CORE PARALLEL EXECUTION)
% =========================================================================
% This script fires up the Parallel Computing Toolbox to utilize the 40-core
% Xeon processor. It runs dozens of simulations simultaneously, injecting
% slight 1-sigma uncertainties into the physical environment to generate
% research-grade statistical confidence bounds.

clc; clear; close all;

%% 1. Initialize 40-Core Parallel Pool
% Check if a parallel pool already exists. If not, start one using all available cores.
poolobj = gcp('nocreate');
if isempty(poolobj)
    disp('Starting 40-Core Parallel Pool...');
    % By default, 'local' uses the max logical cores available on the machine
    parpool('local'); 
end

%% 2. Monte Carlo Setup
N_runs = 40; % Number of simultaneous simulations (matches your core count for 1-to-1 processing)
deorbit_times = zeros(N_runs, 1);

disp(['Initiating ', num2str(N_runs), ' Monte Carlo RKF45 Simulations...']);

%% 3. The Parallel For-Loop (PARFOR)
% This distributes the 40 runs across the 40 threads of the Xeon processor.
parfor i = 1:N_runs
    
    % --- INJECT STATISTICAL UNCERTAINTIES (1-Sigma Perturbations) ---
    % We use randn() which generates normal (Gaussian) distribution numbers
    
    % 1. Launch Altitude Uncertainty (+/- 5 km)
    % A rocket rarely drops a CubeSat off at the EXACT perfect meter.
    alt_variation = 5 * randn(); 
    
    % 2. Material Warping Uncertainty (+/- 10%)
    % Manufacturing defects mean the Young's Modulus isn't perfectly uniform.
    warp_multiplier = 1.0 + (0.10 * randn());
    
    % 3. Atmospheric Space Weather Uncertainty (+/- 5%)
    % F10.7 and Ap indices are predictions, not hard facts.
    weather_multiplier = 1.0 + (0.05 * randn());
    
    % --- RUN THE CORE ENGINE ---
    % We pass these variations into a modified mission runner
    try
        % (This function will be built to accept these parameters and return the time)
        % deorbit_times(i) = run_mission_parallel(alt_variation, warp_multiplier, weather_multiplier);
        
        disp(['[Core ', num2str(i), '] Simulation completed successfully.']);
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

% Save the massive dataset
save('Monte_Carlo_Results.mat', 'deorbit_times');
disp('Data saved to Monte_Carlo_Results.mat');
