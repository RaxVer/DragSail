% MATLAB Plotting Script
clc; clear; close all;

% 1. Find the newest CSV
files = dir('D:\THAPARSAT\DASSAULT SYSTEMES\Version_6\Simulation_Data_*.csv');
[~, idx] = max([files.datenum]);
newest_csv = fullfile(files(idx).folder, files(idx).name);

disp(['Reading data from: ', newest_csv]);

T = readtable(newest_csv);

time = T.Time_Days;
altitude = T.Altitude_km;
sail_area = T.SailArea_m2;

initial_area = 4.0; % For CanX-7
efficiency = (sail_area / initial_area) * 100;

artifact_dir = 'C:\Users\acer\.gemini\antigravity-ide\brain\3a54e7c5-a9f9-425a-b1f8-f9f5cf8b7d41';

% 2. Plot Time vs Altitude
fig1 = figure('Visible', 'off', 'Position', [100 100 1000 600]);
plot(time, altitude, 'b', 'LineWidth', 2);
title('CanX-7 Secular Simulation: Altitude vs Time', 'FontSize', 16);
xlabel('Time (Days)', 'FontSize', 14);
ylabel('Altitude (km)', 'FontSize', 14);
grid on;
alt_path = fullfile(artifact_dir, 'canx7_altitude.png');
saveas(fig1, alt_path);

% 3. Plot Time vs Sail Health and Efficiency
fig2 = figure('Visible', 'off', 'Position', [100 100 1000 600]);
yyaxis left
plot(time, sail_area, 'r', 'LineWidth', 2);
xlabel('Time (Days)', 'FontSize', 14);
ylabel('Sail Area (m^2)', 'FontSize', 14);
set(gca, 'YColor', 'r');

yyaxis right
plot(time, efficiency, 'g--', 'LineWidth', 2);
ylabel('Sail Efficiency / Health (%)', 'FontSize', 14);
set(gca, 'YColor', 'g');
ylim([0 105]);

title('CanX-7 Secular Simulation: Sail Health Degradation (Linear Perforation)', 'FontSize', 16);
grid on;
health_path = fullfile(artifact_dir, 'canx7_health.png');
saveas(fig2, health_path);

disp(['Plots saved to ', alt_path, ' and ', health_path]);
