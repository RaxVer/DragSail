% run_batch_analysis.m
clc; clear; close all;
addpath(genpath(pwd));

altitudes = 300:25:800;
areas = [4.0, 2.0, 1.0, 0.5, 0.25];
effects = {'Drag', 'SRP', 'J2', 'Sun', 'Moon'};
Re = 6378.1363;
mu = 398600.4415;

% Max simulation duration: 150 years
max_years = 150;
duration_max = max_years * 365.25 * 86400;

% Matrix to hold deorbit times in years
deorbit_times = zeros(length(altitudes), length(areas));

% Create directory for plots
if ~exist('Batch_Plots', 'dir')
    mkdir('Batch_Plots');
end

% Open CSV file
fid = fopen('Decay_Results.csv', 'w');
fprintf(fid, 'Altitude (km),Sail Area (m^2),Deorbit Time (Years),Deorbit Time (Days)\n');

fprintf('Starting Batch Analysis (%d simulations total)...\n', length(altitudes)*length(areas));

for j = 1:length(areas)
    sc = CubeSat_6U();
    sc.sail.is_deployed = true;
    sc.sail.area = areas(j);
    
    for i = 1:length(altitudes)
        alt0 = altitudes(i);
        r0 = [Re + alt0, 0, 0];
        v_circ = sqrt(mu / (Re + alt0));
        v0 = [0, v_circ*cosd(51.6), v_circ*sind(51.6)];
        
        fprintf('Simulating: Alt = %d km | Area = %.2f m^2 ... ', alt0, sc.sail.area);
        
        % Run the secular engine silently
        [t, state] = fast_forward_orbit(r0, v0, [0 duration_max], sc, effects);
        
        % Check if decayed
        final_alt = vecnorm(state(end,1:3)) - Re;
        decay_years = t(end) / (365.25 * 86400);
        
        if final_alt <= 101
            deorbit_times(i, j) = decay_years;
            fprintf('Decayed in %.2f years.\n', decay_years);
        else
            deorbit_times(i, j) = NaN; % Did not decay within 150 years
            fprintf('Did not decay within %d years.\n', max_years);
        end
        
        % Write to CSV
        fprintf(fid, '%d,%.2f,%.4f,%.2f\n', alt0, sc.sail.area, decay_years, decay_years * 365.25);
        
        % Plot individual decay curve
        alt_history = vecnorm(state(:,1:3), 2, 2) - Re;
        t_history_yrs = t / (365.25 * 86400);
        
        fig = figure('Visible', 'off', 'Color', 'k');
        plot(t_history_yrs, alt_history, 'g', 'LineWidth', 2);
        set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
        grid on; ax = gca; ax.GridColor = [0.3 0.3 0.3];
        title(sprintf('Decay: Alt %d km, Area %.2f m^2', alt0, sc.sail.area), 'Color', 'w');
        xlabel('Time (Years)', 'Color', 'w');
        ylabel('Altitude (km)', 'Color', 'w');
        
        filename = sprintf('Batch_Plots/Decay_%dkm_%.2fm2.png', alt0, sc.sail.area);
        saveas(fig, filename);
        close(fig);
    end
end
fclose(fid);
fprintf('All simulations completed. Results saved to Decay_Results.csv\n');

% Plot Master Graph
figure('Name', 'Master Decay Comparison', 'Color', 'k', 'Position', [100 100 800 600]);
colors = {'g', 'c', 'y', 'm', 'r'};
hold on;
for j = 1:length(areas)
    % Only plot points that actually decayed
    valid_idx = ~isnan(deorbit_times(:, j));
    plot(altitudes(valid_idx), deorbit_times(valid_idx, j), '-o', 'Color', colors{j}, 'LineWidth', 2, 'MarkerFaceColor', colors{j});
end
hold off;

set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
grid on; ax = gca; ax.GridColor = [0.3 0.3 0.3];
% Set y scale to log since decay times vary exponentially
set(gca, 'YScale', 'log');

title('Orbital Decay Time vs. Initial Altitude', 'Color', 'w', 'FontSize', 14);
xlabel('Initial Altitude (km)', 'Color', 'w', 'FontSize', 12);
ylabel('Deorbit Time (Years) [Log Scale]', 'Color', 'w', 'FontSize', 12);

% Add 5-year UN limit line
hold on;
yline(5, '--w', 'UN 5-Year Guideline', 'LineWidth', 2, 'LabelHorizontalAlignment', 'left', 'FontColor', 'w');
hold off;

leg_labels = arrayfun(@(a) sprintf('Area = %.2f m^2', a), areas, 'UniformOutput', false);
legend(leg_labels, 'TextColor', 'w', 'Color', 'none', 'Location', 'northwest');

saveas(gcf, 'Master_Decay_Comparison.png');
disp('Master plot saved as Master_Decay_Comparison.png');
