% update_results.m
data = readmatrix('Decay_Results.csv', 'NumHeaderLines', 1);

% Add Days column (Years * 365.25)
data(:, 4) = data(:, 3) * 365.25;

% Rewrite CSV
fid = fopen('Decay_Results.csv', 'w');
fprintf(fid, 'Altitude (km),Sail Area (m^2),Deorbit Time (Years),Deorbit Time (Days)\n');
for i = 1:size(data, 1)
    fprintf(fid, '%d,%.2f,%.4f,%.2f\n', data(i, 1), data(i, 2), data(i, 3), data(i, 4));
end
fclose(fid);
disp('CSV updated with Days column.');

% Plot Linear Graph
altitudes = 300:25:800;
areas = [4.0, 2.0, 1.0, 0.5, 0.25];
deorbit_times = zeros(length(altitudes), length(areas));

for j = 1:length(areas)
    for i = 1:length(altitudes)
        idx = find(data(:,1) == altitudes(i) & data(:,2) == areas(j));
        if ~isempty(idx)
            deorbit_times(i, j) = data(idx(1), 3);
        else
            deorbit_times(i, j) = NaN;
        end
    end
end

figure('Name', 'Master Decay Comparison (Linear)', 'Color', 'k', 'Position', [100 100 800 600]);
colors = {'g', 'c', 'y', 'm', 'r'};
hold on;
for j = 1:length(areas)
    valid_idx = ~isnan(deorbit_times(:, j));
    plot(altitudes(valid_idx), deorbit_times(valid_idx, j), '-o', 'Color', colors{j}, 'LineWidth', 2, 'MarkerFaceColor', colors{j});
end
hold off;

set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
grid on; ax = gca; ax.GridColor = [0.3 0.3 0.3];
% Removed the YScale = log to keep it linear

title('Orbital Decay Time vs. Initial Altitude', 'Color', 'w', 'FontSize', 14);
xlabel('Initial Altitude (km)', 'Color', 'w', 'FontSize', 12);
ylabel('Deorbit Time (Years)', 'Color', 'w', 'FontSize', 12);

hold on;
yline(5, '--w', 'UN 5-Year Guideline', 'LineWidth', 2, 'LabelHorizontalAlignment', 'left');
hold off;

leg_labels = arrayfun(@(a) sprintf('Area = %.2f m^2', a), areas, 'UniformOutput', false);
legend(leg_labels, 'TextColor', 'w', 'Color', 'none', 'Location', 'northwest');

saveas(gcf, 'Master_Decay_Comparison_Linear.png');
disp('Master plot saved as Master_Decay_Comparison_Linear.png');
