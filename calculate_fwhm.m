% calculate_fwhm.m
% Calculates the Full-Width Half-Maximum of Solar Cycles 22, 23, and 24.
% Used for analyzing the duration of extreme atmospheric expansion.

load('rkf v4/Environment/solar_weather_database.mat');

jd = solar_database.jd;
years = 2000 + (jd - juliandate(datetime(2000,1,1))) / 365.25;
f107 = solar_database.F107A; % Use smoothed 81-day average for cycle analysis

% Define approximate peak years for cycles to search for local maxima
cycle_peaks_approx = [1989.5, 2001.0, 2014.0]; 
cycle_names = [22, 23, 24];
baseline_f107 = 70; % Solar minimum baseline flux

figure('Name', 'Solar Cycle FWHM Analysis', 'Color', 'w', 'Position', [100 100 1000 500]);
plot(years, f107, 'k-', 'LineWidth', 1.5); hold on;
grid on;
xlabel('Year'); ylabel('F10.7 (s.f.u.) [81-Day Avg]');
title('Full-Width Half-Maximum (FWHM) of Solar Cycles 22-24');

for i = 1:length(cycle_peaks_approx)
    % Window of +/- 5 years around the approximate peak
    idx_window = find(years >= cycle_peaks_approx(i)-5 & years <= cycle_peaks_approx(i)+5);
    y_window = years(idx_window);
    f_window = f107(idx_window);
    
    [peak_val, peak_idx_local] = max(f_window);
    peak_time = y_window(peak_idx_local);
    
    % Half Maximum threshold
    hm_threshold = baseline_f107 + (peak_val - baseline_f107) / 2;
    
    % Find rise time (first time it crosses threshold before peak)
    idx_rise = find(f_window(1:peak_idx_local) <= hm_threshold, 1, 'last');
    % Find fall time (first time it crosses threshold after peak)
    idx_fall = peak_idx_local + find(f_window(peak_idx_local:end) <= hm_threshold, 1, 'first') - 1;
    
    if isempty(idx_rise) || isempty(idx_fall)
        continue;
    end
    
    rise_time = y_window(idx_rise);
    fall_time = y_window(idx_fall);
    fwhm_years = fall_time - rise_time;
    
    % Plotting and Output
    fprintf('Solar Cycle %d:\n', cycle_names(i));
    fprintf('  Peak Year: %.2f (Value: %.1f s.f.u.)\n', peak_time, peak_val);
    fprintf('  FWHM Duration: %.2f Years (From %.2f to %.2f)\n', fwhm_years, rise_time, fall_time);
    
    % Plot Peak
    plot(peak_time, peak_val, 'ro', 'MarkerFaceColor', 'r');
    % Plot FWHM Line
    plot([rise_time, fall_time], [hm_threshold, hm_threshold], 'b-', 'LineWidth', 2);
    % Text
    text(peak_time, peak_val + 10, sprintf('Cycle %d', cycle_names(i)), 'HorizontalAlignment', 'center');
    text(peak_time, hm_threshold - 10, sprintf('FWHM = %.1f yrs', fwhm_years), 'Color', 'b', 'HorizontalAlignment', 'center');
end

xlim([1985, 2025]);
legend('F10.7 (81-Day)', 'Cycle Peak', 'FWHM Duration');
saveas(gcf, 'Solar_Cycle_FWHM_Analysis.png');
disp('Analysis saved to Solar_Cycle_FWHM_Analysis.png');
