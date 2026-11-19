% ========================================================================
% run_mission.m
% ========================================================================
%
% Research Mission Controller
%
% Executes 14-DOF RKF45 propagation with power-safe checkpointing,
% computes Classical Orbital Elements (COE) history, exports CSV/MAT
% datasets, and generates 300-DPI publication plots.
%
% ========================================================================

function run_mission( ...
    r0, ...
    v0, ...
    tf, ...
    sc, ...
    effects, ...
    Display, ...
    jd0)

%% Constants
Re = 6378.1363;            % Earth radius (km)
mu = 398600.4418;          % Earth gravitational parameter (km^3/s^2)

if nargin < 7 || isempty(jd0)
    jd0 = juliandate(datetime('now','TimeZone','UTC'));
end

if isfield(Display, 'Tag') && ~isempty(Display.Tag)
    ck_tag = Display.Tag;
else
    ck_tag = 'CanX7';
end

%% Run Simulation
tol_val = 1e-9;
if isfield(sc, 'rkf_tolerance') && ~isempty(sc.rkf_tolerance)
    tol_val = sc.rkf_tolerance;
end

disp('Initializing High-Fidelity RKF45 Integrator...');
[t, state] = propagate_orbit( ...
    r0, ...
    v0, ...
    [0 tf], ...
    sc, ...
    effects, ...
    tol_val, ...
    jd0, ...
    ck_tag);

%% Compute Orbital Elements History (Vectorized)
coe = orbital_elements_history(state, mu);
altitude = vecnorm(state(:, 1:3), 2, 2) - Re;
t_days = t / 86400;

if size(state, 2) >= 14
    sail_area = state(:, 14);
else
    sail_area = zeros(length(t), 1);
end

%% CSV Export
if isfield(Display, 'ExportCSV') && Display.ExportCSV
    disp('Exporting simulation data to CSV...');
    
    export_matrix = [t_days, altitude, coe, sail_area];
    csv_filename = sprintf('Simulation_Data_%s_%s.csv', ck_tag, datestr(now, 'yyyymmdd_HHMMSS'));
    
    T = array2table(export_matrix, 'VariableNames', ...
        {'Time_Days', 'Altitude_km', 'SemiMajorAxis_km', 'Eccentricity', ...
         'Inclination_deg', 'RAAN_deg', 'ArgOfPerigee_deg', 'TrueAnomaly_deg', 'SailArea_m2'});
    writetable(T, csv_filename);
    disp(['Data successfully exported to: ', csv_filename]);
end

%% Static Research Plots & Mission Report
switch lower(Display.Mode)

    case "static"
        disp('Generating and saving 300-DPI analytical mission plots...');
        
        % 1. Dedicated Altitude Decay Plot
        f_alt = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 500]);
        plot(t_days, altitude, 'b-', 'LineWidth', 2);
        grid on;
        xlabel('Time (Days)', 'FontSize', 12, 'Color', 'k');
        ylabel('Altitude (km)', 'FontSize', 12, 'Color', 'k');
        title(sprintf('High-Fidelity RKF45 Simulation (%s): Altitude Decay vs Time', strrep(ck_tag, '_', ' ')), 'FontSize', 13, 'Color', 'k');
        set(gca, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [0.15 0.15 0.15]);
        alt_png = sprintf('%s_Altitude_Decay.png', ck_tag);
        exportgraphics(f_alt, alt_png, 'Resolution', 300, 'BackgroundColor', 'white');
        close(f_alt);

        % 2. Dedicated Sail Area Decay Plot
        if size(state, 2) >= 14
            f_sail = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 500]);
            plot(t_days, sail_area, 'r-', 'LineWidth', 2);
            grid on;
            xlabel('Time (Days)', 'FontSize', 12, 'Color', 'k');
            ylabel('Sail Area (m^2)', 'FontSize', 12, 'Color', 'k');
            title(sprintf('Drag Sail Area Degradation (%s - Linear Perforation)', strrep(ck_tag, '_', ' ')), 'FontSize', 13, 'Color', 'k');
            set(gca, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [0.15 0.15 0.15]);
            sail_png = sprintf('%s_Sail_Area.png', ck_tag);
            exportgraphics(f_sail, sail_png, 'Resolution', 300, 'BackgroundColor', 'white');
            close(f_sail);
        end

        % 3. 3D Trajectory Plot
        f_orbit = plot_orbit(state, r0, Re, sc.name, 'off');
        orbit_png = sprintf('%s_3D_Trajectory.png', ck_tag);
        exportgraphics(f_orbit, orbit_png, 'Resolution', 300, 'BackgroundColor', 'white');
        close(f_orbit);

        % 4. Classical Orbital Elements Evolution Plot
        f_coe = plot_orbital_elements(t, coe, state, 'off');
        coe_png = sprintf('%s_Orbital_Elements.png', ck_tag);
        exportgraphics(f_coe, coe_png, 'Resolution', 300, 'BackgroundColor', 'white');
        close(f_coe);

        disp(['Plots successfully saved with prefix: ', ck_tag]);

        mission_report( ...
            t, ...
            state, ...
            coe, ...
            sc, ...
            effects);

    case "none"
        % Headless batch mode - print text summary only
        mission_report( ...
            t, ...
            state, ...
            coe, ...
            sc, ...
            effects);

    otherwise
        error("Unknown display mode '%s'. Supported research modes: 'static', 'none'.", Display.Mode);

end

%% Archive Checkpoint Only After All Outputs Are Safely Written to Disk
checkpoint_file = sprintf('checkpoint_%s.mat', ck_tag);
if isfile(checkpoint_file)
    try
        movefile(checkpoint_file, sprintf('checkpoint_%s_completed.mat', ck_tag), 'f');
    catch
    end
end

end
