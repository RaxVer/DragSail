% CanX-7 Validation Simulation
addpath(genpath(pwd));
Re = 6378.1363;
h0 = 690; % Approximate altitude on May 4, 2017
r0 = [Re+h0; 0; 0];
v0 = [0; sqrt(398600.4418/(Re+h0)); 0];

% Duration: max 10 years
tf = 10 * 365.25 * 86400;

% Start Date: May 4, 2017
start_date = juliandate(datetime(2017, 5, 4, 'TimeZone', 'UTC'));

% Spacecraft (CanX-7)
sc = CubeSat_6U(); % We will override properties
sc.mass = 3.5; % kg
sc.Cd = 2.2;
sc.attitude_mode = 'tumbling';
sc.sail.is_deployed = true;
sc.sail.area = 4.0; % 4 square meters total
% If tumbling, effective area is A/4 = 1.0 m^2 + satellite body. 
% In our simulator, the sail is added to the body.

effects = {'J2', 'Drag', 'SRP', 'Sun', 'Moon'};

Display.Mode = 'none'; % No graphs
Display.ExportCSV = false;

disp('Running CanX-7 Validation Simulation (Non-RKF Secular)...');
[t, state] = fast_forward_orbit(r0, v0, [0 tf], sc, effects);

% Find when it hit 100km
altitude = vecnorm(state(:, 1:3)')' - Re;
end_idx = length(altitude);
deorbit_time_years = t(end_idx) / (86400 * 365.25);
deorbit_date = datetime(start_date + t(end_idx)/86400, 'ConvertFrom', 'juliandate');

disp(['Initial Altitude: ', num2str(altitude(1)), ' km']);
disp(['Final Altitude: ', num2str(altitude(end)), ' km']);
disp(['Time to Deorbit: ', num2str(deorbit_time_years), ' years']);
disp(['Estimated Deorbit Date: ', datestr(deorbit_date)]);
disp('Actual Deorbit Date: April 21, 2022 (approx 4.96 years)');

error_percent = abs(deorbit_time_years - 4.96) / 4.96 * 100;
disp(['Simulation Error vs Reality: ', num2str(error_percent), ' %']);
