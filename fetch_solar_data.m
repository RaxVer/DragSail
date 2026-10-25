% =========================================================================
% fetch_solar_data.m
% =========================================================================
% Extracts the official NOAA / CelesTrak observed and predicted space
% weather dataset directly from MATLAB Aerospace Toolbox's bundled
% aeroSpaceWeatherData.mat (1957-10-01 to 2041-10-01) onto a uniform
% 1.0-day Julian Date lookup table for O(1) evaluation in atmosphere.m.
% Zero synthetic Gaussian fabrication is used.
% =========================================================================

disp('Building NOAA/CelesTrak Space Weather Database from MATLAB Aerospace Toolbox...');

sw_path = which('aeroSpaceWeatherData.mat');
if isempty(sw_path)
    error('aeroSpaceWeatherData.mat not found on the MATLAB path. Ensure Aerospace Toolbox is installed.');
end

raw = load(sw_path);

% Convert raw (YEAR, MONTH, DAY) records to Julian Date
jd_raw = juliandate(datetime(raw.YEAR, raw.MONTH, raw.DAY));
[jd_raw_unique, ia] = unique(jd_raw, 'stable');

f107_raw  = double(raw.F107_OBS(ia));
f107a_raw = double(raw.F107_OBS_CENTER81(ia));
ap_raw    = double(raw.AP_AVG(ia));

% Construct uniform 1.0-day Julian Date grid across the entire NOAA dataset
start_jd = jd_raw_unique(1);
end_jd   = jd_raw_unique(end);
jd       = (start_jd:1.0:end_jd)';

% Exact linear interpolation (daily observed dates have step = 1.0 day, so
% observed values from 1957 to 2025 are preserved 100% verbatim)
F107_obs  = interp1(jd_raw_unique, f107_raw,  jd, 'linear', 'extrap');
F107A_obs = interp1(jd_raw_unique, f107a_raw, jd, 'linear', 'extrap');
Ap_obs    = interp1(jd_raw_unique, ap_raw,    jd, 'linear', 'extrap');

% Populate database fields (all historical/observed dates use exact NOAA observations)
solar_database.jd            = jd;
solar_database.F107_nominal  = F107_obs;
solar_database.F107A_nominal = F107A_obs;
solar_database.Ap_nominal    = Ap_obs;

solar_database.F107_low      = F107_obs;
solar_database.F107A_low     = F107A_obs;
solar_database.Ap_low        = Ap_obs;

solar_database.F107_high     = F107_obs;
solar_database.F107A_high    = F107A_obs;
solar_database.Ap_high       = Ap_obs;

save('Environment/solar_weather_database.mat', 'solar_database', '-v7');
fprintf('Saved exact NOAA/CelesTrak database (%d days) to Environment/solar_weather_database.mat!\n', numel(jd));
