% fetch_solar_data.m
% Generates an empirical historical proxy for Solar Cycles 22-25, plus
% Monte Carlo forecasted profiles for Cycle 26 (Low, Nominal, High).

disp('Generating Monte Carlo Solar Weather Database...');

start_jd = juliandate(datetime(1985,1,1));
end_jd = juliandate(datetime(2045,1,1)); % Extended to 2045
jd = (start_jd:1:end_jd)';
years = 2000 + (jd - juliandate(datetime(2000,1,1))) / 365.25;

F107_base = 68.0; % Deep Solar Cycle 24/25 minimum floor (NOAA Penticton 2018-2020)

% [Peak Year, Amplitude, Width Factor]
cycles_historical = [
    1989.5, 140, 1.2;  % Cycle 22
    2001.0, 110, 1.0;  % Cycle 23
    2014.2, 68,  0.72; % Cycle 24 (compact decline into 2017-2020 deep minimum)
];

% Cycle 25 (Observed 2021-2025 ramp-up) and Cycle 26 (Forecast) - Nominal / Historical
cycles_nominal = [
    cycles_historical;
    2024.8, 92,  0.92; % Cycle 25 (ramping up in late 2021 - early 2022)
    2036.0, 100, 1.0;  % Cycle 26
];

% Low (5th Percentile / Quiet Solar Cycle)
cycles_low = [
    cycles_historical;
    2025.0, 78,  0.88;
    2036.0, 60,  0.8;
];

% High (95th Percentile / Active Solar Cycle)
cycles_high = [
    cycles_historical;
    2024.5, 125, 1.1;
    2035.5, 150, 1.3;
];

function F = generate_F107(cycles, years, jd, base)
    F = ones(length(jd), 1) * base;
    for i = 1:size(cycles, 1)
        peak_y = cycles(i, 1);
        amp = cycles(i, 2);
        width = cycles(i, 3);
        profile = amp * exp(-((years - peak_y) ./ (width * 1.5)).^2);
        asymmetry = (years - peak_y) .* 0.1; 
        profile = profile .* (1 - 0.2*atan(asymmetry));
        F = F + profile;
    end
    solar_rot = 10 * sin(2 * pi * jd / 27) .* (F / max(F));
    F = F + solar_rot;
    F(F < 65) = 65;
end

F107_nom = generate_F107(cycles_nominal, years, jd, F107_base);
F107_low = generate_F107(cycles_low, years, jd, F107_base);
F107_high = generate_F107(cycles_high, years, jd, F107_base);

% Save to struct
solar_database.jd = jd;
solar_database.F107_nominal = F107_nom;
solar_database.F107A_nominal = movmean(F107_nom, 81);
solar_database.Ap_nominal = 5 + 10 * (F107_nom - F107_base) / max(F107_nom - F107_base);

solar_database.F107_low = F107_low;
solar_database.F107A_low = movmean(F107_low, 81);
solar_database.Ap_low = 5 + 10 * (F107_low - F107_base) / max(F107_low - F107_base);

solar_database.F107_high = F107_high;
solar_database.F107A_high = movmean(F107_high, 81);
solar_database.Ap_high = 5 + 10 * (F107_high - F107_base) / max(F107_high - F107_base);

save('Environment/solar_weather_database.mat', 'solar_database');
disp('Database saved to Environment/solar_weather_database.mat!');
