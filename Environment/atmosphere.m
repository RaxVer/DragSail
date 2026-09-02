function [rho, T_atm] = atmosphere(r_eci, jd)
% -------------------------------------------------------------------------
% ATMOSPHERE calculates density using the high-fidelity NRLMSISE-00 model
% (via MATLAB Aerospace Toolbox).
%
% Inputs:
%   r_eci : 3x1 position vector in ECI frame (km)
%   jd    : Julian date
%
% Outputs:
%   rho   : Atmospheric density (kg/m^3)
%   T_atm : Local atmospheric temperature (K)
% -------------------------------------------------------------------------

    % Convert Julian Date to Date/Time components
    dt = datetime(jd, 'ConvertFrom', 'juliandate');
    year = dt.Year;
    doy = day(dt, 'dayofyear');
    UTseconds = hour(dt)*3600 + minute(dt)*60 + second(dt);
    
    % Simple conversion from ECI to ECEF for Lat/Lon
    % Calculate Greenwich Mean Sidereal Time (GMST) in radians
    % Approximate formula
    T = (jd - 2451545.0) / 36525.0;
    GMST = mod(280.46061837 + 360.98564736629 * (jd - 2451545.0) + ...
               0.000387933 * T^2 - T^3 / 38710000, 360) * pi / 180;
    
    % Rotate ECI position to ECEF
    R_z = [cos(GMST)  sin(GMST) 0;
          -sin(GMST)  cos(GMST) 0;
           0          0         1];
    r_ecef = R_z * r_eci(:);
    
    % Convert ECEF to Geodetic Latitude, Longitude, Altitude
    % Using simple spherical Earth approximation for speed
    Re = 6378.1363;
    r_mag = norm(r_ecef);
    alt_m = (r_mag - Re) * 1000;
    lat = asind(r_ecef(3) / r_mag);
    lon = atan2d(r_ecef(2), r_ecef(1));
    
    if alt_m < 0
        alt_m = 0;
    elseif alt_m > 1000000
        alt_m = 1000000;
    end
    
    % Dynamic Space Weather Look-Up (Version 5 Upgrade)
    persistent solar_database;
    if isempty(solar_database)
        try
            data = load('solar_weather_database.mat');
            solar_database = data.solar_database;
        catch
            error('solar_weather_database.mat not found. Please run fetch_solar_data.m first.');
        end
    end
    
    % Extract forecast type from global or default to nominal
    global SolarForecast;
    if isempty(SolarForecast)
        SolarForecast = 'nominal';
    end
    
    effective_jd = jd;
    if effective_jd > max(solar_database.jd)
        effective_jd = max(solar_database.jd); % Clamp to end of forecast (2045)
    elseif effective_jd < min(solar_database.jd)
        effective_jd = min(solar_database.jd);
    end

    % Interpolate space weather parameters for the exact day based on forecast
    switch lower(SolarForecast)
        case 'low'
            f107A = interp1(solar_database.jd, solar_database.F107A_low, effective_jd, 'linear', 'extrap');
            f107  = interp1(solar_database.jd, solar_database.F107_low, effective_jd, 'linear', 'extrap');
            ap    = interp1(solar_database.jd, solar_database.Ap_low, effective_jd, 'linear', 'extrap');
        case 'high'
            f107A = interp1(solar_database.jd, solar_database.F107A_high, effective_jd, 'linear', 'extrap');
            f107  = interp1(solar_database.jd, solar_database.F107_high, effective_jd, 'linear', 'extrap');
            ap    = interp1(solar_database.jd, solar_database.Ap_high, effective_jd, 'linear', 'extrap');
        otherwise % Nominal
            f107A = interp1(solar_database.jd, solar_database.F107A_nominal, effective_jd, 'linear', 'extrap');
            f107  = interp1(solar_database.jd, solar_database.F107_nominal, effective_jd, 'linear', 'extrap');
            ap    = interp1(solar_database.jd, solar_database.Ap_nominal, effective_jd, 'linear', 'extrap');
    end
    
    % Magnetic index array (7 elements required for atmosnrlmsise00)
    % Simplified to use daily average for long-term drag analysis
    aph = [ap, ap, ap, ap, ap, ap, ap];
    
    % Flags for NRLMSISE-00 (all ones means all effects are turned on)
    flags = ones(1, 23);
    
    % Call MATLAB's NRLMSISE-00 model
    % Output density is in kg/m^3 (6th element of D output)
    % Output temperature is in K (2nd element of T output)
    [T_out, D] = atmosnrlmsise00(alt_m, lat, lon, year, doy, UTseconds, f107A, f107, aph, flags);
    
    rho = D(6); % Total mass density
    T_atm = T_out(2); % Local temperature
end
