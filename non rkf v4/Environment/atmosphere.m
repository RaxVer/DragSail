function rho = atmosphere(r_eci, jd)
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
    
    % Ensure jd is within bounds of database (Synthetic Future Forecaster)
    effective_jd = jd;
    if effective_jd > max(solar_database.jd)
        % Wrap future dates around an 11-year solar cycle (approx 4018 days)
        cycle_length_days = 11.0 * 365.25; 
        while effective_jd > max(solar_database.jd)
            effective_jd = effective_jd - cycle_length_days;
        end
    elseif effective_jd < min(solar_database.jd)
        effective_jd = min(solar_database.jd); % Clamp past dates
    end

    % Interpolate space weather parameters for the exact day
    f107A = interp1(solar_database.jd, solar_database.F107A, effective_jd, 'linear', 'extrap');
    f107  = interp1(solar_database.jd, solar_database.F107, effective_jd, 'linear', 'extrap');
    ap    = interp1(solar_database.jd, solar_database.Ap_avg, effective_jd, 'linear', 'extrap');
    
    % Magnetic index array (7 elements required for atmosnrlmsise00)
    % Simplified to use daily average for long-term drag analysis
    aph = [ap, ap, ap, ap, ap, ap, ap];
    
    % Flags for NRLMSISE-00 (all ones means all effects are turned on)
    flags = ones(1, 23);
    
    % Call MATLAB's NRLMSISE-00 model
    % Output density is in kg/m^3 (6th element of D output)
    [~, D] = atmosnrlmsise00(alt_m, lat, lon, year, doy, UTseconds, f107A, f107, aph, flags);
    
    rho = D(6); % Total mass density
end
