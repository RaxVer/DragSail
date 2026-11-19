function [rho, T_atm, n_O] = atmosphere(r_eci, jd, GMST_in)
% -------------------------------------------------------------------------
% ATMOSPHERE calculates density and atomic oxygen using the high-fidelity
% NRLMSISE-00 model (via MATLAB Aerospace Toolbox) with zero-overhead
% Julian Date & O(1) Space Weather lookup table interpolation.
%
% Inputs:
%   r_eci   : 3x1 position vector in ECI frame (km)
%   jd      : Julian date
%   GMST_in : (Optional) Precomputed Greenwich Mean Sidereal Time (rad)
%
% Outputs:
%   rho     : Total atmospheric mass density (kg/m^3)
%   T_atm   : Local atmospheric temperature (K)
%   n_O     : Atomic oxygen number density (atoms/m^3)
% -------------------------------------------------------------------------

    %% 1. Fast Exact Julian Date -> (year, doy, UTseconds) (Fliegel-Van Flandern)
    jd_shifted = jd + 0.5;
    Z = floor(jd_shifted);
    F = jd_shifted - Z;
    UTseconds = F * 86400.0;

    if Z < 2299161
        A = Z;
    else
        alpha = floor((Z - 1867216.25) / 36524.25);
        A = Z + 1 + alpha - floor(alpha / 4);
    end
    B = A + 1524;
    C = floor((B - 122.1) / 365.25);
    D_day = floor(365.25 * C);
    E_month = floor((B - D_day) / 30.6001);
    day_of_month = B - D_day - floor(30.6001 * E_month);

    if E_month < 14
        month = E_month - 1;
    else
        month = E_month - 13;
    end
    if month > 2
        year = C - 4716;
    else
        year = C - 4715;
    end

    is_leap = (mod(year, 4) == 0 && (mod(year, 100) ~= 0 || mod(year, 400) == 0));
    K_leap = 2 - is_leap;
    doy = min(365, floor((275 * month) / 9) - K_leap * floor((month + 9) / 12) + day_of_month);

    %% 2. ECI to ECEF Conversion
    if nargin >= 3 && ~isempty(GMST_in)
        GMST = GMST_in;
    else
        T = (jd - 2451545.0) / 36525.0;
        GMST = mod(280.46061837 + 360.98564736629 * (jd - 2451545.0) + ...
                   0.000387933 * T^2 - T^3 / 38710000, 360) * (pi / 180);
    end

    cG = cos(GMST);
    sG = sin(GMST);
    rx = r_eci(1); ry = r_eci(2); rz = r_eci(3);
    r_ecef_x =  cG * rx + sG * ry;
    r_ecef_y = -sG * rx + cG * ry;
    r_ecef_z =  rz;

    %% 3. Spherical Geocentric Lat/Lon/Alt for NRLMSISE-00
    Re = 6378.1363;
    r_mag = sqrt(r_ecef_x^2 + r_ecef_y^2 + r_ecef_z^2);
    alt_m = (r_mag - Re) * 1000.0;
    lat = asind(r_ecef_z / r_mag);
    lon = atan2d(r_ecef_y, r_ecef_x);

    if alt_m < 0
        alt_m = 0;
    elseif alt_m > 1000000
        alt_m = 1000000;
    end

    %% 4. Persistent Space Weather Database & O(1) Direct Grid Interpolation
    persistent solar_database jd_min jd_max N_db flags;
    if isempty(solar_database)
        try
            data = load('solar_weather_database.mat');
            solar_database = data.solar_database;
            jd_min = solar_database.jd(1);
            jd_max = solar_database.jd(end);
            N_db   = numel(solar_database.jd);
            flags  = ones(1, 23);
        catch
            error('solar_weather_database.mat not found. Please run fetch_solar_data.m first.');
        end
    end

    global SolarForecast;
    if isempty(SolarForecast)
        SolarForecast = 'nominal';
    end

    % Clamp to [jd_min, jd_max] (uniform 1.0-day grid)
    if jd <= jd_min
        idx = 1;
        frac = 0.0;
    elseif jd >= jd_max
        idx = N_db - 1;
        frac = 1.0;
    else
        pos = (jd - jd_min) + 1.0;
        idx = floor(pos);
        frac = pos - idx;
        if idx >= N_db
            idx = N_db - 1;
            frac = 1.0;
        end
    end

    switch lower(SolarForecast)
        case 'low'
            f107A = solar_database.F107A_low(idx) + frac * (solar_database.F107A_low(idx+1) - solar_database.F107A_low(idx));
            f107  = solar_database.F107_low(idx)  + frac * (solar_database.F107_low(idx+1)  - solar_database.F107_low(idx));
            ap    = solar_database.Ap_low(idx)    + frac * (solar_database.Ap_low(idx+1)    - solar_database.Ap_low(idx));
        case 'high'
            f107A = solar_database.F107A_high(idx) + frac * (solar_database.F107A_high(idx+1) - solar_database.F107A_high(idx));
            f107  = solar_database.F107_high(idx)  + frac * (solar_database.F107_high(idx+1)  - solar_database.F107_high(idx));
            ap    = solar_database.Ap_high(idx)    + frac * (solar_database.Ap_high(idx+1)    - solar_database.Ap_high(idx));
        otherwise
            f107A = solar_database.F107A_nominal(idx) + frac * (solar_database.F107A_nominal(idx+1) - solar_database.F107A_nominal(idx));
            f107  = solar_database.F107_nominal(idx)  + frac * (solar_database.F107_nominal(idx+1)  - solar_database.F107_nominal(idx));
            ap    = solar_database.Ap_nominal(idx)    + frac * (solar_database.Ap_nominal(idx+1)    - solar_database.Ap_nominal(idx));
    end

    aph = [ap, ap, ap, ap, ap, ap, ap];

    %% 5. Execute MATLAB NRLMSISE-00 Model
    [T_out, D] = atmosnrlmsise00(alt_m, lat, lon, year, doy, UTseconds, f107A, f107, aph, flags);

    rho   = D(6);       % Total mass density (kg/m^3)
    T_atm = T_out(2);   % Local atmospheric temperature (K)
    n_O   = D(2);       % Atomic oxygen number density (atoms/m^3)
end
