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
    
    % Space Weather Parameters (Typical Moderate Solar Activity)
    % For a true dynamic simulation, these could be interpolated from a historical database
    f107A = 150; % 81-day average F10.7
    f107 = 150;  % Daily F10.7
    ap = 15;     % Geomagnetic Ap index
    
    % Magnetic index array (7 elements required for atmosnrlmsise00)
    % [daily_Ap, 3hr_Ap, 3hr_Ap_minus_3hr, 3hr_Ap_minus_6hr, 3hr_Ap_minus_9hr, average_8_3hr_Ap, average_8_3hr_Ap_minus_2_days]
    aph = [ap, ap, ap, ap, ap, ap, ap];
    
    % Flags for NRLMSISE-00 (all ones means all effects are turned on)
    flags = ones(1, 23);
    
    % Call MATLAB's NRLMSISE-00 model
    % Output density is in kg/m^3 (6th element of D output)
    [~, D] = atmosnrlmsise00(alt_m, lat, lon, year, doy, UTseconds, f107A, f107, aph, flags);
    
    rho = D(6); % Total mass density
end
