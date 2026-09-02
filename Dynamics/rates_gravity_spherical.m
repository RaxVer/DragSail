function a_grav = rates_gravity_spherical(state, jd)
% -------------------------------------------------------------------------
% Computes high-order spherical harmonic gravity acceleration (up to 10x10)
% using the EGM96 model (via MATLAB Aerospace Toolbox).
%
% Inputs:
%   state : 6x1 state vector in ECI frame [km, km/s]
%   jd    : Julian date
%
% Outputs:
%   a_grav : 3x1 perturbing gravity acceleration vector in ECI frame (km/s^2)
%            (Note: This includes the central two-body term!)
% -------------------------------------------------------------------------

    r_eci = state(1:3); % km
    
    % ECI to ECEF rotation
    T = (jd - 2451545.0) / 36525.0;
    GMST = mod(280.46061837 + 360.98564736629 * (jd - 2451545.0) + ...
               0.000387933 * T^2 - T^3 / 38710000, 360) * pi / 180;
               
    R_eci2ecef = [cos(GMST)  sin(GMST) 0;
                 -sin(GMST)  cos(GMST) 0;
                  0          0         1];
                  
    r_ecef = R_eci2ecef * r_eci; % km
    
    % Convert to meters for Aerospace Toolbox
    r_ecef_m = r_ecef * 1000;
    
    % Degree and Order (10x10 for good accuracy vs speed tradeoff)
    degree = 10;
    
    % Get gravity vector in ECEF (m/s^2)
    % gravitysphericalharmonic calculates total gravity including central body
    [gx, gy, gz] = gravitysphericalharmonic(r_ecef_m', 'EGM96', degree);
    g_ecef_m = [gx; gy; gz];
    
    % Rotate back to ECI
    R_ecef2eci = R_eci2ecef';
    g_eci_m = R_ecef2eci * g_ecef_m;
    
    % Convert back to km/s^2
    a_grav = g_eci_m / 1000;
end
