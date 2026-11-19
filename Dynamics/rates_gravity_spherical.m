function a_grav = rates_gravity_spherical(state, jd, GMST_in, gravity_order)
% -------------------------------------------------------------------------
% Computes spherical harmonic gravity acceleration using the EGM96 model
% (via MATLAB Aerospace Toolbox).
%
% Inputs:
%   state         : 6x1 state vector in ECI frame [km, km/s]
%   jd            : Julian date
%   GMST_in       : (Optional) Precomputed Greenwich Mean Sidereal Time (rad)
%   gravity_order : (Optional) Harmonic degree & order (default: 10)
%
% Outputs:
%   a_grav        : 3x1 total gravity acceleration vector in ECI frame (km/s^2)
% -------------------------------------------------------------------------

    if nargin < 4 || isempty(gravity_order)
        gravity_order = 10;
    end

    r_eci = state(1:3); % km
    
    % ECI to ECEF rotation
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
    
    % Convert to meters in ECEF for Aerospace Toolbox
    r_ecef_m = [ (cG * rx + sG * ry) * 1000.0, ...
                (-sG * rx + cG * ry) * 1000.0, ...
                 rz * 1000.0 ];
    
    % Degree and Order (Configurable: 2 for J2 fast, 4, or 10 for full fidelity)
    [gx, gy, gz] = gravitysphericalharmonic(r_ecef_m, 'EGM96', gravity_order);
    
    % Rotate back to ECI and convert to km/s^2
    a_grav = [ (cG * gx - sG * gy) / 1000.0;
               (sG * gx + cG * gy) / 1000.0;
                gz / 1000.0 ];
end
